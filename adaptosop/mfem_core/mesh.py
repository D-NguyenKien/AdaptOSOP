# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""AdaptOSOP meshes as MFEM meshes.

The mesh is written in MFEM's text format: element attributes 1 (design) and 2, 3, ... for the
regions named in ``regions``; boundary attributes 1, 2, ... for the named boundary groups (a facet
in two groups appears twice, once per attribute). Rank 0 writes it, every rank reads it and MFEM
partitions it (METIS); the serial copy is freed after the partitioning. Optional uniform
refinements are then done in parallel, so the model grows without a larger serial mesh.
"""
from __future__ import annotations

import io
import os

import numpy as np

from ..model import Mesh

# AdaptOSOP element type -> (MFEM geometry of the element, of its boundary facets)
_GEOM = {"tri3": (2, 1), "quad4": (3, 1), "tet4": (4, 2), "hex8": (5, 3)}


def mfem_text(mesh: Mesh, boundaries: list[str], regions: dict | None = None) -> tuple[str, dict, dict]:
    """MFEM mesh text of ``mesh``. ``boundaries``: names of facet sets to keep (attribute =
    position + 1). ``regions``: {name: element indices} that get attributes 2, 3, ... (the
    rest is 1). Returns (text, {boundary name: attribute}, {region name: attribute})."""
    if mesh.etype not in _GEOM:
        raise ValueError(f"the MFEM core needs linear elements (tri3, quad4, tet4, hex8), not {mesh.etype}")
    gel, gbd = _GEOM[mesh.etype]
    dim = mesh.dim
    attr = np.ones(mesh.n_elements, dtype=np.int64)
    ratt = {}
    for k, (name, idx) in enumerate((regions or {}).items()):
        attr[np.asarray(idx, dtype=np.int64)] = k + 2
        ratt[name] = k + 2
    batt, rows = {}, []
    for k, name in enumerate(boundaries):
        if name not in mesh.facet_sets:
            raise KeyError(f"no boundary group '{name}' in the mesh")
        f = np.asarray(mesh.facet_sets[name], dtype=np.int64)
        batt[name] = k + 1
        rows.append(np.column_stack([np.full(len(f), k + 1), np.full(len(f), gbd), f]))
    out = io.StringIO()
    out.write(f"MFEM mesh v1.0\n\ndimension\n{dim}\n\nelements\n{mesh.n_elements}\n")
    np.savetxt(out, np.column_stack([attr, np.full(mesh.n_elements, gel), mesh.elements]), fmt="%d")
    nb = sum(len(r) for r in rows)
    out.write(f"\nboundary\n{nb}\n")
    for r in rows:
        np.savetxt(out, r, fmt="%d")
    out.write(f"\nvertices\n{mesh.n_nodes}\n{dim}\n")
    np.savetxt(out, mesh.nodes, fmt="%.17g")
    return out.getvalue(), batt, ratt


def par_mesh(comm, mesh: Mesh | None, boundaries: list[str], regions: dict | None, workdir: str, refine: int = 0):
    """Partitioned MFEM ParMesh of an AdaptOSOP mesh given on rank 0 (None elsewhere). Returns
    (pmesh, boundary attributes, region attributes, partitioning of the serial elements)."""
    import mfem.par as mfem
    rank = comm.Get_rank()
    path = os.path.join(workdir, "adaptosop_mesh.mesh")
    meta = None
    if rank == 0:
        text, batt, ratt = mfem_text(mesh, boundaries, regions)
        os.makedirs(workdir, exist_ok=True)
        with open(path, "w") as f:
            f.write(text)
        meta = (batt, ratt)
    batt, ratt = comm.bcast(meta, root=0)
    serial = mfem.Mesh(path, 1, 1, True)        # generate edges, mark tetrahedra for refinement
    nparts = comm.Get_size()
    part = None
    if nparts > 1:
        p = serial.GeneratePartitioning(nparts)
        ref = mfem.intArray()
        ref.MakeRef(p, serial.GetNE())
        part = np.array(ref.ToList(), dtype=np.int64)
        pmesh = mfem.ParMesh(comm, serial, p)
    else:
        part = np.zeros(serial.GetNE(), dtype=np.int64)
        pmesh = mfem.ParMesh(comm, serial)
    del serial
    for _ in range(int(refine)):
        pmesh.UniformRefinement()
    comm.Barrier()
    if rank == 0:
        try:
            os.remove(path)
        except OSError:
            pass
    return pmesh, batt, ratt, part
