# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Project files with ``"optimization": {"type": "topology", "distributed": true}``.

Run them with ``mpiexec -n N adaptosop run project.json``: every rank reads the project and builds
only its own block of the grid. The geometry is a ``box`` (3D) or a ``rectangle`` (2D) meshed
as a structured grid. Supports, loads and passive regions name faces of the box (``xmin``,
``xmax``, ... ; for the rectangle also ``left``, ``right``, ``bottom``, ``top``) or groups with a
``bbox``. A load's ``vector`` is the total force on its nodes (spread like a uniform traction).
"""
from __future__ import annotations

import json
import os
import time

import numpy as np

from ..model import Material

OPT_KEYS = {"type", "distributed", "volfrac", "rmin", "penal", "max_iter", "tol", "ftol", "move", "projection",
            "beta_max", "eta", "passive_solid", "passive_void", "export", "method", "objective", "constraints",
            "adaptive", "preflight", "retry"}
DIST_KEYS = {"backend", "grid", "pc", "smoother", "smooth_its", "rtol", "levels", "gather_limit", "low_memory"}


def is_distributed(project: dict) -> bool:
    opt = project.get("optimization") or {}
    return opt.get("type") == "topology" and bool(opt.get("distributed"))


def backend(project: dict) -> str:
    """'petsc' (structured grid, the default) or 'mfem' (unstructured mesh, adaptosop.mfem_core)."""
    d = (project.get("optimization") or {}).get("distributed")
    return str(d.get("backend", "petsc")).lower() if isinstance(d, dict) else "petsc"


def _dist_spec(opt) -> dict:
    d = opt.get("distributed")
    return d if isinstance(d, dict) else {}


def _size(geo) -> tuple:
    if geo.get("type") == "box":
        return float(geo["L"]), float(geo["W"]), float(geo["H"])
    return float(geo["L"]), float(geo["H"])


def _box_of(name: str, project: dict, size) -> list:
    """Bounding box [lo..., hi...] of a face name or a bbox group."""
    groups = (project.get("geometry") or {}).get("groups") or {}
    d = len(size)
    if name in groups:
        g = groups[name]
        if "bbox" not in g:
            raise ValueError(f"group '{name}': distributed runs select nodes by 'bbox' only")
        b = list(map(float, g["bbox"]))
        if d == 2 and len(b) == 6:
            b = [b[0], b[1], b[3], b[4]]
        if len(b) != 2 * d:
            raise ValueError(f"group '{name}': bbox needs {2 * d} numbers in {d}D")
        return b
    alias = {"left": "xmin", "right": "xmax", "bottom": "ymin", "top": "ymax"}
    if d == 3:
        alias.update({"bottom": "zmin", "top": "zmax", "front": "ymin", "back": "ymax"})
    f = alias.get(name, name)
    if len(f) != 4 or f[0] not in "xyz"[:d] or f[1:] not in ("min", "max"):
        faces = ["xmin", "xmax", "ymin", "ymax"] + (["zmin", "zmax"] if d == 3 else [])
        raise ValueError(f"unknown set '{name}': use a face ({', '.join(faces)}) or a bbox group")
    ax = "xyz".index(f[0])
    lo, hi = [0.0] * d, list(size)
    if f.endswith("min"):
        hi[ax] = 0.0
    else:
        lo[ax] = size[ax]
    return lo + hi


def validate(project: dict) -> list[str]:
    """Problems of a distributed project (empty when it can run)."""
    errs = []
    geo = project.get("geometry") or {}
    opt = project.get("optimization") or {}
    b = backend(project)
    if b == "mfem":
        from ..mfem_core.project import validate as mvalidate
        return mvalidate(project)
    if b != "petsc":
        return [f"optimization.distributed.backend must be 'petsc' or 'mfem', not '{b}'"]
    if geo.get("type") not in ("box", "rectangle"):
        errs.append("distributed optimization needs geometry type 'box' (3D) or 'rectangle' (2D), meshed as a "
                    "structured grid")
        return errs
    if geo.get("type") == "rectangle" and geo.get("split"):
        errs.append("distributed optimization: rectangle 'split' is not supported (use a bbox group)")
    unknown = set(opt) - OPT_KEYS
    if unknown:
        errs.append(f"distributed optimization: unknown keys {sorted(unknown)}")
    unknown = set(_dist_spec(opt)) - DIST_KEYS
    if unknown:
        errs.append(f"optimization.distributed: unknown keys {sorted(unknown)}; allowed: {sorted(DIST_KEYS)}")
    if opt.get("objective", "compliance") != "compliance":
        errs.append("distributed optimization minimizes compliance only")
    cons = opt.get("constraints")
    if cons and any((c.get("type") if isinstance(c, dict) else c) != "volume" for c in cons):
        errs.append("distributed optimization supports the volume constraint only")
    if opt.get("method", "mma") != "mma":
        errs.append("distributed optimization uses MMA (method 'mma')")
    if not 0 < float(opt.get("volfrac", 0.3)) <= 1:
        errs.append("volfrac must be in (0, 1]")
    size = _size(geo)
    try:
        for b in project.get("boundary_conditions", []):
            for s in (b["set"] if isinstance(b["set"], list) else [b["set"]]):
                _box_of(s, project, size)
        for ld in project.get("loads", []):
            if ld.get("type", "force") != "force":
                errs.append("distributed optimization: loads must be of type 'force' (total force on a set)")
            _box_of(ld["set"], project, size)
        for key in ("passive_solid", "passive_void"):
            for s in opt.get(key, []):
                _box_of(s, project, size)
    except (ValueError, KeyError) as exc:
        errs.append(str(exc).strip("'\""))
    if not project.get("boundary_conditions"):
        errs.append("no boundary_conditions")
    if not project.get("loads"):
        errs.append("no loads")
    return errs


def grid_of(project: dict):
    from .grid import choose_grid
    geo, opt = project["geometry"], project["optimization"]
    spec = _dist_spec(opt)
    size = _size(geo)
    mesh = project.get("mesh") or {}
    if spec.get("grid") is None and mesh.get("h") is None:
        raise ValueError("distributed optimization needs mesh.h (element size) or optimization.distributed.grid")
    return choose_grid(size, h=mesh.get("h"), grid=spec.get("grid")), size


def _structured_mesh(nel, size):
    """Rank-0 mesh with the elements in the distributed (x-fastest) order, for the export."""
    from ..mesh import Mesh
    from .grid import CORNERS
    d = len(nel)
    axes = [np.linspace(0, s, n + 1) for s, n in zip(size, nel)]
    g = np.meshgrid(*axes[::-1], indexing="ij")
    nodes = np.column_stack([t.ravel() for t in g[::-1]])
    nn = np.array(nel) + 1
    eg = np.meshgrid(*[np.arange(n) for n in nel][::-1], indexing="ij")
    e = np.column_stack([t.ravel() for t in eg[::-1]])

    def nid(ijk):
        idx = np.zeros(len(ijk), dtype=np.int64)
        stride = 1
        for ax in range(d):
            idx += ijk[:, ax] * stride
            stride *= nn[ax]
        return idx
    elems = np.column_stack([nid(e + c[None, :]) for c in CORNERS[d]])
    return Mesh(nodes, elems, "quad4" if d == 2 else "hex8")


def run(project: dict, outdir: str, verbose: bool = True) -> dict:
    """Run a distributed project on all ranks of COMM_WORLD; rank 0 writes results.json."""
    if backend(project) == "mfem":
        from ..mfem_core.project import run as mrun
        return mrun(project, outdir, verbose)
    from petsc4py import PETSc

    from .. import __version__
    from . import output
    from .topopt import DistOptions, Load, Passive, Support, optimize
    comm = PETSc.COMM_WORLD
    rank = comm.getRank()
    t0 = time.perf_counter()
    errs = validate(project)
    if errs:
        raise ValueError("; ".join(errs))
    opt = project["optimization"]
    spec = _dist_spec(opt)
    nel, size = grid_of(project)
    d = len(size)
    m = project["material"]
    mat = Material(E=float(m["E"]), nu=float(m["nu"]), thickness=float(m.get("thickness", 1.0)),
                   plane=m.get("plane", "stress"))
    supports = []
    for b in project["boundary_conditions"]:
        comps = tuple(b.get("components", range(d)))
        for s in (b["set"] if isinstance(b["set"], list) else [b["set"]]):
            supports.append(Support(_box_of(s, project, size), comps))
    loads = [Load(_box_of(ld["set"], project, size), tuple(ld["vector"])) for ld in project["loads"]]
    passive = [Passive(_box_of(s, project, size), 1.0) for s in opt.get("passive_solid", [])]
    passive += [Passive(_box_of(s, project, size), 0.0) for s in opt.get("passive_void", [])]
    o = DistOptions(volfrac=float(opt.get("volfrac", 0.3)), rmin=opt.get("rmin"), penal=float(opt.get("penal", 3.0)),
                    max_iter=int(opt.get("max_iter", 100)), tol=float(opt.get("tol", 0.01)),
                    ftol=float(opt.get("ftol", 1e-4)),
                    move=float(opt.get("move", 0.2)), projection=bool(opt.get("projection", False)),
                    beta_max=float(opt.get("beta_max", 8.0)), eta=float(opt.get("eta", 0.5)),
                    pc=spec.get("pc", "mg"), smoother=spec.get("smoother", "sor"),
                    smooth_its=int(spec.get("smooth_its", 1)), rtol=float(spec.get("rtol", 1e-6)),
                    n_levels=spec.get("levels"), low_memory=bool(spec.get("low_memory", False)), verbose=verbose)
    if rank == 0:
        os.makedirs(outdir, exist_ok=True)
    res, grid, xp, (solver, U, F) = optimize(comm, nel, size, mat, supports, loads, o, passive)
    path = output.write(grid, outdir, xp, U)
    results = {"compliance": res.compliance, "volume_fraction": res.volume, "iterations": res.iterations,
               "converged": res.converged, "distributed": res.stats, "history": res.history,
               "design_vtk": os.path.basename(path)}
    gather_limit = int(spec.get("gather_limit", 2_000_000))
    gathered = output.gather(grid, xp) if (grid.ne <= gather_limit and (opt.get("export") or d == 2)) else None
    if rank == 0 and gathered is not None:
        mesh = _structured_mesh(grid.nel, size)
        if d == 2:
            from .. import viz
            viz.save(viz.plot_density(mesh, gathered, title=f"distributed design, {comm.getSize()} rank(s)"),
                     os.path.join(outdir, "design.png"))
        from ..workflow import _export, _smoothed_figure
        say = (lambda s: print(s)) if verbose else (lambda s: None)
        sm = _smoothed_figure(opt, mesh, gathered, outdir, results, say)
        if opt.get("export"):
            _export(opt, mesh, gathered, outdir, mat, results, say, smooth=sm)
    elif rank == 0 and opt.get("export"):
        results["export"] = {"skipped": f"the design has {grid.ne:,} elements, more than gather_limit "
                                        f"({gather_limit:,}); open {os.path.basename(path)} in ParaView"}
    solver.destroy()
    for v in (U, F):
        v.destroy()
    summary = None
    if rank == 0:
        from ..workflow import provenance
        summary = {"name": project.get("name", "project"),
                   "mesh": {"type": "structured " + ("hex8" if d == 3 else "quad4"), "grid": list(grid.nel),
                            "n_elements": grid.ne, "n_dofs": res.stats["dofs"]},
                   "results": results, "runtime_s": round(time.perf_counter() - t0, 3), "adaptosop_version": __version__}
        try:
            summary["provenance"] = provenance(project=json.loads(json.dumps(project)))
        except Exception:  # noqa: BLE001 - provenance is optional
            pass
        from ..io import write_json
        write_json(os.path.join(outdir, "results.json"), summary)
        write_json(os.path.join(outdir, "project.json"), project)
    return comm.tompi4py().bcast(summary, root=0)
