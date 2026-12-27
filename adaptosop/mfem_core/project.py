# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Project files with ``"optimization": {"type": "topology", "distributed": {"backend": "mfem"}}``.

Run them with ``mpiexec -n N adaptosop run project.json`` in an environment with PyMFEM
(``pip install mfem mfem-mpich``). Rank 0 meshes the geometry as usual (any AdaptOSOP geometry with
linear elements: CAD, L-bracket, extrusions, ...), every rank reads the mesh and MFEM partitions
it; ``refine`` uniform refinements are then done in parallel. Supports and loads name boundary
(facet) groups of the mesh; a ``force`` load is a total force spread as a uniform traction, a
``traction`` load is a force per area. Passive regions name element sets.
"""
from __future__ import annotations

import json
import os
import time

import numpy as np

OPT_KEYS = {"type", "distributed", "volfrac", "rmin", "penal", "max_iter", "tol", "ftol", "move", "projection",
            "beta_max", "eta", "passive_solid", "passive_void", "export", "method", "objective", "constraints",
            "adaptive", "preflight", "retry"}
MFEM_KEYS = {"backend", "refine", "order", "rtol", "gather_limit"}


def _spec(project) -> dict:
    d = (project.get("optimization") or {}).get("distributed")
    return d if isinstance(d, dict) else {}


def _sets(b) -> list:
    return b["set"] if isinstance(b["set"], list) else [b["set"]]


def validate(project: dict, mesh=None) -> list[str]:
    """Problems of an MFEM-backend project (empty when it can run). With ``mesh`` (the serial
    AdaptOSOP mesh) the set names are checked as well."""
    errs = []
    opt = project.get("optimization") or {}
    spec = _spec(project)
    geo = project.get("geometry") or {}
    if geo.get("type") in ("truss", "frame"):
        errs.append("the MFEM backend needs a continuum geometry")
    unknown = set(opt) - OPT_KEYS
    if unknown:
        errs.append(f"distributed optimization: unknown keys {sorted(unknown)}")
    unknown = set(spec) - MFEM_KEYS
    if unknown:
        errs.append(f"optimization.distributed (backend 'mfem'): unknown keys {sorted(unknown)}; "
                    f"allowed: {sorted(MFEM_KEYS)}")
    if opt.get("objective", "compliance") != "compliance":
        errs.append("distributed optimization minimizes compliance only")
    cons = opt.get("constraints")
    if cons and any((c.get("type") if isinstance(c, dict) else c) != "volume" for c in cons):
        errs.append("distributed optimization supports the volume constraint only")
    if opt.get("method", "mma") != "mma":
        errs.append("distributed optimization uses MMA (method 'mma')")
    if not 0 < float(opt.get("volfrac", 0.3)) <= 1:
        errs.append("volfrac must be in (0, 1]")
    if int(spec.get("order", 1)) not in (1, 2):
        errs.append("optimization.distributed.order must be 1 or 2")
    if int(spec.get("refine", 0)) < 0:
        errs.append("optimization.distributed.refine must be >= 0")
    if int((project.get("mesh") or {}).get("order", 1)) != 1:
        errs.append("the MFEM backend meshes with linear elements; set the element order with "
                    "optimization.distributed.order")
    if project.get("load_cases"):
        errs.append("distributed optimization: one load case only")
    if not project.get("boundary_conditions"):
        errs.append("no boundary_conditions")
    if not project.get("loads"):
        errs.append("no loads")
    for ld in project.get("loads", []):
        if ld.get("type", "force") not in ("force", "traction"):
            errs.append("the MFEM backend takes loads of type 'force' (total force on a boundary group) or "
                        "'traction'")
    if mesh is not None and not errs:
        from .mesh import _GEOM
        if mesh.etype not in _GEOM:
            errs.append(f"the MFEM backend needs linear elements (tri3, quad4, tet4, hex8), not {mesh.etype}")
        names = [s for b in project.get("boundary_conditions", []) for s in _sets(b)]
        names += [ld["set"] for ld in project.get("loads", [])]
        for s in names:
            if s not in mesh.facet_sets:
                errs.append(f"set '{s}': the MFEM backend needs a boundary (facet) group; available: "
                            f"{sorted(mesh.facet_sets)}")
        for key in ("passive_solid", "passive_void"):
            for s in opt.get(key, []):
                if s not in mesh.element_sets:
                    errs.append(f"{key} '{s}' is not an element set; available: {sorted(mesh.element_sets)}")
    return errs


def mesh_summary(project: dict, mesh) -> dict:
    spec = _spec(project)
    r = int(spec.get("refine", 0))
    per = (2 ** mesh.dim) ** r
    return {"type": f"{mesh.etype} (MFEM, {r} parallel refinement(s))", "n_elements_serial": mesh.n_elements,
            "n_elements": mesh.n_elements * per, "fe_order": int(spec.get("order", 1))}


def _gather(comm, part, values):
    """Element values of the serial mesh on rank 0 (None elsewhere), from the local values of
    every rank (the local elements of a rank are its serial elements in ascending order)."""
    parts = comm.gather(np.asarray(values, float), root=0)
    if comm.Get_rank() != 0:
        return None
    out = np.empty(len(part))
    for r, v in enumerate(parts):
        out[part == r] = v
    return out


def _paraview(pmesh, outdir, el, xp, order):
    """design/design.pvd (+ design/Cycle000000/*.vtu): densities and displacements, one piece per rank."""
    import mfem.par as mfem
    rho = mfem.ParGridFunction(el.l2)
    rho.GetDataArray()[:] = xp
    dc = mfem.ParaViewDataCollection("design", pmesh)
    dc.SetPrefixPath(outdir)
    dc.SetLevelsOfDetail(int(order))
    dc.SetHighOrderOutput(order > 1)
    dc.RegisterField("density", rho)
    dc.RegisterField("displacement", el.u)
    dc.SetCycle(0)
    dc.SetTime(0.0)
    dc.Save()
    return os.path.join(outdir, "design", "design.pvd")


def run(project: dict, outdir: str, verbose: bool = True) -> dict:
    """Run on all ranks of MPI COMM_WORLD; rank 0 writes results.json."""
    from mpi4py import MPI

    from .. import __version__
    from ..dist.topopt import DistOptions
    from ..workflow import build_mesh
    from .mesh import par_mesh
    from .topopt import optimize
    comm = MPI.COMM_WORLD
    rank = comm.Get_rank()
    t0 = time.perf_counter()
    say = print if (verbose and rank == 0) else (lambda *a, **k: None)
    opt = project["optimization"]
    spec = _spec(project)
    errs = validate(project)
    mesh, d = None, None
    if not errs and rank == 0:
        say("mesh the geometry (rank 0)")
        try:
            mesh = build_mesh(project)
            errs = validate(project, mesh)
        except Exception as exc:  # noqa: BLE001 - reported on every rank below
            errs = [f"meshing failed: {exc}"]
    errs = comm.bcast(errs, root=0)
    if errs:
        raise ValueError("; ".join(errs))
    if rank == 0:
        os.makedirs(outdir, exist_ok=True)
        d = mesh.dim
    d = comm.bcast(d, root=0)
    bnames = []
    for b in project["boundary_conditions"]:
        bnames += [s for s in _sets(b) if s not in bnames]
    bnames += [ld["set"] for ld in project["loads"] if ld["set"] not in bnames]
    pnames = list(dict.fromkeys(list(opt.get("passive_solid", [])) + list(opt.get("passive_void", []))))
    regions = {n: mesh.element_sets[n] for n in pnames} if rank == 0 else None
    n_serial = mesh.n_elements if rank == 0 else 0
    refine = int(spec.get("refine", 0))
    order = int(spec.get("order", 1))
    t_mesh = time.perf_counter()
    pmesh, batt, ratt, part = par_mesh(comm, mesh, bnames, regions, os.path.join(outdir, ".mfem"), refine)
    if rank == 0:
        try:
            os.rmdir(os.path.join(outdir, ".mfem"))
        except OSError:
            pass
    del mesh
    say(f"partitioned with MFEM on {comm.Get_size()} rank(s), {refine} parallel refinement(s): "
        f"{time.perf_counter() - t_mesh:.2f} s")
    m = project["material"]
    supports = []
    for b in project["boundary_conditions"]:
        comps = tuple(int(c) for c in b.get("components", range(d)))
        supports += [(batt[s], comps) for s in _sets(b)]
    loads = [(batt[ld["set"]], tuple(ld["vector"]), ld.get("type", "force")) for ld in project["loads"]]
    passive = {ratt[n]: 0.0 for n in opt.get("passive_void", [])}
    passive.update({ratt[n]: 1.0 for n in opt.get("passive_solid", [])})
    o = DistOptions(volfrac=float(opt.get("volfrac", 0.3)), rmin=opt.get("rmin"), penal=float(opt.get("penal", 3.0)),
                    max_iter=int(opt.get("max_iter", 100)), tol=float(opt.get("tol", 0.01)),
                    ftol=float(opt.get("ftol", 1e-4)), move=float(opt.get("move", 0.2)),
                    projection=bool(opt.get("projection", False)), beta_max=float(opt.get("beta_max", 8.0)),
                    eta=float(opt.get("eta", 0.5)), rtol=float(spec.get("rtol", 1e-6)), verbose=verbose)
    res, el, xp = optimize(comm, pmesh, float(m["E"]), float(m["nu"]), supports, loads, o, order=order,
                           thickness=float(m.get("thickness", 1.0)), plane=m.get("plane", "stress"),
                           passive=passive, log=say)
    path = _paraview(pmesh, outdir, el, xp, order)
    results = {"compliance": res.compliance, "volume_fraction": res.volume, "iterations": res.iterations,
               "converged": res.converged, "distributed": res.stats, "history": res.history,
               "design_vtk": os.path.relpath(path, outdir)}
    gather_limit = int(spec.get("gather_limit", 2_000_000))
    want = bool(opt.get("export")) or d == 2
    if want and refine == 0 and res.stats["elements"] <= gather_limit:
        gathered = _gather(comm, part, xp)
        if rank == 0:
            from ..workflow import _export, _smoothed_check, _smoothed_figure, build_material
            mesh = build_mesh(project)                     # the same (deterministic) serial mesh
            if d == 2:
                from .. import viz
                viz.save(viz.plot_density(mesh, gathered, title=f"MFEM design, {comm.Get_size()} rank(s)"),
                         os.path.join(outdir, "design.png"))
            sm = _smoothed_figure(opt, mesh, gathered, outdir, results, say, project)
            _smoothed_check(opt, mesh, gathered, sm, outdir, results, say, project,
                            float(opt.get("penal", 3.0)), float(opt.get("Emin", 1e-9)))
            _export(opt, mesh, gathered, outdir, build_material(project), results, say, smooth=sm)
    elif rank == 0 and opt.get("export"):
        why = (f"{refine} parallel refinement(s): the refined mesh exists only in pieces" if refine
               else f"the design has {res.stats['elements']:,} elements, more than gather_limit ({gather_limit:,})")
        results["export"] = {"skipped": f"{why}; open {os.path.relpath(path, outdir)} in ParaView"}
    summary = None
    if rank == 0:
        from ..io import write_json
        from ..workflow import provenance
        summary = {"name": project.get("name", "project"),
                   "mesh": {"type": "MFEM ParMesh", "n_elements_serial": n_serial, "refine": refine,
                            "n_elements": res.stats["elements"], "n_dofs": res.stats["dofs"], "fe_order": order},
                   "results": results, "runtime_s": round(time.perf_counter() - t0, 3), "adaptosop_version": __version__}
        try:
            summary["provenance"] = provenance(project=json.loads(json.dumps(project)))
        except Exception:  # noqa: BLE001 - provenance is optional
            pass
        write_json(os.path.join(outdir, "results.json"), summary)
        write_json(os.path.join(outdir, "project.json"), project)
    return comm.bcast(summary, root=0)
