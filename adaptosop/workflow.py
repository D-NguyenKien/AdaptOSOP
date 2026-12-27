# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Integrated workflow: one project file -> CAD -> Mesh -> FEM -> Optimisation -> Results.

A project is a JSON document (see examples/*.json).  Every run writes a self-contained
result folder with the input, mesh statistics, results, VTU/PNG files and a provenance
record (versions, parameters, timings) so the run can be reproduced and compared.
"""
from __future__ import annotations

import copy
import json
import os
import time

import numpy as np

from . import io, viz
from . import mesh as M
from .benchmarks.registry import provenance
from .fem import element_stress, nodal_average, nodal_stress, solve, von_mises
from .model import DirichletBC, LoadCase, Material, Mesh, NodalLoad, PressureLoad, TractionLoad


def load_project(path: str) -> dict:
    with open(path) as f:
        p = json.load(f)
    p.setdefault("name", os.path.splitext(os.path.basename(path))[0])
    return p


def build_mesh(project: dict) -> Mesh:
    g = project["geometry"]
    if g["type"] == "truss":
        m = Mesh(np.array(g["nodes"], float), np.array(g["bars"], int), "bar2")
        m.node_sets.update({k: np.array(v, int) for k, v in g.get("node_sets", {}).items()})
        return m
    ms = project.get("mesh", {})
    return M.generate(g, h=ms.get("h", 1.0), quad=ms.get("quad", False), refine=ms.get("refine"),
                      h_min=ms.get("h_min"), order=ms.get("order", 1),
                      serendipity=ms.get("serendipity", True))


def build_material(project: dict) -> Material:
    return Material(**project["material"])


def build_loadcase_fn(project: dict):
    """Function mesh -> LoadCase for the project's ``boundary_conditions`` and ``loads``.

    With ``load_cases`` (topology optimization), the function returns a list of LoadCase, one
    per entry {"name", "weight", "loads", "boundary_conditions" (optional, default: the
    project's)}; their weights are given by :func:`load_case_weights`.
    """
    if project.get("load_cases"):
        fns = [_single_loadcase_fn(lc.get("boundary_conditions", project.get("boundary_conditions", [])),
                                   lc.get("loads", [])) for lc in project["load_cases"]]
        return lambda mesh: [f(mesh) for f in fns]
    return _single_loadcase_fn(project.get("boundary_conditions", []), project.get("loads", []))


def load_case_weights(project: dict):
    if project.get("load_cases"):
        return [float(lc.get("weight", 1.0)) for lc in project["load_cases"]]
    return None


def _all_loads(project: dict) -> list:
    if project.get("load_cases"):
        return [ld for lc in project["load_cases"] for ld in lc.get("loads", [])]
    return project.get("loads", [])


def _all_bcs(project: dict) -> list:
    out = list(project.get("boundary_conditions", []))
    for lc in project.get("load_cases", []) or []:
        out += lc.get("boundary_conditions", [])
    return out


def _single_loadcase_fn(bcs_spec, loads_spec):

    def fn(mesh: Mesh) -> LoadCase:
        bcs, loads = [], []
        for b in bcs_spec:
            sets = b["set"] if isinstance(b["set"], list) else [b["set"]]
            nodes = np.unique(np.concatenate([mesh.node_sets[s] for s in sets]))
            bcs.append(DirichletBC(nodes, tuple(b.get("components", range(mesh.dim))), b.get("value", 0.0)))
        for ld in loads_spec:
            if ld["type"] == "force":
                loads.append(NodalLoad(mesh.node_sets[ld["set"]], np.array(ld["vector"], float)))
            elif ld["type"] == "traction":
                loads.append(TractionLoad(mesh.facet_sets[ld["set"]], np.array(ld["vector"], float)))
            elif ld["type"] == "pressure":
                loads.append(PressureLoad(mesh.facet_sets[ld["set"]], float(ld["value"])))
            else:
                raise ValueError(f"unknown load type {ld['type']}")
        return LoadCase(bcs=bcs, loads=loads)

    return fn


def load_resultants(project: dict, mesh: Mesh) -> list:
    """Total force of every load on the given mesh: [{"load_case", "type", "set", "resultant"}].
    Tractions and pressures are integrated over their facets; in 2D the result includes the
    thickness (resultant = traction x length x thickness)."""
    from .fem.solver import assemble_loads
    th = build_material(project).thickness
    cases = project.get("load_cases") or [{"name": None, "loads": project.get("loads", [])}]
    out = []
    for lc in cases:
        for ld in lc.get("loads", []):
            one = _single_loadcase_fn([], [ld])(mesh)
            F = assemble_loads(mesh, one, th).reshape(-1, mesh.dim).sum(axis=0)
            rec = {"type": ld["type"], "set": ld["set"], "resultant": [float(v) for v in F]}
            if lc.get("name") is not None:
                rec["load_case"] = lc["name"]
            out.append(rec)
    return out


def _resultant_text(r: dict) -> str:
    vec = ", ".join(f"{v:.4g}" for v in r["resultant"])
    return (f"load on '{r['set']}' ({r['type']}"
            + (f", load case '{r['load_case']}'" if "load_case" in r else "") + f"): resultant ({vec})")


def _stress_involved(opt: dict) -> bool:
    """Does the topology optimization use a stress measure (objective or constraint)?"""
    if opt.get("objective") == "stress":
        return True
    return any(c.get("type") == "stress" for c in opt.get("constraints", []) or [])


def _protect_options(opt: dict):
    """optimization.protect (default "auto": on when a stress measure is used) -> ProtectOptions or None."""
    from .opt.protect import protect_options
    spec = opt.get("protect", "auto")
    if spec == "auto":
        spec = _stress_involved(opt)
    return protect_options(spec)


def _volume_limit(opt: dict):
    vol = next((c.get("limit") for c in opt.get("constraints", []) or [] if c.get("type") == "volume"), None)
    return float(vol if vol is not None else opt["volfrac"]) if (vol is not None or "volfrac" in opt) else None


def _passive_fn(opt: dict, lcf=None, h0: float | None = None):
    """fn(mesh) -> (passive solid, passive void, elements left out of the stress measure).
    With protection on (optimization.protect, see adaptosop.opt.protect) and a load case function
    ``lcf``, the elements next to loads and supports are added to the passive solid set and,
    unless ``exclude_stress`` is false, left out of the stress measure."""
    po = _protect_options(opt) if lcf is not None else None
    prot = None
    if po is not None:
        from .opt.protect import protect_fn
        prot = protect_fn(po, lcf, h0, _volume_limit(opt))

    def fn(mesh: Mesh):
        s = [mesh.element_sets[n] for n in opt.get("passive_solid", []) if n in mesh.element_sets]
        v = [mesh.element_sets[n] for n in opt.get("passive_void", []) if n in mesh.element_sets]
        cat = lambda a: np.concatenate(a) if a else np.zeros(0, int)  # noqa: E731
        solid, void, ex = np.unique(cat(s)), np.unique(cat(v)), np.zeros(0, int)
        if prot is not None:
            pe = np.setdiff1d(prot(mesh), void)
            solid = np.union1d(solid, pe)
            if po.exclude_stress:
                ex = pe
        return solid, void, ex

    fn.protect = prot
    return fn


def _point_masses(spec: list, mesh: Mesh) -> list:
    """[{"set": name | "at": [x, y(, z)], "mass": m}, ...] -> [(node indices, mass), ...]."""
    out = []
    for pm in spec or []:
        if "set" in pm:
            nodes = mesh.node_sets[pm["set"]]
        else:
            d = np.linalg.norm(mesh.nodes - np.asarray(pm["at"], float)[None, :mesh.dim], axis=1)
            nodes = np.array([int(np.argmin(d))])
        out.append((nodes, float(pm["mass"])))
    return out


EXPORT_KEYS = ("iso", "smooth", "min_part", "thickness", "formats", "mesh_size", "splines", "step_surfaces",
               "smooth_timeout", "step_mesh_check", "fillet", "refine", "smooth_radius", "very_smooth")


def very_smooth_radius(spec) -> float:
    """export.very_smooth: true (the default radius), false / absent (0: off) or a radius in
    element sizes (0-10): also write design_smooth.step / .stl."""
    from .export import VERY_SMOOTH_RADIUS
    v = spec.get("very_smooth", False) if isinstance(spec, dict) else False
    if v is True:
        return VERY_SMOOTH_RADIUS
    if v is False or v is None:
        return 0.0
    if isinstance(v, bool) or not isinstance(v, (int, float)) or not 0 < v <= 10:
        raise ValueError("very_smooth must be true, false or a radius from 0 to 10 element sizes")
    return float(v)


def smoothed_figure_radius(opt: dict) -> float:
    """optimization.smoothed_figure: true / absent (the default radius), false (0: off) or a
    radius in element sizes (0-10) of the strongly smoothed design drawn in design_smoothed.png."""
    from .smooth_design import SMOOTH_FIGURE_RADIUS
    v = opt.get("smoothed_figure", True) if isinstance(opt, dict) else True
    if v is True or v is None:
        return SMOOTH_FIGURE_RADIUS
    if v is False:
        return 0.0
    if isinstance(v, bool) or not isinstance(v, (int, float)) or not 0 < v <= 10:
        raise ValueError("smoothed_figure must be true, false or a radius from 0 to 10 element sizes")
    return float(v)


def _anchor_sets_dirs(project, mesh: Mesh) -> list:
    """:func:`_anchor_sets` with the direction of each load set (for the arrows of figures)."""
    if project is None:
        return []
    dirs = {}
    for ld in _all_loads(project):
        vec = ld.get("vector")
        if isinstance(vec, (list, tuple)) and ld.get("set") is not None and not isinstance(ld.get("set"), list):
            dirs.setdefault(ld["set"], np.asarray(vec, float))
    return [(k, n, nodes, dirs.get(n) if k == "load" else None) for k, n, nodes in _anchor_sets(project, mesh)]


def _smoothed_figure(opt: dict, mesh: Mesh, xphys, outdir: str, results: dict, step, project=None):
    """design_smoothed.png (GitHub issue #23): the design after the run next to the strongly
    smoothed design. Returns the 2D smoothed design (reused by the very smooth export) or None."""
    radius = smoothed_figure_radius(opt)
    if radius <= 0:
        return None
    from .smooth_design import smooth_design_2d, smoothed_figure
    try:
        sdz = None
        if mesh.dim == 2:
            eo = _export_options(opt["export"]) if opt.get("export") else None
            sdz = smooth_design_2d(mesh, np.asarray(xphys, float), radius,
                                   min_part=eo.min_part if eo is not None else 0.01)
        s = smoothed_figure(mesh, xphys, os.path.join(outdir, "design_smoothed.png"), radius,
                            _anchor_sets_dirs(project, mesh), smooth=sdz)
    except Exception as exc:           # noqa: BLE001 - the run's results are written anyway
        step(f"strongly smoothed design figure not written: {exc}")
        return None
    results["smoothed_figure"] = s
    step(f"strongly smoothed design: design_smoothed.png (densities blended over {radius:g} element sizes; "
         f"volume {100 * s['volume_ratio']:.1f}% of the design)")
    if s.get("changed"):
        step(f"note: the strongly smoothed design has {s['n_parts']} part(s) and {s['n_holes']} hole(s) "
             f"(design: {s['design_n_parts']} and {s['design_n_holes']}); a smaller smoothed_figure radius "
             "keeps more of the design")
    for w in (s.get("criteria") or {}).get("warnings", []):
        step(f"note (strongly smoothed design): {w}")
    if (s.get("criteria") or {}).get("error"):
        step(f"criteria of the strongly smoothed design not measured: {s['criteria']['error']}")
    return sdz


def smoothed_check_enabled(opt: dict) -> bool:
    v = opt.get("smoothed_check", True)
    if not isinstance(v, bool):
        raise ValueError("optimization.smoothed_check must be true or false")
    return v


def _smoothed_check(opt: dict, mesh: Mesh, xphys, sdz, outdir: str, results: dict, step, project,
                    penal: float = 3.0, Emin: float = 1e-9):
    """smoothed_check.png and results["smoothed_check"] (GitHub issue #25): the strongly smoothed
    2D design re-meshed and re-analysed, against the optimized design and the initial domain."""
    if sdz is None or not smoothed_check_enabled(opt):
        return
    from .smooth_check import WORSE, check_smoothed_2d, figure
    try:
        t0 = time.perf_counter()
        ch = check_smoothed_2d(project, mesh, xphys, sdz, penal=penal, Emin=Emin)
        figure(ch, os.path.join(outdir, "smoothed_check.png"), _anchor_sets_dirs(project, mesh),
               _anchor_sets_dirs(project, ch["smoothed"].mesh))
    except Exception as exc:           # noqa: BLE001 - the run's results are written anyway
        step(f"strongly smoothed design not re-analysed: {exc}")
        results["smoothed_check"] = {"error": str(exc)}
        return
    tab = ch["table"]
    tab["time_s"] = time.perf_counter() - t0
    results["smoothed_check"] = tab
    o, s, c = tab["optimized"], tab["smoothed"], tab["change_smoothed_vs_optimized"]
    step(f"strongly smoothed design re-meshed ({s['n_elements']} elements) and re-analysed: smoothed_check.png; "
         f"compliance {s['compliance']:.4g} (after run {o['compliance']:.4g}, {100 * c['compliance']:+.1f}%), "
         f"99th-percentile von Mises {s['von_mises_p99']:.4g} ({100 * c['von_mises_p99']:+.1f}%), "
         f"largest {s['max_von_mises']:.4g} ({100 * c['max_von_mises']:+.1f}%)")
    if tab["worse"]:
        what = " and ".join({"compliance": "the compliance", "von_mises_p99": "the stress"}[k] for k in tab["worse"])
        step(f"note: {what} of the strongly smoothed design is more than {100 * WORSE:.0f}% higher than after the "
             "run; check smoothed_check.png, or use a smaller smoothed_figure radius")


def _export_options(spec):
    """optimization.export: true or {iso, smooth, min_part, thickness, formats, mesh_size, splines,
    step_surfaces, smooth_timeout, step_mesh_check, fillet, refine, smooth_radius, very_smooth}
    (very_smooth: see :func:`very_smooth_radius`; it is not an ExportOptions field)."""
    from .export import ExportOptions
    if spec is True:
        return ExportOptions()
    if not isinstance(spec, dict):
        raise ValueError("export must be true or an object")
    unknown = set(spec) - set(EXPORT_KEYS)
    if unknown:
        raise ValueError(f"unknown export options {sorted(unknown)}; allowed: {list(EXPORT_KEYS)}")
    very_smooth_radius(spec)
    return ExportOptions(**{k: v for k, v in spec.items() if k != "very_smooth"})


def _anchor_sets(project: dict, mesh: Mesh) -> list:
    """[(kind, set name, node indices)] of the supports and loads of the project (all load cases)."""
    bcs = list(project.get("boundary_conditions", []))
    loads = _all_loads(project)
    for lc in project.get("load_cases", []) or []:
        bcs += lc.get("boundary_conditions", [])
    out, seen = [], set()
    for kind, items in (("support", bcs), ("load", loads)):
        for it in items:
            for name in (it.get("set") if isinstance(it.get("set"), list) else [it.get("set")]):
                if name is None or (kind, name) in seen:
                    continue
                seen.add((kind, name))
                if name in mesh.node_sets:
                    nodes = mesh.node_sets[name]
                elif name in mesh.facet_sets:
                    nodes = np.unique(np.asarray(mesh.facet_sets[name]).ravel())
                else:
                    continue
                out.append((kind, name, np.asarray(nodes, int)))
    return out


def _nearest_anchor(points, mesh: Mesh, anchor_sets, tol: float) -> list:
    """For each point, "support 'name'" / "load 'name'" of the nearest anchor set within tol, or None."""
    from scipy.spatial import cKDTree
    if not anchor_sets or len(points) == 0:
        return [None] * len(points)
    X = mesh.nodes
    idx = np.concatenate([a[2] for a in anchor_sets])
    lab = np.concatenate([[i] * len(a[2]) for i, a in enumerate(anchor_sets)])
    d, j = cKDTree(X[idx]).query(np.asarray(points, float)[:, :mesh.dim])
    return [f"{anchor_sets[lab[k]][0]} '{anchor_sets[lab[k]][1]}'" if dd <= tol else None for dd, k in zip(d, j)]


def _export(opt: dict, mesh: Mesh, xphys, outdir: str, material, results: dict, step, project=None,
            smooth=None):
    """Write design.step / design.stl (and design_2d.step in 2D) when optimization.export is set.
    In 2D, sharp corners where the design meets a support or a load are reported (and filleted
    with export.fillet). ``smooth``: the 2D strongly smoothed design of design_smoothed.png,
    reused by the very smooth export when the radii agree."""
    if not opt.get("export"):
        return
    from .export import SHARP_CORNER, export_design, export_very_smooth
    eo = _export_options(opt["export"])
    step("export design (" + ", ".join(eo.formats) + ")")
    thick = eo.thickness if eo.thickness is not None else material.thickness
    sets = _anchor_sets(project, mesh) if project is not None else []
    anchors = mesh.nodes[np.unique(np.concatenate([a[2] for a in sets]))] if sets else None
    r = export_design(mesh, np.asarray(xphys, float), os.path.join(outdir, "design"), eo, thickness=thick,
                      anchors=anchors)
    s = r.summary()
    s["files"] = {k: os.path.basename(v) for k, v in s["files"].items()}
    results["export"] = s
    radius = very_smooth_radius(opt["export"])
    if radius > 0:
        step(f"very smooth export (design_smooth: densities blended over {radius:g} element sizes)")
        results["export_smooth"] = very_smooth_summary(
            export_very_smooth(mesh, np.asarray(xphys, float), os.path.join(outdir, "design"), radius, eo,
                               thickness=thick, anchors=anchors,
                               smooth=smooth if smooth is not None and smooth.radius == radius else None), step)
    if mesh.dim == 2 and r.corners:
        h = float(np.median(mesh.element_size()))
        where = _nearest_anchor([[c["x"], c["y"]] for c in r.corners], mesh, sets, 1.5 * h)
        sharp = []
        for c, w in zip(r.corners, where):
            c["at"] = w
            if w is not None and c["angle"] < SHARP_CORNER:
                sharp.append(c)
        filleted = [c for c in sharp if c["fillet"] > 0]
        left = [c for c in sharp if c["fillet"] == 0]
        if filleted:
            step(f"exported design: {len(filleted)} sharp corner(s) at supports / loads rounded "
                 f"(fillet radius {max(c['fillet'] for c in filleted):.3g})")
        if left:
            by = {}
            for c in left:
                by.setdefault(c["at"], []).append(f"({c['x']:.4g}, {c['y']:.4g}), {c['angle']:.0f} deg")
            txt = "; ".join(f"{len(v)} at {k}: " + ", ".join(v) for k, v in by.items())
            step(f"exported design: sharp corner(s) where the design meets a support or load ({txt}); "
                 "consider fillets (export.fillet) or a protected region (optimization.protect)")
        s["sharp_corners"] = len(sharp)


def very_smooth_summary(r, step=print) -> dict:
    """Summary of a very smooth export, with a note when the blending changed the topology of
    the design (parts or through-holes) or the smooth STEP could not be built."""
    s = r.summary()
    s["files"] = {k: os.path.basename(v) for k, v in s["files"].items()}
    sm = s.get("smoothing") or {}
    if sm.get("changed"):
        step(f"note: the very smooth design has {sm['n_parts'][1]} part(s) and {sm['holes'][1]} through-hole(s) "
             f"(design: {sm['n_parts'][0]} and {sm['holes'][0]}); a smaller very_smooth radius keeps more "
             "of the design")
    if "fallback" in (s.get("step_info") or {}):
        step("note: " + s["step_info"]["fallback"])
    return s


def export_result_very_smooth(source: str, radius: float | None = None, formats=("step", "stl"),
                              output: str | None = None, verbose: bool = True) -> dict:
    """The very smooth files of a finished topology run (result folder or results.vtu):
    ``design_smooth.step`` / ``.stl`` next to the design files, with the export settings of the
    project file in the folder (if any). Returns the export summary."""
    from .export import VERY_SMOOTH_RADIUS, export_very_smooth
    from .io import read_vtu
    vtu = os.path.join(source, "results.vtu") if os.path.isdir(source) else source
    if not os.path.exists(vtu):
        raise FileNotFoundError(f"no results.vtu in {source}")
    mesh, _, cells = read_vtu(vtu)
    if "density" not in cells:
        raise ValueError(f"{vtu} has no 'density' cell field (not a topology optimization result)")
    folder = os.path.dirname(os.path.abspath(vtu))
    eo, thick = None, None
    pj = os.path.join(folder, "project.json")
    if os.path.exists(pj):
        with open(pj) as f:
            proj = json.load(f)
        spec = (proj.get("optimization") or {}).get("export")
        if spec:
            eo = _export_options(spec)
        thick = (eo.thickness if eo is not None else None) or proj.get("material", {}).get("thickness")
    if eo is not None:
        from dataclasses import replace
        eo = replace(eo, formats=tuple(formats))
    else:
        from .export import ExportOptions
        eo = ExportOptions(formats=tuple(formats))
    radius = VERY_SMOOTH_RADIUS if radius is None else float(radius)
    base = output or os.path.join(folder, "design")
    say = print if verbose else (lambda *a: None)
    r = export_very_smooth(mesh, cells["density"], base, radius, eo,
                           thickness=float(thick) if thick else None)
    return very_smooth_summary(r, say)


# ----------------------------------------------------------------------------- plane frames
def build_frame(project: dict):
    """Frame model, loads and supports of a project with geometry type 'frame'."""
    from .fem.frame import Frame, Section
    g, mat = project["geometry"], project["material"]
    fr = Frame(np.array(g["nodes"], float), np.array(g["members"], int), float(mat["E"]), float(mat.get("rho", 0.0)),
               Section(**g.get("section", {})), {k: np.array(v, int) for k, v in g.get("node_sets", {}).items()})
    supports = [(fr.node_sets[b["set"]], tuple(b.get("components", (0, 1, 2)))) for b in project.get("boundary_conditions", [])]
    loads = [(fr.node_sets[ld["set"]], tuple(ld["vector"])) for ld in project.get("loads", [])]
    sizes = np.broadcast_to(np.asarray(g.get("sizes", g.get("size", 1.0)), float), (fr.n_members,)).copy()
    return fr, loads, supports, sizes


def _frame_summary(fr) -> dict:
    return {"etype": "frame2 (beam-column)", "n_nodes": int(len(fr.nodes)), "n_elements": int(fr.n_members),
            "n_dofs": int(fr.n_dofs), "node_sets": sorted(fr.node_sets)}


def _validate_frame(project: dict, errors: list, warnings: list):
    g = project["geometry"]
    for key in ("nodes", "members"):
        if key not in g:
            errors.append(f"frame geometry needs '{key}'")
    if errors:
        return None
    sets = g.get("node_sets", {})
    for b in project.get("boundary_conditions", []):
        if b.get("set") not in sets:
            errors.append(f"boundary condition set '{b.get('set')}' not found; available: {sorted(sets)}")
        if any(c not in (0, 1, 2) for c in b.get("components", (0, 1, 2))):
            errors.append("frame support components must be among 0 (u), 1 (v), 2 (rotation)")
    for ld in project.get("loads", []):
        if ld.get("type", "force") != "force":
            errors.append("frame loads must be of type 'force' (Fx, Fy[, Mz]) at a node set")
        if ld.get("set") not in sets:
            errors.append(f"load set '{ld.get('set')}' not found; available: {sorted(sets)}")
        elif len(ld.get("vector", [])) not in (2, 3):
            errors.append(f"load vector on '{ld['set']}' must have 2 or 3 components (Fx, Fy[, Mz])")
    if "E" not in project.get("material", {}):
        errors.append("frame material needs E")
    opt = project.get("optimization")
    if opt is not None and opt.get("type") != "frame_sizing":
        errors.append("a frame geometry supports optimization type 'frame_sizing' only")
    if opt is not None and "stress_limit" not in opt:
        errors.append("frame_sizing needs stress_limit")
    if errors:
        return None
    try:
        fr, *_ = build_frame(project)
    except (ValueError, TypeError, KeyError) as exc:
        errors.append(f"invalid frame: {exc}")
        return None
    if opt is not None and fr.rho <= 0:
        errors.append("frame_sizing needs a positive material density rho (weight objective)")
    return _frame_summary(fr)


def _run_frame(project: dict, outdir: str, step) -> dict:
    from .fem.frame import frame_loads, frame_supports, solve_frame
    fr, loads, supports, sizes = build_frame(project)
    opt = project.get("optimization")
    results = {}
    if opt is None:
        step("linear static frame analysis")
        _, u = solve_frame(fr, sizes, frame_loads(fr, loads), frame_supports(fr, supports))
        sig = fr.stresses(sizes, u)
        results.update({"max_displacement": float(np.abs(np.delete(u, np.s_[2::3])).max()),
                        "max_stress": float(np.abs(sig).max()), "weight": fr.weight(sizes) if fr.rho > 0 else None,
                        "displacement": u.reshape(-1, 3).tolist(), "member_stress": np.abs(sig).max(axis=1).tolist()})
    else:
        from .opt.frame_sizing import FrameSizingProblem, solve_frame_sizing
        step("frame sizing optimisation (SLSQP, analytic sensitivities)")
        prob = FrameSizingProblem(fr, loads, supports, stress_limit=opt["stress_limit"],
                                  disp_limit=opt.get("disp_limit"), s_min=opt.get("s_min", 1.0),
                                  s_max=opt.get("s_max", 100.0))
        r = solve_frame_sizing(prob, s0=sizes if "sizes" in project["geometry"] else None,
                               maxiter=opt.get("max_iter", 200))
        results.update({k: r[k] for k in ("weight", "sizes", "success", "n_iter", "max_stress_ratio",
                                          "max_disp_ratio", "stress")})
        sizes = r["sizes"]
    viz.save(viz.plot_frame(fr, sizes, title="frame: member sizes"), os.path.join(outdir, "frame.png"))
    return results


OPTIMIZATION_TYPES = ("topology", "shape_rbf", "sizing", "frame_sizing")
LOAD_TYPES = ("force", "traction", "pressure")
SIMP_KEYS = ("volfrac", "penal", "rmin", "move", "max_iter", "tol", "filter", "projection",
             "beta", "beta_max", "beta_interval", "eta", "ctol")
BESO_KEYS = ("volfrac", "er", "ar_max", "rmin", "penal", "xmin", "tau", "max_iter")
STRESS_KEYS = BESO_KEYS + ("pnorm", "q", "stress_weight", "jump_tol")
FREQUENCY_KEYS = ("volfrac", "penal", "rmin", "move", "eta_oc", "max_iter", "tol", "ftol", "n_modes",
                  "mode_tol", "projection", "beta", "beta_max", "beta_interval", "eta", "aggregate", "drop_tol")
TOPOLOGY_METHODS = ("simp", "beso", "ipopt", "mma", "gcmma", "slsqp")
NLP_METHODS = ("ipopt", "mma", "gcmma", "slsqp")
TOPOLOGY_OBJECTIVES = ("compliance", "stress", "frequency")
NLP_OBJECTIVES = ("compliance", "volume", "stress", "frequency", "buckling", "thermal_compliance")
NLP_KEYS = ("objective", "constraints", "penal", "rmin", "projection", "beta", "beta_max", "eta", "pnorm", "q",
            "n_modes", "outer", "inner_iter", "tol", "outer_tol", "scale", "x0", "move", "hessian", "fallback",
            "kmin", "penal_th")
ANALYSIS_TYPES = ("static", "modal", "heat", "transient_heat", "thermal_stress", "dynamic", "harmonic",
                  "nonlinear", "buckling")


COUPLED_ANALYSES = ("heat", "thermal_stress", "nonlinear")


def coupled_analysis(project: dict) -> str | None:
    """The analysis type when a topology optimization runs on heat conduction, thermal stress
    or a nonlinear (hyperelastic) analysis instead of linear statics; otherwise None."""
    an = (project.get("analysis") or {}).get("type", "static")
    opt = project.get("optimization") or {}
    return an if opt.get("type") == "topology" and an in COUPLED_ANALYSES else None


def with_coupled_defaults(project: dict) -> dict:
    """A coupled topology optimization runs with MMA by default (the optimality criteria and
    BESO update the linear compliance only); heat conduction minimizes the thermal compliance."""
    kind = coupled_analysis(project)
    if kind is None:
        return project
    o = dict(project["optimization"])
    o.setdefault("method", "mma")
    if kind == "heat":
        o.setdefault("objective", "thermal_compliance")
    return {**project, "optimization": o}


def _nlp_options(opt: dict, method: str):
    """NLPOptions of a gradient-based (IPOPT/SLSQP) topology optimization. ``volfrac`` is a
    shortcut for a volume constraint."""
    from .opt.gradient import NLPOptions
    kw = {k: opt[k] for k in NLP_KEYS if k in opt}
    cons = [dict(c) for c in kw.get("constraints", [])]
    if "volfrac" in opt and not any(c.get("type") == "volume" for c in cons):
        cons.append({"type": "volume", "limit": opt["volfrac"]})
    kw["constraints"] = cons
    kw.setdefault("objective", "compliance")
    return NLPOptions(solver=method, **kw)


def _check_adaptive_topology(opt: dict, errors: list):
    from .amr.adapt import AdaptiveTopologyOptions
    a = opt["adaptive"]
    if isinstance(a, bool):
        return
    if not isinstance(a, dict):
        errors.append("optimization.adaptive must be true, false or a dict of options")
        return
    try:
        AdaptiveTopologyOptions(**{k: v for k, v in a.items() if k != "h0"})
    except (TypeError, ValueError) as exc:
        errors.append(f"invalid optimization.adaptive options: {exc}")


def adaptive_setting(project: dict) -> dict:
    """Adaptive mesh of a topology optimization (on by default).

    ``optimization.adaptive``: missing (default) -> on wherever it is available, otherwise a
    uniform mesh with the reason; ``false`` -> uniform mesh; ``true`` or a dict of options ->
    on (an error if it is not available). Returns ``{"used": bool, "requested": "default" |
    "on" | "off", "reason": str, "options": dict | None}``. By default the mesh size h is the
    resolution of the design: the adaptive mesh starts at 2h (option h0), is refined down to h/2
    along the design boundary and coarsened up to 4h in the void, in 3 cycles. With a dict of
    options, h is the starting size (h_max = h, h_min = h/4 unless given)."""
    opt = project.get("optimization") or {}
    a = opt.get("adaptive", None)
    requested = "default" if a is None else ("off" if a is False else "on")
    if requested == "off":
        return {"used": False, "requested": "off", "reason": "switched off (\"adaptive\": false)", "options": None}
    ms = project.get("mesh", {})
    objective, method = _topology_kind(opt)
    why = None
    if method == "beso":
        why = "BESO (also used for the stress objective) runs on a fixed mesh; use 'simp', 'mma' or 'ipopt' for an adaptive mesh"
    elif ms.get("quad"):
        why = "quadrilateral / hexahedral meshes are not adapted (mesh.quad); use triangles / tetrahedra"
    elif ms.get("order", 1) != 1:
        why = "the adaptive loop uses linear elements (mesh.order = 1)"
    elif project.get("geometry", {}).get("type") in ("truss", "frame"):
        why = "not a continuum geometry"
    if why:
        return {"used": False, "requested": requested, "reason": why, "options": None}
    h = float(ms.get("h", 4.0))
    if isinstance(a, dict):      # explicit options: the mesh size h is the starting size
        o = {"h0": h, "h_max": h, "h_min": h / 4.0, **a}
    else:                        # default: h is the resolution of the design; the adaptive mesh
        # starts at 2h, is refined to h/2 along the design boundary and coarsened to 4h in the void
        o = {"h0": 2.0 * h, "h_max": 4.0 * h, "h_min": 0.5 * h}
    o.setdefault("cycles", 3)
    if method == "simp" and "max_iter" in opt:
        o.setdefault("final_iters", opt["max_iter"])
    return {"used": True, "requested": requested,
            "reason": "on by default (set \"adaptive\": false for a uniform mesh)" if requested == "default"
            else "requested in the project file", "options": o}


def _h0(opt: dict) -> float:
    return float(opt["adaptive"]["h0"])


def _adaptive_kw(a: dict) -> dict:
    return {k: v for k, v in a.items() if k != "h0"}


def _topology_kind(opt: dict) -> tuple[str, str]:
    """(objective, method) of a topology optimization. Default method: MMA when the problem
    has a list of constraints or the objective is volume or buckling (these need a general
    nonlinear programming method); otherwise SIMP-OC, and BESO for the stress objective."""
    obj = opt.get("objective", "compliance")
    if opt.get("constraints") or obj in ("volume", "buckling", "thermal_compliance"):
        default = "mma"
    else:
        default = {"stress": "beso"}.get(obj, "simp")
    return obj, opt.get("method", default)


def validate_project(project: dict, mesh: Mesh | None = None) -> dict:
    """Check a project without solving it.

    Verifies the required sections, builds the geometry and mesh, and checks that every
    boundary-condition, load and passive-region name refers to a set that exists in the mesh.
    Returns ``{"valid": bool, "errors": [...], "warnings": [...], "mesh": summary | None}``.
    """
    errors, warnings = [], []
    from .dist.project import is_distributed
    if is_distributed(project):                       # structured grid, built rank by rank at run time
        from .dist.project import backend, grid_of, validate as dvalidate
        errors = [f"missing required section '{k}'" for k in ("geometry", "material") if k not in project]
        if not errors:
            errors = dvalidate(project)
        summary = None
        if not errors and backend(project) == "mfem":    # unstructured: mesh it here to check the set names
            from .mfem_core.project import mesh_summary, validate as mvalidate
            try:
                mesh = mesh if mesh is not None else build_mesh(project)
                errors = mvalidate(project, mesh)
                summary = mesh_summary(project, mesh)
            except Exception as exc:  # noqa: BLE001
                errors.append(f"meshing failed: {exc}")
            from .mfem_core import available
            if not available():
                warnings.append("PyMFEM is not installed here (pip install mfem mfem-mpich); the run needs it")
        elif not errors:
            try:
                nel, _ = grid_of(project)
                d = len(nel)
                summary = {"type": "structured " + ("hex8" if d == 3 else "quad4"), "grid": list(nel),
                           "n_elements": int(np.prod(nel)), "n_dofs": int(np.prod(np.array(nel) + 1)) * d}
            except (ValueError, KeyError) as exc:
                errors.append(str(exc))
        return {"valid": not errors, "errors": errors, "warnings": warnings, "mesh": summary}
    project = with_coupled_defaults(project)
    for key in ("geometry", "material"):
        if key not in project:
            errors.append(f"missing required section '{key}'")
    if "units" in project:
        from .report_html import units_of
        try:
            units_of(project)
        except ValueError as exc:
            errors.append(str(exc))
    if not _all_bcs(project) and project.get("analysis", {}).get("type") not in ("heat", "transient_heat"):
        errors.append("no boundary_conditions: the structure would be unconstrained")
    if project.get("geometry", {}).get("type") == "frame":
        summary = _validate_frame(project, errors, warnings)
        return {"valid": not errors, "errors": errors, "warnings": warnings, "mesh": summary}
    try:
        from .geometry import unused_keys
        extra = unused_keys(project.get("geometry", {}))
    except (OSError, TypeError):       # no source available (frozen install)
        extra = []
    if extra:
        warnings.append(f"geometry type {project['geometry'].get('type')!r} does not use "
                        + ", ".join(repr(k) for k in extra) + "; these keys are ignored")
    opt = project.get("optimization")
    if "loads" in project and "load_cases" in project:
        errors.append("give either 'loads' or 'load_cases', not both")
    if project.get("load_cases") and (opt is None or opt.get("type") != "topology"):
        errors.append("'load_cases' (several load cases) is supported for topology optimization only")
    an = project.get("analysis", {}).get("type", "static")
    if an not in ANALYSIS_TYPES:
        errors.append(f"analysis.type must be one of {ANALYSIS_TYPES}")
    elif an == "modal":
        if opt is not None:
            errors.append("analysis 'modal' cannot be combined with an optimization")
        if float(project.get("material", {}).get("rho", 0.0)) <= 0:
            errors.append("modal analysis needs a positive material density rho")
    elif an != "static":
        from .physics_workflow import validate_physics
        validate_physics(project, project["analysis"], errors, warnings)
    if opt is not None and opt.get("type") not in OPTIMIZATION_TYPES:
        errors.append(f"optimization.type must be one of {OPTIMIZATION_TYPES}")
    for ld in _all_loads(project):
        if ld.get("type") not in LOAD_TYPES:
            errors.append(f"load type must be one of {LOAD_TYPES}, got {ld.get('type')!r}")
    if "material" in project:
        try:
            build_material(project)
        except TypeError as exc:
            errors.append(f"invalid material: {exc}")
    from .fem.solver import SOLVERS
    if project.get("solver", {}).get("method", "direct") not in SOLVERS:
        errors.append(f"solver.method must be one of {SOLVERS}")
    if project.get("solver", {}).get("pc", "gamg") not in ("gamg", "hypre"):
        errors.append("solver.pc must be 'gamg' or 'hypre' (PETSc preconditioner)")
    ms = project.get("mesh", {})
    if ms.get("order", 1) not in (1, 2):
        errors.append("mesh.order must be 1 (linear) or 2 (quadratic)")
    elif ms.get("order", 1) == 2:
        if not isinstance(ms.get("serendipity", True), bool):
            errors.append("mesh.serendipity must be true (quad8/hex20) or false (quad9)")
        if (opt or {}).get("adaptive"):
            errors.append("adaptive topology optimization uses linear elements: set mesh.order to 1, "
                          "or \"adaptive\": false")
    if ("adaptive" in ms or (opt or {}).get("adaptive")) and ms.get("quad"):
        errors.append("adaptive refinement remeshes with triangles / tetrahedra: mesh.quad must be false")
    if "adaptive" in ms:
        try:
            from .amr.adapt import AMROptions
            AMROptions(**ms["adaptive"])
        except TypeError as exc:
            errors.append(f"invalid mesh.adaptive options: {exc}")
    if "adaptive" in ms and opt is not None:
        errors.append("mesh.adaptive (adaptive analysis) cannot be combined with an optimization; "
                      "use optimization.adaptive for adaptive topology optimization")
    if opt is not None and opt.get("type") == "frame_sizing":
        errors.append("frame_sizing requires a frame geometry (type 'frame')")
    if opt is not None and opt.get("type") == "topology":
        objective, method = _topology_kind(opt)
        coupled = coupled_analysis(project)
        if coupled is not None and method not in NLP_METHODS:
            errors.append(f"a topology optimization with {coupled} analysis needs a gradient-based method: "
                          "use method 'mma', 'gcmma' or 'ipopt'")
        try:
            if method in NLP_METHODS:
                from .opt.gradient import ipopt_available
                no = _nlp_options(opt, method)
                kinds = {no.objective} | {c["type"] for c in no.constraints}
                if method == "ipopt" and not ipopt_available():
                    errors.append("method 'ipopt' needs IPOPT: install the Ipopt library and 'pip install cyipopt' "
                                  "(see the documentation), or use method 'mma' (no extra dependency)")
                if "frequency" in kinds and float(project.get("material", {}).get("rho", 0.0)) <= 0:
                    errors.append("frequency responses need a positive material density rho")
                if "frequency" in kinds and project.get("load_cases"):
                    errors.append("frequency responses use the boundary conditions only: remove 'load_cases'")
                avail = {"heat": {"thermal_compliance"}, "nonlinear": {"compliance"},
                         "thermal_stress": {"compliance"} if "temperature" in project.get("analysis", {})
                         else {"compliance", "thermal_compliance"}}.get(coupled)
                if avail is not None and not kinds <= avail | {"volume"}:
                    errors.append(f"with {coupled} analysis the optimization responses are "
                                  f"{sorted(avail | {'volume'})}; not available: {sorted(kinds - avail - {'volume'})}")
                elif avail is None and "thermal_compliance" in kinds:
                    errors.append("thermal_compliance needs analysis.type 'heat' or 'thermal_stress'")
                if kinds & {"compliance", "stress", "buckling"} and not _all_loads(project) \
                        and coupled != "thermal_stress":
                    errors.append("compliance, stress and buckling responses need loads")
                if "buckling" in kinds and project.get("load_cases"):
                    warnings.append("buckling responses use the first load case")
                if "adaptive" in opt:
                    _check_adaptive_topology(opt, errors)
                unknown = set(opt) - set(NLP_KEYS) - {"type", "method", "volfrac", "passive_solid", "passive_void", "adaptive",
                                                       "point_masses", "export", "retry", "preflight", "protect",
                                                       "on_infeasible", "smoothed_figure", "smoothed_check"}
                for k in sorted(unknown):
                    warnings.append(f"option '{k}' is not used by method '{method}'")
            elif objective not in TOPOLOGY_OBJECTIVES:
                errors.append(f"optimization.objective must be one of {TOPOLOGY_OBJECTIVES}")
            elif objective == "stress":
                from .opt.stress import StressOptions
                if method != "beso":
                    errors.append("the stress objective is solved by BESO: use method 'beso'")
                StressOptions(**{k: opt[k] for k in STRESS_KEYS if k in opt})
                if opt.get("adaptive"):
                    errors.append("adaptive remeshing is not available with BESO: use method 'mma' or 'ipopt' for "
                                  "stress problems with adaptive refinement, or \"adaptive\": false")
            elif objective == "frequency":
                from .opt.frequency import FrequencyOptions
                if method != "simp":
                    errors.append("the frequency objective is solved by SIMP: use method 'simp'")
                FrequencyOptions(**{k: opt[k] for k in FREQUENCY_KEYS if k in opt})
                if float(project.get("material", {}).get("rho", 0.0)) <= 0:
                    errors.append("frequency optimization needs a positive material density rho")
                if "adaptive" in opt:
                    _check_adaptive_topology(opt, errors)
                if project.get("load_cases"):
                    errors.append("the frequency objective uses the boundary conditions only: remove 'load_cases'")
            elif method == "beso":
                from .opt.beso import BESOOptions
                BESOOptions(**{k: opt[k] for k in BESO_KEYS if k in opt})
                if opt.get("adaptive"):
                    errors.append("adaptive remeshing is not available with BESO (use 'simp', 'mma' or 'ipopt', "
                                  "or \"adaptive\": false)")
                for k in ("projection", "filter", "move", "beta", "beta_max", "beta_interval", "eta"):
                    if k in opt:
                        warnings.append(f"option '{k}' is a SIMP option and is ignored by BESO")
            elif method == "simp":
                from .opt.topology import SIMPOptions
                SIMPOptions(**{k: opt[k] for k in SIMP_KEYS if k in opt})
                if "adaptive" in opt:
                    _check_adaptive_topology(opt, errors)
                if project.get("load_cases") and opt.get("adaptive", True) is not False:
                    warnings.append("adaptive remeshing estimates the error of the first load case only")
            else:
                errors.append(f"optimization.method must be one of {TOPOLOGY_METHODS}")
            if opt.get("export"):
                _export_options(opt["export"])
            smoothed_figure_radius(opt)
            smoothed_check_enabled(opt)
            if "on_infeasible" in opt:
                from .remedy import mode as _remedy_mode
                _remedy_mode(opt)
            if "protect" in opt and opt["protect"] != "auto":
                po = _protect_options(opt)
                if po is not None and not _stress_involved(opt) and isinstance(opt["protect"], dict) \
                        and opt["protect"].get("exclude_stress"):
                    warnings.append("optimization.protect keeps the regions at loads and supports solid; "
                                    "no stress measure is used, so exclude_stress has no effect")
        except (TypeError, ValueError) as exc:
            errors.append(f"invalid topology options: {exc}")
    if errors:
        return {"valid": False, "errors": errors, "warnings": warnings, "mesh": None}
    try:
        mesh = mesh or build_mesh(project)
    except Exception as exc:  # geometry or meshing failure
        return {"valid": False, "errors": [f"geometry/mesh failed: {exc}"], "warnings": warnings, "mesh": None}
    for b in _all_bcs(project):
        for s in (b["set"] if isinstance(b["set"], list) else [b["set"]]):
            if s not in mesh.node_sets:
                errors.append(f"boundary condition set '{s}' not found; available: {sorted(mesh.node_sets)}")
    for ld in _all_loads(project):
        sets = mesh.facet_sets if ld["type"] in ("traction", "pressure") else mesh.node_sets
        if ld.get("set") not in sets:
            errors.append(f"load set '{ld.get('set')}' not found; available: {sorted(sets)}")
        elif ld["type"] == "pressure":
            if "value" not in ld:
                errors.append(f"pressure load on '{ld['set']}' needs 'value'")
        elif len(ld.get("vector", [])) != mesh.dim:
            errors.append(f"load vector on '{ld['set']}' must have {mesh.dim} components")
    th = project.get("thermal", {})
    for t in th.get("temperatures", []):
        for s in (t["set"] if isinstance(t["set"], list) else [t["set"]]):
            if s not in mesh.node_sets:
                errors.append(f"temperature set '{s}' not found; available: {sorted(mesh.node_sets)}")
    for ld in th.get("loads", []):
        if ld.get("type") in ("flux", "convection"):
            for s in (ld["set"] if isinstance(ld["set"], list) else [ld["set"]]):
                if s not in mesh.facet_sets:
                    errors.append(f"thermal load set '{s}' not found; available: {sorted(mesh.facet_sets)}")
    if opt is not None:
        for key in ("passive_solid", "passive_void"):
            for n in opt.get(key, []):
                if n not in mesh.element_sets:
                    warnings.append(f"{key} region '{n}' not found and will be ignored")
        if opt["type"] == "sizing" and mesh.etype != "bar2":
            errors.append("sizing optimization requires a truss geometry (type 'truss')")
        if opt["type"] == "shape_rbf" and opt.get("hole", "hole") not in mesh.node_sets:
            errors.append(f"shape_rbf hole set '{opt.get('hole', 'hole')}' not found")
        if opt["type"] == "shape_rbf" and opt.get("gradient", "adjoint") not in ("adjoint", "fd"):
            errors.append("shape_rbf gradient must be 'adjoint' or 'fd'")
        for pm in opt.get("point_masses", []):
            if "set" in pm and pm["set"] not in mesh.node_sets:
                errors.append(f"point mass set '{pm['set']}' not found")
            elif "set" not in pm and len(pm.get("at", [])) != mesh.dim:
                errors.append(f"point mass needs 'set' or 'at' with {mesh.dim} coordinates")
            if "mass" not in pm:
                errors.append("point mass needs 'mass'")
    out = {"valid": not errors, "errors": errors, "warnings": warnings, "mesh": mesh.summary()}
    if not errors and mesh.etype != "bar2":
        try:
            out["load_resultants"] = load_resultants(project, mesh)
        except Exception as exc:  # noqa: BLE001 - informative only
            warnings.append(f"load resultants not computed: {exc}")
    if opt is not None and opt.get("type") == "topology":
        ad = adaptive_setting(project)
        out["adaptive_mesh"] = {k: ad[k] for k in ("used", "reason")}
    return out


HOT_SPOTS = 5            # stress hot spots reported per design
HOT_SPOT_RATIO = 2.0     # ... with a von Mises stress at least this many times the median of the solid


def _hot_spots(mesh: Mesh, vm, solid, anchor_sets) -> list:
    """Stress concentrations of the solid material: the highest von Mises stresses, at least
    HOT_SPOT_RATIO x the median of the solid elements, one per region of radius 3 h. Each is
    marked with the support or load next to it (where the linear-elastic stress of an ideal
    support or load is singular), or as a free corner (a real concentration)."""
    c = mesh.centroids()
    h = float(np.median(mesh.element_size()))
    med = float(np.median(vm[solid]))
    order = np.flatnonzero(solid)[np.argsort(-vm[solid])]
    spots = []
    for e in order:
        if vm[e] < HOT_SPOT_RATIO * med or len(spots) >= HOT_SPOTS:
            break
        if any(np.linalg.norm(c[e] - np.asarray(sp["at"])) < 3 * h for sp in spots):
            continue
        spots.append({"at": [float(v) for v in c[e]], "von_mises": float(vm[e]),
                      "ratio_to_median": float(vm[e] / med)})
    near = _nearest_anchor([sp["at"] for sp in spots], mesh, anchor_sets, 2.5 * h)
    for sp, w in zip(spots, near):
        sp["near"] = w or "free"
    return spots


def _design_stress(mesh: Mesh, material, xphys, u, results: dict, cell_data: dict, point_data: dict,
                   anchor_sets=None, step=None):
    """Von Mises stress of an optimized design, from the displacement of the final analysis:
    the stress of the solid material (D0 B u) in the elements with density above 0.5, zero in
    the others (where the strain of the soft material is meaningless). Adds ``von_mises_solid``
    to the cell data, its average over the solid elements to the point data, and the maximum
    and 99th percentile (and the largest displacement component) to the results."""
    vm = von_mises(element_stress(mesh, material, u))
    solid = np.asarray(xphys) > 0.5
    if not solid.any():
        return
    cell_data["von_mises_solid"] = np.where(solid, vm, 0.0)
    point_data["von_mises_solid_nodal"] = nodal_average(mesh, cell_data["von_mises_solid"],
                                                        weights=mesh.measures() * solid + 1e-300)
    results.setdefault("max_displacement", float(np.abs(u).max()))
    results["max_von_mises_solid"] = float(vm[solid].max())
    results["von_mises_solid_p99"] = float(np.percentile(vm[solid], 99))
    spots = results["stress_hot_spots"] = _hot_spots(mesh, vm, solid, anchor_sets or [])
    if step is not None and spots:
        at = [sp for sp in spots if sp["near"] != "free"]
        free = [sp for sp in spots if sp["near"] == "free"]
        txt = []
        if at:
            txt.append(f"{len(at)} next to supports / loads (" + ", ".join(sorted({sp['near'] for sp in at}))
                       + "; the stress of an ideal support or load is mesh-dependent there)")
        if free:
            txt.append(f"{len(free)} away from them, up to {max(sp['ratio_to_median'] for sp in free):.1f} x "
                       "the median stress (check these corners)")
        step("stress hot spots of the design: " + "; ".join(txt))


def _iteration_record(r, all_history=None, is_iteration=lambda h: True) -> dict:
    """``history``, ``iterations`` and ``stop_reason`` of an optimization result. For an adaptive
    run, ``history`` holds the iterations of every mesh cycle (each record with its ``cycle`` and
    ``n_elements``), ``iterations`` counts them all and ``iterations_final_cycle`` those on the
    final mesh."""
    final = sum(1 for h in r.history if is_iteration(h))
    reason = getattr(r, "stop_reason", "") or ("converged" if r.converged else "max_iter")
    if all_history is None:
        return {"iterations": final, "stop_reason": reason, "history": r.history}
    return {"iterations": sum(1 for h in all_history if is_iteration(h)), "iterations_final_cycle": final,
            "stop_reason": reason, "history": all_history}


def _run_once(project: dict, outdir: str, verbose: bool = True) -> dict:
    """One attempt. The linear solver of the optimization loops is `solver.method` (default
    'auto': a direct solver for small models, AMG-preconditioned CG for large ones)."""
    from .fem import linsolve
    sv = project.get("solver", {})
    with linsolve.configure(sv.get("method", "auto"), rtol=sv.get("rtol"), pc=sv.get("pc")):
        out = _run_once_inner(project, outdir, verbose)
        rep = linsolve.report()
    if rep["solves"] and isinstance(out, dict) and isinstance(out.get("results"), dict):
        out["results"]["linear_solver"] = rep
        res_file = os.path.join(out.get("outdir", outdir), "results.json")
        if os.path.exists(res_file):
            with open(res_file) as f:
                saved = json.load(f)
            saved.setdefault("results", {})["linear_solver"] = rep
            io.write_json(res_file, saved)
    return out


def _run_once_inner(project: dict, outdir: str, verbose: bool = True) -> dict:
    """One run of a project (see :func:`run_project`)."""
    os.makedirs(outdir, exist_ok=True)
    t0 = time.perf_counter()
    log = []
    project = with_coupled_defaults(project)

    def step(msg):
        log.append({"t": round(time.perf_counter() - t0, 3), "step": msg})
        if verbose:
            print(f"[{log[-1]['t']:8.2f}s] {msg}")

    io.write_json(os.path.join(outdir, "project.json"), project)
    if project["geometry"].get("type") == "frame":
        step("frame model")
        results = _run_frame(project, outdir, step)
        fr, *_ = build_frame(project)
        return _finish(project, outdir, {"name": project["name"], "mesh": _frame_summary(fr)}, results, log, t0, step)
    mat = build_material(project)
    lcf = build_loadcase_fn(project)
    step("geometry + mesh")
    mesh = build_mesh(project)
    summary = {"name": project["name"], "mesh": mesh.summary()}
    step(f"mesh: {mesh.n_elements} {mesh.etype} elements, {mesh.n_dofs} DOF")

    opt = project.get("optimization")
    results = {}
    all_history = None          # adaptive topology: the iteration history of every mesh cycle
    if mesh.etype != "bar2" and _all_loads(project):
        try:
            results["load_resultants"] = load_resultants(project, mesh)
            for rr in results["load_resultants"]:
                step(_resultant_text(rr))
        except Exception as exc:  # noqa: BLE001 - informative only
            step(f"load resultants not computed: {exc}")
    if opt is None and "adaptive" in project.get("mesh", {}):
        from .amr.adapt import AMROptions, adaptive_fem
        a = project["mesh"]["adaptive"]
        step(f"adaptive analysis (target relative error {a.get('target_rel_error', 0.02)})")
        hist = adaptive_fem(project["geometry"], project["mesh"].get("h", 1.0), mat, lcf,
                            AMROptions(**{"order": project["mesh"].get("order", 1), **a}))
        mesh = hist[-1]["mesh"]
        summary["final_mesh"] = mesh.summary()
        results["cycles"] = [{k: v for k, v in r.items() if k not in ("mesh", "u")} for r in hist]
        res = solve(mesh, mat, lcf(mesh))
    elif opt is None and project.get("analysis", {}).get("type", "static") not in ("static", "modal"):
        from .physics_workflow import run_physics
        results.update(run_physics(project, mesh, mat, lcf, outdir, step))
        return _finish(project, outdir, summary, results, log, t0, step)
    elif opt is None and project.get("analysis", {}).get("type") == "modal":
        from .fem.modal import modal_analysis
        n_modes = int(project["analysis"].get("n_modes", 6))
        step(f"modal analysis ({n_modes} modes)")
        mr = modal_analysis(mesh, mat, lcf(mesh), n_modes)
        results.update({"frequencies": mr.frequencies.tolist(), "eigenvalues": mr.eigenvalues.tolist()})
        io.write_vtu(os.path.join(outdir, "results.vtu"), mesh,
                     point_data={f"mode_{k + 1}": mr.modes[:, k].reshape(-1, mesh.dim) for k in range(len(mr.frequencies))})
        if mesh.dim == 2:
            phi = mr.modes[:, 0].reshape(-1, 2)
            ax = viz.plot_field(mesh, np.linalg.norm(phi, axis=1), deformed=phi,
                                scale=0.08 * np.ptp(mesh.nodes) / max(np.abs(phi).max(), 1e-30), cmap="viridis",
                                title=f"mode 1: f = {mr.frequencies[0]:.5g}")
            viz.save(ax, os.path.join(outdir, "mode_1.png"))
        return _finish(project, outdir, summary, results, log, t0, step)
    elif opt is None or mesh.etype == "bar2" and opt.get("type") != "sizing":
        method = project.get("solver", {}).get("method", "direct")
        step(f"linear static analysis (solver: {method})")
        res = solve(mesh, mat, lcf(mesh), method=method)
    if opt is None or mesh.etype == "bar2" and opt.get("type") != "sizing":
        sig = element_stress(mesh, mat, res.u)
        vm = von_mises(sig)
        # nodal stress by patch recovery (issue #22: the average of the centroid stresses loses
        # the stress gradient inside quadratic elements); max_von_mises is its largest value,
        # max_von_mises_centroid the largest element-centroid value (max_von_mises up to 0.23)
        vm_n = von_mises(nodal_stress(mesh, mat, res.u)) if mesh.etype != "bar2" else vm
        results.update({"compliance": res.compliance, "max_displacement": float(np.abs(res.u).max()),
                        "max_von_mises": float(vm_n.max()), "max_von_mises_centroid": float(vm.max()),
                        "solver": res.stats})
        if mesh.etype != "bar2":
            io.write_vtu(os.path.join(outdir, "results.vtu"), mesh,
                         point_data={"displacement": res.displacement, "von_mises_nodal": vm_n},
                         cell_data={"von_mises": vm})
        if mesh.dim == 2 and mesh.etype != "bar2":
            ax = viz.plot_field(mesh, vm_n, title="von Mises stress (deformed shape, magnified)", cmap="turbo",
                                deformed=res.displacement,
                                scale=0.05 * np.ptp(mesh.nodes) / max(np.abs(res.u).max(), 1e-30))
            viz.save(ax, os.path.join(outdir, "von_mises.png"))
            if "final_mesh" in summary:
                viz.save(viz.plot_mesh(mesh, lw=0.1), os.path.join(outdir, "final_mesh.png"))
    elif opt["type"] == "topology":
        from .amr.adapt import AdaptiveTopologyOptions, adaptive_topology
        from .opt.topology import SIMPOptions, TopologyProblem, run_simp
        ad = adaptive_setting(project)
        if ad["requested"] == "on" and not ad["used"]:
            raise ValueError(f"adaptive mesh requested but not available: {ad['reason']}")
        opt = {k: v for k, v in opt.items() if k != "adaptive"}
        if ad["used"]:
            opt["adaptive"] = ad["options"]
        results["adaptive_mesh"] = ad
        step("adaptive mesh: " + ("ON" if ad["used"] else "OFF") + f" - {ad['reason']}")
        so = SIMPOptions(**{k: opt[k] for k in SIMP_KEYS if k in opt})
        h_design = project.get("mesh", {}).get("h")      # the design resolution (adaptive: also h)
        pf = _passive_fn(opt, lcf, float(h_design) if h_design else None)
        if pf.protect is not None:
            po = _protect_options(opt)
            pe = pf.protect(mesh)
            vv = mesh.measures()
            results["protected_regions"] = {"radius": float(pf.protect.radius), "n_elements": int(len(pe)),
                                            "volume_fraction": float(vv[pe].sum() / vv.sum()),
                                            "exclude_stress": bool(po.exclude_stress)}
            if len(pe):
                step(f"protected regions at point-like loads and supports: {len(pe)} elements (radius "
                     f"{pf.protect.radius:.3g}) kept solid" + (" and left out of the stress measure"
                                                               if po.exclude_stress else ""))
            else:
                step("protected regions: no point-like load or support, nothing to protect")
        objective, method = _topology_kind(opt)
        weights = load_case_weights(project)
        if method in NLP_METHODS:
            from .opt.gradient import run_nlp_topology
            no = _nlp_options(opt, method)
            cons = ", ".join(f"{c['type']} <= {c['limit']}" if c["type"] not in ("frequency", "buckling") else
                             f"{c['type']} >= {c['limit']}" for c in no.constraints)
            from .physics_workflow import build_physics
            coupled = coupled_analysis(project)
            step(f"gradient-based topology optimisation ({method.upper()}): {no.objective} subject to {cons}"
                 + (f"; {coupled} analysis" if coupled else ""))
            if "adaptive" in opt:
                a = opt["adaptive"]
                step(f"adaptive remeshing ({a.get('cycles', 3)} cycles)")
                ao = AdaptiveTopologyOptions(method="nlp", nlp=no, **{**{"iters_per_cycle": 3}, **_adaptive_kw(a)})
                out = adaptive_topology(project["geometry"], _h0(opt), mat, lcf, pf,
                                        ao, verbose=verbose, weights=weights, log=step,
                                        point_masses_fn=lambda m: _point_masses(opt.get("point_masses"), m),
                                        physics_fn=lambda m: build_physics(project, m))
                r = out["result"]
                results["cycles"] = out["cycles"]
                all_history = out["history"]
            else:
                s, v, ex = pf(mesh)
                prob = TopologyProblem(mesh, mat, lcf(mesh), s, v, None if no.objective == "frequency" else weights,
                                       stress_exclude=ex, physics=build_physics(project, mesh))
                r = run_nlp_topology(prob, no, point_masses=_point_masses(opt.get("point_masses"), mesh))
            results.update({"objective": no.objective, "objective_value": r.objective_value,
                            "constraints": r.constraints, "feasible": r.feasible, **r.responses,
                            "volume_fraction": r.responses["volume_fraction"], "converged": r.converged,
                            "grayness": r.grayness, "solver_messages": r.messages,
                            **_iteration_record(r, all_history, lambda h: "iter" in h)})
            fm = r.mesh
            summary["final_mesh"] = fm.summary()
            title = f"{no.objective} {r.objective_value:.4g}, V = {r.responses['volume_fraction']:.3f}"
            pdata = {}
            if coupled is not None:            # temperature / displacement of the final design
                from .opt.coupled import make_model
                try:
                    lcs = lcf(fm)
                    fprob = TopologyProblem(fm, mat, lcs, physics=build_physics(project, fm),
                                            weights=weights if isinstance(lcs, list) else None)
                    ev = make_model(fprob, no).evaluate(r.xphys)
                    if "T" in ev:
                        pdata["temperature"] = ev["T"]
                        results["max_temperature"] = float(ev["T"].max())
                    if "u" in ev:
                        pdata["displacement"] = ev["u"][0].reshape(-1, fm.dim)
                        results["max_displacement"] = float(np.abs(ev["u"][0]).max())
                except Exception as exc:       # noqa: BLE001 - the design is written anyway
                    step(f"final {coupled} analysis of the design failed: {exc}")
            cdata = {"density": r.xphys, "design_variable": r.x}
            if coupled is None and no.objective != "frequency":
                try:                           # displacement of the final design (linear elasticity)
                    from .fem.solver import Assembler
                    from .opt.topology import LoadStates
                    lcs = lcf(fm)
                    fprob = TopologyProblem(fm, mat, lcs, weights=weights if isinstance(lcs, list) else None)
                    if fprob.loadcases[0].loads:
                        K = Assembler(fm, mat).K(no.Emin + (1 - no.Emin) * r.xphys ** no.penal)
                        _, us = LoadStates(fprob).solve(K)
                        pdata["displacement"] = us[0].reshape(-1, fm.dim)
                        _design_stress(fm, mat, r.xphys, us[0], results, cdata, pdata,
                                       _anchor_sets(project, fm), step)
                except Exception as exc:       # noqa: BLE001 - the design is written anyway
                    step(f"stress of the final design not computed: {exc}")
            pdata["density_nodal"] = nodal_average(fm, r.xphys, weights=fm.measures())
            io.write_vtu(os.path.join(outdir, "results.vtu"), fm, point_data=pdata, cell_data=cdata)
            if fm.dim == 2:
                viz.save(viz.plot_density(fm, r.xphys, title=title), os.path.join(outdir, "design.png"))
            sm = _smoothed_figure(opt, fm, r.xphys, outdir, results, step, project)
            if coupled is None and no.objective != "frequency":
                _smoothed_check(opt, fm, r.xphys, sm, outdir, results, step, project, no.penal, no.Emin)
            _export(opt, fm, r.xphys, outdir, mat, results, step, project, sm)
            return _finish(project, outdir, summary, results, log, t0, step)
        if objective == "stress":
            from .opt.stress import StressOptions, run_stress_beso
            step("stress-based topology optimisation (BESO, p-norm von Mises, adjoint)")
            s, v, ex = pf(mesh)
            r = run_stress_beso(TopologyProblem(mesh, mat, lcf(mesh), s, v, weights, stress_exclude=ex),
                                StressOptions(**{k: opt[k] for k in STRESS_KEYS if k in opt}))
            results.update({"max_von_mises": r.max_von_mises, "pnorm_stress": r.pnorm_stress})
            if len(ex):
                results["max_von_mises_all"] = float(np.max(r.von_mises))
        elif objective == "frequency":
            from .opt.frequency import FrequencyOptions, run_frequency
            step("frequency topology optimisation (SIMP, maximum fundamental eigenfrequency)")
            fo = FrequencyOptions(**{k: opt[k] for k in FREQUENCY_KEYS if k in opt})
            if "adaptive" in opt:
                a = opt["adaptive"]
                step(f"adaptive remeshing ({a.get('cycles', 3)} cycles)")
                ao = AdaptiveTopologyOptions(method="frequency", frequency=fo, **_adaptive_kw(a))
                out = adaptive_topology(project["geometry"], _h0(opt), mat, lcf, pf,
                                        ao, verbose=verbose, log=step,
                                        point_masses_fn=lambda m: _point_masses(opt.get("point_masses"), m))
                r = out["result"]
                results["cycles"] = out["cycles"]
                all_history = out["history"]
            else:
                s, v, _ = pf(mesh)
                r = run_frequency(TopologyProblem(mesh, mat, lcf(mesh), s, v), fo,
                                  point_masses=_point_masses(opt.get("point_masses"), mesh))
            results.update({"frequencies": r.frequencies.tolist(), "initial_frequencies": r.initial_frequencies.tolist(),
                            "frequency": r.frequency})
        elif method == "beso":
            from .opt.beso import BESOOptions, run_beso
            step("topology optimisation (BESO, soft-kill)")
            s, v, _ = pf(mesh)
            r = run_beso(TopologyProblem(mesh, mat, lcf(mesh), s, v, weights),
                         BESOOptions(**{k: opt[k] for k in BESO_KEYS if k in opt}))
        elif "adaptive" in opt:
            a = opt["adaptive"]
            step(f"adaptive topology optimisation ({a.get('cycles', 3)} remeshing cycles)")
            ao = AdaptiveTopologyOptions(simp=so, **_adaptive_kw(a))
            out = adaptive_topology(project["geometry"], _h0(opt), mat, lcf, pf, ao,
                                    verbose=verbose, weights=weights, log=step)
            r = out["result"]
            results["cycles"] = out["cycles"]
            all_history = out["history"]
        else:
            step("topology optimisation (SIMP-OC" + (", Heaviside projection)" if so.projection else ")"))
            s, v, _ = pf(mesh)
            r = run_simp(TopologyProblem(mesh, mat, lcf(mesh), s, v, weights), so)
        if objective != "frequency":
            results["compliance"] = r.compliance
        results.update({"volume_fraction": r.volume_fraction, "converged": r.converged, "grayness": r.grayness,
                        **_iteration_record(r, all_history)})
        fm = r.mesh
        summary["final_mesh"] = fm.summary()
        if objective == "frequency":
            pdata = {"mode_1": r.modes[:, 0].reshape(-1, fm.dim)}
            title = f"f1 {r.frequency:.4g} (uniform design {r.initial_frequencies[0]:.4g})"
        else:
            pdata = {"displacement": r.u.reshape(-1, fm.dim)}
            title = f"compliance {r.compliance:.4g}" if objective == "compliance" else \
                f"max von Mises {r.max_von_mises:.4g}, compliance {r.compliance:.4g}"
        cdata = {"density": r.xphys, "design_variable": r.x}
        if objective == "stress":
            cdata["von_mises"] = r.von_mises
        if objective != "frequency":
            _design_stress(fm, mat, r.xphys, r.u, results, cdata, pdata, _anchor_sets(project, fm), step)
        pdata["density_nodal"] = nodal_average(fm, r.xphys, weights=fm.measures())
        io.write_vtu(os.path.join(outdir, "results.vtu"), fm, point_data=pdata, cell_data=cdata)
        if fm.dim == 2:
            viz.save(viz.plot_density(fm, r.xphys, title=title), os.path.join(outdir, "design.png"))
            viz.save(viz.plot_mesh(fm, lw=0.1), os.path.join(outdir, "final_mesh.png"))
        sm = _smoothed_figure(opt, fm, r.xphys, outdir, results, step, project)
        if objective != "frequency":
            _smoothed_check(opt, fm, r.xphys, sm, outdir, results, step, project,
                            float(opt.get("penal", 3.0)), float(opt.get("Emin", 1e-9)))
        _export(opt, fm, r.xphys, outdir, mat, results, step, project, sm)
    elif opt["type"] == "shape_rbf":
        from .opt.shape_rbf import HoleShapeProblem, solve_hole_shape
        step("RBF shape optimisation")
        keys = ("hole", "fixed_sets", "slide_x0", "slide_y0", "center", "n_ctrl", "p_norm", "gradient")
        prob = HoleShapeProblem(mesh, mat, lcf, **{k: (tuple(opt[k]) if isinstance(opt[k], list) else opt[k])
                                                   for k in keys if k in opt})
        r = solve_hole_shape(prob, maxiter=opt.get("max_iter", 60))
        results.update({k: r[k] for k in ("objective0", "objective", "max_vm0", "max_vm", "area_change",
                                          "n_iter", "success", "design", "history", "gradient", "gradient_check")})
        fm = r["mesh"]
        res = solve(fm, mat, lcf(fm))
        vm = von_mises(element_stress(fm, mat, res.u))
        io.write_vtu(os.path.join(outdir, "results.vtu"), fm, point_data={"displacement": res.displacement},
                     cell_data={"von_mises": vm})
        viz.save(viz.plot_field(fm, nodal_average(fm, vm), title="optimised shape: von Mises", cmap="turbo"),
                 os.path.join(outdir, "shape.png"))
    elif opt["type"] == "sizing":
        from .opt.sizing import TrussSizingProblem, solve_sizing
        step("truss sizing optimisation (SLSQP, analytic sensitivities)")
        prob = TrussSizingProblem(mesh, mat, lcf(mesh), stress_limit=opt["stress_limit"],
                                  disp_limit=opt.get("disp_limit"), A_min=opt.get("A_min", 0.1),
                                  A_max=opt.get("A_max", 100.0))
        r = solve_sizing(prob)
        results.update({k: r[k] for k in ("weight", "areas", "success", "n_iter", "max_stress_ratio",
                                          "max_disp_ratio", "stress")})
    else:
        raise ValueError(f"unknown optimisation type {opt['type']}")
    return _finish(project, outdir, summary, results, log, t0, step)


def _finish(project, outdir, summary, results, log, t0, step) -> dict:
    step("write results")
    summary["results"] = results
    summary["runtime_s"] = round(time.perf_counter() - t0, 3)
    summary["log"] = log
    summary["provenance"] = provenance(project=copy.deepcopy(project))
    io.write_json(os.path.join(outdir, "results.json"), summary)
    return summary


class RunError(RuntimeError):
    """A run failed in every attempt; ``diagnosis`` and ``attempts`` explain why in words."""

    def __init__(self, diagnosis: dict, attempts: list):
        self.diagnosis, self.attempts = diagnosis, attempts
        lines = [diagnosis["message"], "What to do: " + diagnosis["advice"]]
        if len(attempts) > 1:
            lines.append("Attempts: " + "; ".join(f"{a['label']}: {a['outcome']}" for a in attempts))
        lines.append("Detail: " + diagnosis.get("detail", ""))
        super().__init__("\n".join(lines))


def run_project(project: dict, outdir: str, verbose: bool = True) -> dict:
    """Run a project end-to-end and write all outputs to `outdir`, and, unless the project sets
    ``"report_html": false``, a self-contained ``results.html`` (adaptosop.report_html)."""
    from .dist.project import is_distributed
    if is_distributed(project):                       # every MPI rank runs this (mpiexec -n N adaptosop run)
        from .dist.project import run as drun
        return drun(project, outdir, verbose)
    out = _run_project(project, outdir, verbose)
    if project.get("report_html", True) and out is not None:
        try:
            from .report_html import write_report
            if write_report(outdir) and verbose:
                print(f"interactive results: {os.path.join(outdir, 'results.html')} (open in a web browser)")
        except Exception as exc:                      # noqa: BLE001 - the run itself succeeded
            if verbose:
                print(f"results.html not written: {exc}")
    return out


def _run_project(project: dict, outdir: str, verbose: bool = True) -> dict:
    project = with_coupled_defaults(project)
    opt = project.get("optimization") or {}
    if opt.get("type") != "topology":
        return _run_once(project, outdir, verbose)
    from . import diagnose
    pre = None
    if opt.get("preflight", True):
        try:
            from .preflight import preflight
            pre = preflight(project)
            if verbose:
                for w in pre["warnings"]:
                    print(f"pre-flight warning: {w}")
                for n in pre["notes"]:
                    print(f"pre-flight: {n}")
                e = pre.get("estimate") or {}
                if e:
                    what = ("run time at most about" if e.get("upper_bound") else "estimated run time")
                    print(f"pre-flight: {what} {e['time_s']:.0f} s (range {e['time_range_s'][0]:.0f}-"
                          f"{e['time_range_s'][1]:.0f} s), {e.get('linear_solver', 'direct')} solver memory about {e['memory_mb']:.0f} MB")
        except Exception as exc:                          # the checks must never stop a run
            pre = {"warnings": [], "notes": [f"pre-flight checks skipped: {exc}"], "estimate": {}}
    if pre is not None and pre.get("singular"):           # nothing to optimise: stop with a clear message
        msg = pre["warnings"][-1]
        raise RunError({"code": "singular", "message": msg.split(". ")[0] + ".",
                        "advice": "Add supports (boundary_conditions) so that every piece of the part is held "
                                  "in all directions (in 3D: three translations and three rotations).",
                        "detail": msg}, [])
    max_retry = int(opt.get("retry", 2))
    unattainable = bool(pre is not None and (pre.get("stress") or {}).get("unattainable"))
    if unattainable:
        max_retry = 0             # the limit is exceeded even by the solid part: retries cannot help
    from . import remedy
    rmode = remedy.mode(opt)
    use_remedy = rmode != "none" and not unattainable and remedy.applicable(project)
    need, relaxed_to, orig_best = None, None, None      # orig_best: best results for the original limits
    attempts, best, used = [], None, []
    current, label = project, "as specified"

    def solve_companion():
        if verbose:
            print("infeasible: solving the minimum-volume problem with the same limits to find the material needed")
        try:
            return remedy.volume_needed(project, remedy.companion_dir(outdir), verbose=False)
        except Exception as exc:                          # noqa: BLE001 - advice is optional
            if verbose:
                print(f"minimum-volume run failed: {exc}")
            return None

    def relax(need, why):
        vs = min(1.0, round(remedy.MARGIN * need["volume"], 3))
        return f"volume limit raised to {vs:g} ({why})", remedy.relaxed_project(project, vs), vs

    if use_remedy and rmode == "relax_volume" and pre is not None:
        st = pre.get("stress") or {}
        if st.get("limit") and st.get("compliance_design_max") and st["limit"] / st["compliance_design_max"] < 0.5:
            need = solve_companion()
            if need and need["feasible"] and need["volume"] > remedy.HOPELESS * remedy._volume_limit(opt):
                label, current, relaxed_to = relax(need, "pre-flight: the stress limit needs more material")
                attempts.append({"label": "as specified", "outcome": "skipped: the pre-flight check and the "
                                 "minimum-volume run show that the limits need more material", "time_s": 0.0})
                used.append("as specified")
    k, n_runs = 0, max_retry + 1
    while k < n_runs:
        d = outdir if k == 0 else os.path.join(outdir, "attempts", str(k + 1))
        t = time.perf_counter()
        try:
            s = _run_once(current, d, verbose)
            r = s["results"]
            viol = diagnose.violation(r) if "constraints" in r else 0.0
            if viol > 0:
                diag = diagnose.explain_infeasible(r)
                outcome = f"infeasible (largest violation {100 * viol:.1f}%)"
            else:
                diag, outcome = None, "ok"
            att = {"label": label, "outcome": outcome, "time_s": round(time.perf_counter() - t, 1), "dir": d}
            if relaxed_to is None and viol > 0 and (orig_best is None or viol < diagnose.violation(orig_best)):
                orig_best = r
            if best is None or viol < best[0] or (viol == 0 and relaxed_to is not None):
                best = (viol, s, d, len(attempts), relaxed_to)
        except Exception as exc:                          # noqa: BLE001 - reported to the user
            diag = diagnose.explain_error(exc)
            att = {"label": label, "outcome": f"error: {diag['message']}", "time_s": round(time.perf_counter() - t, 1),
                   "dir": d, "detail": diag["detail"]}
        attempts.append(att)
        used.append(label)
        k += 1
        if diag is None:
            break
        if verbose:
            print(f"attempt {k} ({label}): {att['outcome']}")
        if diag.get("code") == "infeasible" and use_remedy and need is None and relaxed_to is None:
            need = solve_companion()
            hopeless = need is not None and (not need["feasible"] or
                                             need["volume"] > remedy.HOPELESS * remedy._volume_limit(opt))
            if hopeless:
                if rmode == "relax_volume" and need["feasible"]:
                    label, current, relaxed_to = relax(need, "the limits need more material")
                    n_runs = k + 1
                    if verbose:
                        print(f"retrying with {label}")
                    continue
                if verbose:
                    print("the limits need more material than allowed: other optimizers or meshes cannot help, "
                          "no further retries")
                break
        nxt = diagnose.fallbacks(current, diag, used) if k < n_runs and relaxed_to is None else []
        if not nxt:
            break
        label, current = nxt[0]
        if verbose:
            print(f"retrying with {label}: {diag['advice']}")
    if best is None:
        raise RunError(diag, attempts)
    viol, s, d, k, relaxed_used = best
    if d != outdir:                                       # the best design came from a retry: copy it
        import shutil
        for name in os.listdir(d):
            src = os.path.join(d, name)
            if os.path.isfile(src):
                shutil.copy2(src, os.path.join(outdir, name))
    r = s["results"]
    r["attempts"] = [{kk: v for kk, v in a.items() if kk != "dir"} for a in attempts]
    r["returned_attempt"] = k + 1
    if pre is not None:
        r["preflight"] = pre
    if relaxed_used is not None:
        r["relaxed_volume_limit"] = {"from": remedy._volume_limit(opt), "to": relaxed_used}
    if viol > 0:
        r["diagnosis"] = diagnose.explain_infeasible(r)
    if need is not None and (viol > 0 or relaxed_used is not None):
        r["remedy"] = remedy.remedies(project, orig_best if orig_best is not None else r, need,
                                      relaxed=relaxed_used)
        if viol > 0:
            r["diagnosis"]["advice"] = " ".join(r["remedy"]["options"]) or r["diagnosis"]["advice"]
        if verbose:
            for line in r["remedy"]["options"]:
                print(f"advice: {line}")
    io.write_json(os.path.join(outdir, "results.json"), s)
    return s
