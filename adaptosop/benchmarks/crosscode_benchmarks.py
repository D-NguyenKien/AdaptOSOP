# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Cross-code verification: AdaptOSOP against established codes where no analytical or NAFEMS
reference exists.

* Topology optimization against the published reference codes top88.m (Andreassen et al. 2011,
  half MBB beam) and top3d.m (Liu & Tovar 2014, 3D cantilever): same mesh, filter, penalization
  and optimality-criteria update. Their iteration histories and final densities, from GNU
  Octave, are stored in ``data/topopt_reference.json`` (the codes are not part of AdaptOSOP).
* Re-analysis of exported designs (STEP and STL of a 3D cantilever, STEP of an L-bracket) and
  modal, buckling and steady heat-conduction analyses of 3D parts, solved by AdaptOSOP and by
  CalculiX (ccx) on the same mesh with the same loads. Skipped when ccx is not installed.
"""
from __future__ import annotations

import json
import os
import re
import tempfile
import time

import matplotlib.pyplot as plt
import numpy as np

from .. import mesh as M
from .. import viz
from ..export import ExportOptions, export_design
from ..fem.buckling import linear_buckling
from ..fem.elements import _B_from_grads, element_dofs, quadrature, shape_gradients
from ..fem.modal import modal_analysis
from ..fem.solver import dirichlet_dofs, solve
from ..fem.thermal import Convection, FixedTemperature, HeatFlux, ThermalCase, solve_heat
from ..io import ccx_available, ccx_mesh_lines, run_ccx_deck
from ..model import DirichletBC, LoadCase, Material, NodalLoad, TractionLoad
from ..opt.topology import SIMPOptions, TopologyProblem, run_simp
from .export_benchmarks import _n_parts, cantilever_loadcase, cantilever_problem
from .registry import benchmark

DATA = os.path.join(os.path.dirname(__file__), "data", "topopt_reference.json")
SAME = 1e-6        # relative difference below which two iterations count as identical


def _reference():
    with open(DATA) as f:
        return json.load(f)


def _out(outdir, name):
    if outdir is None:
        return None
    os.makedirs(outdir, exist_ok=True)
    return os.path.join(outdir, name)


# --------------------------------------------------------------------------- top88 / top3d
def mbb_top88(nelx: int, nely: int) -> TopologyProblem:
    """Half MBB beam of top88: unit elements, x fixed on the left edge, y fixed at the bottom
    right node, unit downward force at the top left node; E = 1, nu = 0.3."""
    m = M.structured_quad(nelx, nely, float(nelx), float(nely))
    X = m.nodes
    left = np.flatnonzero(np.isclose(X[:, 0], 0))
    corner = np.flatnonzero(np.isclose(X[:, 0], nelx) & np.isclose(X[:, 1], 0))
    tl = np.flatnonzero(np.isclose(X[:, 0], 0) & np.isclose(X[:, 1], nely))
    lc = LoadCase([DirichletBC(left, (0,)), DirichletBC(corner, (1,))], [NodalLoad(tl, np.array([0.0, -1.0]))])
    return TopologyProblem(m, Material(E=1.0, nu=0.3), lc)


def cantilever_top3d(nelx: int, nely: int, nelz: int) -> TopologyProblem:
    """Cantilever of top3d: clamped at x = 0, force -1 in y on every node of the edge x = nelx,
    y = 0 (NodalLoad takes the total force)."""
    m = M.structured_hex(nelx, nely, nelz, float(nelx), float(nely), float(nelz))
    X = m.nodes
    edge = np.flatnonzero(np.isclose(X[:, 0], nelx) & np.isclose(X[:, 1], 0))
    lc = LoadCase([DirichletBC(m.node_sets["left"], (0, 1, 2))],
                  [NodalLoad(edge, np.array([0.0, -float(len(edge)), 0.0]))])
    return TopologyProblem(m, Material(E=1.0, nu=0.3), lc)


def _ref_density(mesh, case):
    """Reference densities in AdaptOSOP element order (layout in the data file)."""
    c = mesh.centroids()
    i = np.floor(c[:, 0]).astype(int)
    j = (case["nely"] - 1 - np.floor(c[:, 1])).astype(int)
    x = np.asarray(case["xphys"])
    if mesh.dim == 2:
        return x[j, i]
    return x[np.floor(c[:, 2]).astype(int), i, j]


def _compare(prob, case, bisection):
    opts = SIMPOptions(volfrac=case["volfrac"], penal=case["penal"], rmin=case["rmin"],
                       filter="sensitivity" if case.get("ft") == 1 else "density",
                       max_iter=200 if case["code"] == "top3d" else 5000, tol=0.01, ctol=0.0,
                       oc_bisection=bisection)
    t0 = time.perf_counter()
    r = run_simp(prob, opts)
    ref = np.asarray(case["history"])
    c = np.array([h["compliance"] for h in r.history])
    n = min(len(c), len(ref))
    rel = np.abs(c[:n] / ref[:n, 0] - 1)
    bad = np.flatnonzero(rel > SAME)
    same = int(bad[0]) if len(bad) else n
    out = {"iterations": len(c), "iterations_reference": len(ref),
           "compliance": float(c[-1]), "compliance_reference": float(ref[-1, 0]),
           "compliance_rel_diff": float(c[-1] / ref[-1, 0] - 1),
           "identical_iterations": same, "max_rel_diff_identical": float(rel[:same].max()) if same else None,
           "volume_fraction": float(r.volume_fraction), "time_s": round(time.perf_counter() - t0, 2),
           "history": c.tolist()}
    if "xphys" in case:
        out["max_density_diff"] = float(np.abs(r.xphys - _ref_density(prob.mesh, case)).max())
    return out


def _plot_histories(path, rows, title):
    fig, ax = plt.subplots(figsize=(7.5, 4.2))
    for name, (ref, exact, fine) in rows.items():
        line, = ax.semilogy(np.asarray(ref)[:, 0], lw=2.0, label=f"{name}: reference code")
        ax.semilogy(exact, ls="--", color=line.get_color(), lw=1.2, label=f"{name}: AdaptOSOP, top88 bisection")
        ax.semilogy(fine, ls=":", color=line.get_color(), lw=1.2, label=f"{name}: AdaptOSOP, default bisection")
    ax.set_xlabel("iteration")
    ax.set_ylabel("compliance")
    ax.set_title(title)
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=7)
    viz.save(fig, path)


@benchmark("xcode_top88", group="Cross-code", description=(
    "Half MBB beam against the 88-line code of Andreassen et al. (2011), run in GNU Octave: 60x20 with "
    "the sensitivity and the density filter, 150x50 with the density filter (full level). With the "
    "bisection of top88 (oc_bisection='top88') AdaptOSOP must repeat every iteration; with its own finer "
    "bisection the final compliance must agree within 0.1%."))
def top88(level: str = "full", outdir=None):
    ref = _reference()["cases"]
    names = ["top88_mbb_60x20_sensitivity", "top88_mbb_60x20_density"]
    if level == "full":
        names.append("top88_mbb_150x50_density")
    out, rows = {}, {}
    for nm in names:
        case = ref[nm]
        prob = mbb_top88(case["nelx"], case["nely"])
        ex, fi = _compare(prob, case, "top88"), _compare(prob, case, "fine")
        rows[nm.replace("top88_mbb_", "")] = (case["history"], ex.pop("history"), fi.pop("history"))
        out[nm] = {"reference_call": case["call"], "top88_bisection": ex, "default_bisection": fi}
    path = _out(outdir, "xcode_top88.png")
    if path:
        _plot_histories(path, rows, "Half MBB beam: AdaptOSOP and top88")
    ok = all(o["top88_bisection"]["identical_iterations"] == o["top88_bisection"]["iterations_reference"]
             == o["top88_bisection"]["iterations"] and o["top88_bisection"].get("max_density_diff", 0) < 1e-6
             and abs(o["default_bisection"]["compliance_rel_diff"]) < 1e-3 for o in out.values())
    return {"metrics": {"reference_software": _reference()["software"], "cases": out},
            "figures": [path] if path else [], "passed": bool(ok),
            "criterion": "top88 bisection: every iteration identical (relative compliance difference < 1e-6), same "
                         "iteration count, final densities within 1e-6; default bisection: final compliance within 0.1%"}


@benchmark("xcode_top3d", group="Cross-code", description=(
    "3D cantilever against the 169-line code of Liu & Tovar (2014), run in GNU Octave: 30x10x2 (quick) "
    "and 60x20x4 (full) hexahedra, volume fraction 0.3, density filter rmin 1.5. With the bisection of "
    "top88/top3d the first 50 iterations must be identical (rounding differences grow afterwards on this "
    "problem); the final compliance must agree within 0.5% with both bisections."))
def top3d(level: str = "full", outdir=None):
    ref = _reference()["cases"]
    nm = "top3d_cantilever_60x20x4" if level == "full" else "top3d_cantilever_30x10x2"
    case = ref[nm]
    prob = cantilever_top3d(case["nelx"], case["nely"], case["nelz"])
    ex, fi = _compare(prob, case, "top88"), _compare(prob, case, "fine")
    rows = {nm.replace("top3d_cantilever_", ""): (case["history"], ex.pop("history"), fi.pop("history"))}
    path = _out(outdir, "xcode_top3d.png")
    if path:
        _plot_histories(path, rows, "3D cantilever: AdaptOSOP and top3d")
    ok = (ex["identical_iterations"] >= min(50, ex["iterations_reference"])
          and abs(ex["compliance_rel_diff"]) < 5e-3 and abs(fi["compliance_rel_diff"]) < 5e-3)
    return {"metrics": {"reference_software": _reference()["software"], "case": nm, "reference_call": case["call"],
                        "top88_bisection": ex, "default_bisection": fi},
            "figures": [path] if path else [], "passed": bool(ok),
            "criterion": "top88 bisection: first 50 iterations identical (relative compliance difference < 1e-6); "
                         "final compliance within 0.5% with both bisections"}


# --------------------------------------------------------------------------- CalculiX helpers
def _skip():
    return {"metrics": {}, "criterion": "CalculiX (ccx) not installed", "passed": None, "skipped": True}


def _ccx_version() -> str:
    import subprocess
    try:
        p = subprocess.run(["ccx", "-v"], capture_output=True, text=True, timeout=30)
        m = re.search(r"[Vv]ersion\s+([\d.]+)", p.stdout + p.stderr)
        return m.group(1) if m else "unknown"
    except Exception:  # pragma: no cover
        return "unknown"


def _table(dat: str, header: str, ncols: int):
    """Numeric rows after the first line containing ``header`` (up to the next text line)."""
    rows, on = [], False
    for line in dat.splitlines():
        if header in line:
            on, rows = True, []
            continue
        if on:
            p = line.split()
            if not p:
                if rows:
                    on = False
                continue
            try:
                vals = [float(v.replace("D", "E")) for v in p]
            except ValueError:
                if rows:
                    on = False
                continue
            if len(vals) == ncols:
                rows.append(vals)
    return np.array(rows)


def _fixed_lines(mesh, fixed, values):
    d = mesh.dim
    out = ["*BOUNDARY"]
    for dof, v in zip(fixed, values):
        n, c = divmod(int(dof), d)
        out.append(f"{n + 1}, {c + 1}, {c + 1}, {v:.15g}")
    return out


def _cload_lines(mesh, F):
    d = mesh.dim
    out = ["*CLOAD"]
    for dof in np.flatnonzero(np.abs(F) > 0):
        n, c = divmod(int(dof), d)
        out.append(f"{n + 1}, {c + 1}, {F[dof]:.15g}")
    return out


def _elastic(mat):
    out = ["*MATERIAL, NAME=MAT", "*ELASTIC", f"{mat.E:.15g}, {mat.nu:.15g}"]
    if mat.rho > 0:
        out += ["*DENSITY", f"{mat.rho:.15g}"]
    return out + ["*SOLID SECTION, ELSET=EALL, MATERIAL=MAT"]


def gauss_stress(mesh, mat, u):
    """Stresses at the integration points of the stiffness rule (ne, nq, 6): the points at which
    CalculiX prints stresses for C3D4/C3D10/C3D8/C3D20 elements."""
    dN, _ = shape_gradients(mesh, "gauss")
    eps = np.einsum("eqsi,ei->eqs", _B_from_grads(dN), u[element_dofs(mesh)])
    return eps @ mat.D(mesh.dim).T


def _vm(s):
    """von Mises of (..., 6) stresses (normal components first, shear order irrelevant)."""
    sx, sy, sz = s[..., 0], s[..., 1], s[..., 2]
    sh = s[..., 3] ** 2 + s[..., 4] ** 2 + s[..., 5] ** 2
    return np.sqrt(0.5 * ((sx - sy) ** 2 + (sy - sz) ** 2 + (sz - sx) ** 2) + 3.0 * sh)


def static_pair(mesh, mat, lc, workdir=None):
    """Static solution of AdaptOSOP and CalculiX on the same mesh: displacement, compliance and
    integration-point von Mises stress differences."""
    t0 = time.perf_counter()
    r = solve(mesh, mat, lc)
    t_a = time.perf_counter() - t0
    fx, v = dirichlet_dofs(mesh, lc.bcs)
    deck = (ccx_mesh_lines(mesh) + _elastic(mat) + _fixed_lines(mesh, fx, v) + ["*STEP", "*STATIC"]
            + _cload_lines(mesh, r.F) + ["*NODE PRINT, NSET=NALL", "U", "*EL PRINT, ELSET=EALL", "S", "*END STEP"])
    t0 = time.perf_counter()
    dat = run_ccx_deck(deck, workdir)
    t_c = time.perf_counter() - t0
    U = _table(dat, "displacements (vx,vy,vz)", 4)
    uc = np.zeros((mesh.n_nodes, 3))
    uc[U[:, 0].astype(int) - 1] = U[:, 1:]
    uc = uc[:, : mesh.dim].ravel()
    S = _table(dat, "stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz)", 8)
    nq = len(quadrature(mesh.etype)[1])
    vm_c = np.sort(_vm(S[:, 2:]).reshape(mesh.n_elements, nq), axis=1)
    vm_a = np.sort(_vm(gauss_stress(mesh, mat, r.u)), axis=1)
    cc = float(r.F @ uc)
    return {"etype": mesh.etype, "nodes": int(mesh.n_nodes), "elements": int(mesh.n_elements),
            "dofs": int(mesh.n_dofs),
            "max_displacement_adaptosop": float(np.abs(r.u).max()), "max_displacement_ccx": float(np.abs(uc).max()),
            "displacement_rel_diff": float(np.abs(uc - r.u).max() / np.abs(r.u).max()),
            "compliance_adaptosop": float(r.compliance), "compliance_ccx": cc,
            "compliance_rel_diff": cc / r.compliance - 1,
            "max_von_mises_adaptosop": float(vm_a.max()), "max_von_mises_ccx": float(vm_c.max()),
            "von_mises_rel_diff": float(np.abs(vm_c - vm_a).max() / vm_a.max()),
            "time_adaptosop_s": round(t_a, 2), "time_ccx_s": round(t_c, 2)}


# --------------------------------------------------------------------------- exported designs
def _lbracket_design(h: float, outdir: str):
    """L-bracket of the lbracket3d examples on a coarse tetrahedral mesh: SIMP with projection,
    exported to STEP."""
    spec = {"type": "l_bracket_3d", "L": 100.0, "a": 40.0, "pad": 8.0, "T": 10.0}
    m = M.generate(spec, h=h)
    mat = Material(E=70000.0, nu=0.3)
    lc = LoadCase([DirichletBC(m.node_sets["top"], (0, 1, 2))],
                  [NodalLoad(m.node_sets["load"], np.array([0.0, -100.0, 0.0]))])
    prob = TopologyProblem(m, mat, lc, passive_solid=m.element_sets["pad"])
    r = run_simp(prob, SIMPOptions(volfrac=0.4, rmin=2.5 * h, projection=True, max_iter=100))
    res = export_design(m, r.xphys, os.path.join(outdir, "lbracket3d"), ExportOptions(refine=0))
    return res, mat


def lbracket_loadcase(mesh, L=100.0, a=40.0, pad=8.0) -> LoadCase:
    """Loads of the L-bracket selected by coordinates (any mesh of the geometry): clamped on the
    top face y = L, force (0, -100, 0) on the load face x = L, a - pad <= y <= a."""
    X = mesh.nodes
    tol = 1e-6 * L
    top = np.flatnonzero(X[:, 1] > L - tol)
    load = np.flatnonzero((X[:, 0] > L - tol) & (X[:, 1] > a - pad - tol) & (X[:, 1] < a + tol))
    return LoadCase([DirichletBC(top, (0, 1, 2))], [NodalLoad(load, np.array([0.0, -100.0, 0.0]))])


@benchmark("xcode_calculix_export", group="Cross-code", description=(
    "Exported designs re-analysed by AdaptOSOP and by CalculiX on the same quadratic tetrahedral mesh: "
    "the STEP and the STL of the optimized 3D cantilever of cad_export_reanalysis and (full level) the "
    "STEP of an optimized L-bracket. Compares displacements, compliance and von Mises stresses at the "
    "integration points."))
def calculix_export(level: str = "full", outdir=None):
    if not ccx_available():
        return _skip()
    full = level == "full"
    work = outdir or tempfile.mkdtemp(prefix="adaptosop_xcode_")
    os.makedirs(work, exist_ok=True)
    # the 3D cantilever with 8 elements per unit length (one part also on the quick level)
    prob, L, h = cantilever_problem(3, 8)
    r = run_simp(prob, SIMPOptions(volfrac=0.3, rmin=3.0 * h, projection=True, max_iter=200))
    # quick level: faceted STEP (the smooth B-spline STEP takes minutes to build and check)
    res = export_design(prob.mesh, r.xphys, os.path.join(work, "cantilever_3d"),
                        ExportOptions(refine=0, step_surfaces="smooth" if full else "faceted"))
    mat = prob.material
    cases = {}
    meshes = {"cantilever_step": {"type": "cad_file", "path": res.files["step"]},
              "cantilever_stl": {"type": "stl_file", "path": res.files["stl"]}}
    for name, spec in meshes.items():
        mm = M.generate(spec, h=h, order=2)
        if _n_parts(mm) > 1:
            cases[name] = {"skipped": "design in several parts"}
            continue
        cases[name] = static_pair(mm, mat, cantilever_loadcase(mm, L), os.path.join(work, "ccx_" + name))
    if full:
        rb, matb = _lbracket_design(4.0, work)
        mb = M.generate({"type": "cad_file", "path": rb.files["step"]}, h=3.0, order=2)
        cases["lbracket_step"] = static_pair(mb, matb, lbracket_loadcase(mb), os.path.join(work, "ccx_lbracket"))
    done = [c for c in cases.values() if "skipped" not in c]
    ok = len(done) >= (3 if full else 2) and all(
        c["displacement_rel_diff"] < 1e-5 and abs(c["compliance_rel_diff"]) < 1e-5 and c["von_mises_rel_diff"] < 1e-4
        for c in done)
    return {"metrics": {"ccx_version": _ccx_version(), "cantilever_step_info": res.step_info, "cases": cases},
            "passed": bool(ok),
            "criterion": "same mesh and loads: displacements and compliance within 1e-5, integration-point von Mises "
                         "stresses within 1e-4 (relative to the largest)"}


# --------------------------------------------------------------------------- modal, buckling, heat
def column_hex20(n: int, length: float = 200.0, width: float = 10.0):
    """Square column on hex20 elements (n x n across, 10 n along z), clamped at z = 0."""
    m = M.quadratic(M.structured_hex(n, n, 10 * n, width, width, length))
    return m


def bracket_tet10(h: float):
    return M.generate({"type": "bracket3d"}, h=h, order=2)


def _bracket_clamp(m):
    return np.concatenate([m.node_sets["bolt1"], m.node_sets["bolt2"]])


def modal_pair(mesh, mat, lc, n_modes=6, workdir=None):
    t0 = time.perf_counter()
    ra = modal_analysis(mesh, mat, lc, n_modes=n_modes)
    t_a = time.perf_counter() - t0
    fx, v = dirichlet_dofs(mesh, lc.bcs)
    deck = (ccx_mesh_lines(mesh) + _elastic(mat) + _fixed_lines(mesh, fx, v)
            + ["*STEP", "*FREQUENCY", f"{n_modes}", "*END STEP"])
    t0 = time.perf_counter()
    dat = run_ccx_deck(deck, workdir)
    t_c = time.perf_counter() - t0
    E = _table(dat, "E I G E N V A L U E   O U T P U T", 5)
    fc = E[:n_modes, 3]
    fa = np.asarray(ra.frequencies[:n_modes])
    return {"etype": mesh.etype, "dofs": int(mesh.n_dofs), "frequencies_adaptosop": fa.tolist(),
            "frequencies_ccx": fc.tolist(), "max_rel_diff": float(np.max(np.abs(fc / fa - 1))),
            "time_adaptosop_s": round(t_a, 2), "time_ccx_s": round(t_c, 2)}


def buckling_pair(mesh, mat, lc, n_modes=4, workdir=None):
    t0 = time.perf_counter()
    ra = linear_buckling(mesh, mat, lc, n_modes=n_modes)
    t_a = time.perf_counter() - t0
    fx, v = dirichlet_dofs(mesh, lc.bcs)
    F = solve(mesh, mat, lc).F
    deck = (ccx_mesh_lines(mesh) + _elastic(mat) + _fixed_lines(mesh, fx, v)
            + ["*STEP", "*BUCKLE", f"{n_modes}, 1e-10, {max(4 * n_modes, 20)}, 1000"] + _cload_lines(mesh, F)
            + ["*END STEP"])
    t0 = time.perf_counter()
    dat = run_ccx_deck(deck, workdir)
    t_c = time.perf_counter() - t0
    B = _table(dat, "B U C K L I N G   F A C T O R   O U T P U T", 2)
    lc_ = B[:n_modes, 1]
    la = np.asarray(ra.load_factors[:n_modes])
    k = min(len(la), len(lc_))
    return {"etype": mesh.etype, "dofs": int(mesh.n_dofs), "load_factors_adaptosop": la.tolist(),
            "load_factors_ccx": lc_.tolist(), "max_rel_diff": float(np.max(np.abs(lc_[:k] / la[:k] - 1))),
            "time_adaptosop_s": round(t_a, 2), "time_ccx_s": round(t_c, 2)}


# CalculiX face numbering (corner nodes, 0-based) of the solid elements
_FACES = {"tet": [(0, 1, 2), (0, 3, 1), (1, 3, 2), (2, 3, 0)],
          "hex": [(0, 1, 2, 3), (4, 7, 6, 5), (0, 4, 5, 1), (1, 5, 6, 2), (2, 6, 7, 3), (3, 7, 4, 0)]}


def element_faces(mesh, facets):
    """(element, CalculiX face number) of each boundary facet (rows of node ids)."""
    kind = "tet" if mesh.etype.startswith("tet") else "hex"
    nc = 3 if kind == "tet" else 4
    look = {}
    for e, el in enumerate(mesh.elements):
        for k, f in enumerate(_FACES[kind]):
            look[frozenset(el[list(f)].tolist())] = (e, k + 1)
    return [look[frozenset(np.asarray(f)[:nc].tolist())] for f in facets]


def heat_pair(mesh, mat, case, workdir=None):
    """Steady conduction with fixed temperatures, a surface heat flux and convection."""
    t0 = time.perf_counter()
    ra = solve_heat(mesh, mat, case)
    t_a = time.perf_counter() - t0
    deck = ccx_mesh_lines(mesh) + ["*MATERIAL, NAME=MAT", "*CONDUCTIVITY", f"{mat.k:.15g}",
                                   "*SOLID SECTION, ELSET=EALL, MATERIAL=MAT", "*STEP",
                                   "*HEAT TRANSFER, STEADY STATE", "1., 1.", "*BOUNDARY"]
    for bc in case.temperatures:
        deck += [f"{n + 1}, 11, 11, {float(bc.value):.15g}" for n in np.atleast_1d(bc.nodes)]
    for ld in case.loads:
        faces = element_faces(mesh, ld.facets)
        if isinstance(ld, HeatFlux):
            deck.append("*DFLUX")
            deck += [f"{e + 1}, S{k}, {float(ld.q):.15g}" for e, k in faces]
        elif isinstance(ld, Convection):
            deck.append("*FILM")
            deck += [f"{e + 1}, F{k}, {ld.T_inf:.15g}, {ld.h:.15g}" for e, k in faces]
    deck += ["*NODE PRINT, NSET=NALL", "NT", "*END STEP"]
    t0 = time.perf_counter()
    dat = run_ccx_deck(deck, workdir)
    t_c = time.perf_counter() - t0
    T = _table(dat, "temperatures for set NALL", 2)
    Tc = np.zeros(mesh.n_nodes)
    Tc[T[:, 0].astype(int) - 1] = T[:, 1]
    span = float(ra.T.max() - ra.T.min())
    return {"etype": mesh.etype, "nodes": int(mesh.n_nodes), "T_max_adaptosop": float(ra.T.max()),
            "T_max_ccx": float(Tc.max()), "max_rel_diff": float(np.abs(Tc - ra.T).max() / span),
            "time_adaptosop_s": round(t_a, 2), "time_ccx_s": round(t_c, 2)}


def _boundary_facets(mesh, pred):
    """Boundary facets (from the mesh's facet sets) whose corner nodes all satisfy pred(x)."""
    allf = np.concatenate([np.asarray(f) for f in mesh.facet_sets.values()])
    nc = 3 if mesh.etype.startswith("tet") else 4
    keep = np.all(pred(mesh.nodes[allf[:, :nc]]), axis=1)
    f = allf[keep]
    return f[np.unique(np.sort(f[:, :nc], axis=1), axis=0, return_index=True)[1]]


@benchmark("xcode_calculix_physics", group="Cross-code", description=(
    "Natural frequencies (*FREQUENCY), linear buckling load factors (*BUCKLE) and steady heat conduction "
    "with fixed temperatures, surface flux and convection (*HEAT TRANSFER) of 3D parts, solved by "
    "AdaptOSOP and by CalculiX on the same mesh: a square column on hex20 and the 3D bracket on tet10."))
def calculix_physics(level: str = "full", outdir=None):
    if not ccx_available():
        return _skip()
    full = level == "full"
    work = outdir or tempfile.mkdtemp(prefix="adaptosop_xcode_")
    steel = Material(E=210000.0, nu=0.3, rho=7.85e-9, k=50.0)
    col = column_hex20(3 if full else 2)
    base = np.flatnonzero(np.isclose(col.nodes[:, 2], 0.0))
    top = np.flatnonzero(np.isclose(col.nodes[:, 2], col.nodes[:, 2].max()))
    lc_col = LoadCase([DirichletBC(base, (0, 1, 2))], [NodalLoad(top, np.array([0.0, 0.0, -1000.0]))])
    br = bracket_tet10(6.0 if full else 9.0)
    lc_br = LoadCase([DirichletBC(_bracket_clamp(br), (0, 1, 2))],
                     [TractionLoad(br.facet_sets["load"], np.array([0.0, -2.0, 0.5]))])
    out = {"ccx_version": _ccx_version()}
    out["modal_column_hex20"] = modal_pair(col, steel, lc_col, 6, os.path.join(work, "ccx_modal_col"))
    out["modal_bracket_tet10"] = modal_pair(br, steel, lc_br, 6, os.path.join(work, "ccx_modal_br"))
    out["buckling_column_hex20"] = buckling_pair(col, steel, lc_col, 4, os.path.join(work, "ccx_buckle_col"))
    out["buckling_bracket_tet10"] = buckling_pair(br, steel, lc_br, 4, os.path.join(work, "ccx_buckle_br"))
    zmax = col.nodes[:, 2].max()
    hc = ThermalCase([FixedTemperature(base, 20.0)],
                     [HeatFlux(_boundary_facets(col, lambda x: np.isclose(x[..., 2], zmax)), 0.5),
                      Convection(_boundary_facets(col, lambda x: np.isclose(x[..., 0], 0.0)), 1e-3, 20.0)])
    out["heat_column_hex20"] = heat_pair(col, steel, hc, os.path.join(work, "ccx_heat_col"))
    hb = ThermalCase([FixedTemperature(br.node_sets["bolt1"], 20.0), FixedTemperature(br.node_sets["bolt2"], 40.0)],
                     [HeatFlux(br.facet_sets["load"], 0.2),
                      Convection(_boundary_facets(br, lambda x: np.isclose(x[..., 2], 0.0)), 2e-3, 10.0)])
    out["heat_bracket_tet10"] = heat_pair(br, steel, hb, os.path.join(work, "ccx_heat_br"))
    lim = {"modal": 1e-4, "buckling": 1e-4, "heat": 2e-5}
    ok = all(v["max_rel_diff"] < lim[k.split("_")[0]] for k, v in out.items() if isinstance(v, dict))
    return {"metrics": out, "passed": bool(ok),
            "criterion": "same mesh: frequencies and buckling load factors within 1e-4 (relative), temperatures "
                         "within 2e-5 of the temperature range (CalculiX prints 7 significant digits)"}
