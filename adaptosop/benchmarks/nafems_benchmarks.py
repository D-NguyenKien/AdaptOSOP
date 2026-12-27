# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""NAFEMS standard benchmarks (NAFEMS publication TNSB, Rev. 3, "The Standard NAFEMS
Benchmarks", 1990): LE1 elliptic membrane, LE10 thick plate under pressure, LE11 solid
cylinder/taper/sphere under a temperature field, FV32 cantilevered tapered membrane.

Each case is solved with several element types and mesh refinements, as in the benchmark guides
of commercial codes, and the result at the target point is compared with the NAFEMS target
value. The geometries are meshed directly with Gmsh: mapped (transfinite) meshes of
quadrilaterals or triangles in 2D, swept hexahedra and unstructured tetrahedra in 3D. Stresses
at the target points are nodal values from superconvergent patch recovery
(:func:`adaptosop.fem.nodal_stress`), the stress AdaptOSOP reports as ``von_mises_nodal``;
the direct nodal average of the element stresses is given for comparison.

Target values: LE1 sigma_yy(D) = 92.7 MPa; LE10 sigma_yy(D) = -5.38 MPa; LE11 sigma_zz(A) =
-105 MPa; FV32 44.623, 130.03, 162.70, 246.05, 379.90, 391.44 Hz.
"""
from __future__ import annotations

import math
import os
import time

import matplotlib.pyplot as plt
import numpy as np

from .._gmsh import gmsh
from ..amr.estimator import spr_recovery
from ..fem.elements import _B_from_grads, element_dofs, reference_nodes, reference_shape
from ..fem.modal import modal_analysis
from ..fem.solver import solve
from ..fem.thermal import solve_thermal_stress
from ..mesh import _extract, gmsh_session
from ..model import DirichletBC, LoadCase, Material, PressureLoad
from .registry import benchmark

LE1_TARGET = 92.7
LE10_TARGET = -5.38
LE11_TARGET = -105.0
FV32_TARGET = np.array([44.623, 130.03, 162.70, 246.05, 379.90, 391.44])

# element types: (mesh kind, order, serendipity)
_KIND = {"tri3": ("tri", 1, True), "tri6": ("tri", 2, True), "quad4": ("quad", 1, True),
         "quad8": ("quad", 2, True), "quad9": ("quad", 2, False),
         "tet4": ("tet", 1, True), "tet10": ("tet", 2, True), "hex8": ("hex", 1, True),
         "hex20": ("hex", 2, True)}


def _out(outdir, name):
    if outdir is None:
        return None
    os.makedirs(outdir, exist_ok=True)
    return os.path.join(outdir, name)


def _finish(etype: str, groups: dict, dim: int):
    """Set the element order of the Gmsh mesh and return it as an AdaptOSOP mesh."""
    _, order, serendipity = _KIND[etype]
    if order == 2:
        gmsh.option.setNumber("Mesh.SecondOrderIncomplete", 1 if serendipity and etype != "tri6" else 0)
        gmsh.option.setNumber("Mesh.SecondOrderLinear", 0)       # mid-nodes on the curved boundary
        gmsh.model.mesh.setOrder(2)
    m = _extract(groups, dim)
    if m.etype != etype:
        raise RuntimeError(f"Gmsh produced {m.etype} instead of {etype}")
    return m


def _node(mesh, p, tol=1e-6):
    d = np.linalg.norm(mesh.nodes - np.asarray(p, float), axis=1)
    i = int(np.argmin(d))
    if d[i] > tol * max(1.0, float(np.abs(mesh.nodes).max())):
        raise RuntimeError(f"no node at the target point {p}")
    return i


def _near(x, v, scale):
    return np.abs(x - v) < 1e-7 * scale


def direct_nodal_strain(mesh, u):
    """Strain at every node evaluated at the node in each element that contains it and averaged
    over these elements (the nodal averaging of most commercial codes), for comparison with the
    patch recovery that AdaptOSOP reports."""
    R = reference_nodes(mesh.etype)
    _, dNr = reference_shape(mesh.etype, R)                       # (nen, nen, dim)
    J = np.einsum("kna,end->ekad", dNr, mesh.nodes[mesh.elements])
    dN = np.einsum("kna,ekda->eknd", dNr, np.linalg.inv(J))
    eps = np.einsum("eksi,ei->eks", _B_from_grads(dN), u[element_dofs(mesh)])
    ns = eps.shape[-1]
    acc, cnt = np.zeros((mesh.n_nodes, ns)), np.zeros(mesh.n_nodes)
    np.add.at(acc, mesh.elements.ravel(), eps.reshape(-1, ns))
    np.add.at(cnt, mesh.elements.ravel(), 1.0)
    return acc / cnt[:, None]


def _stresses(mesh, mat, u, i, comp, eps_th=None):
    """Stress component ``comp`` at node i: patch recovery (reported by AdaptOSOP) and direct
    nodal averaging."""
    th = 0.0 if eps_th is None else eps_th
    D = mat.D(mesh.dim)
    return (float((D @ (spr_recovery(mesh, u)[i] - th))[comp]),
            float((D @ (direct_nodal_strain(mesh, u)[i] - th))[comp]))


def _row(etype, n, m, s, target, t0):
    spr, direct = s
    return {"etype": etype, "n": n, "elements": int(m.n_elements), "dofs": int(m.n_dofs),
            "value": spr, "error": spr / target - 1, "value_direct": direct, "error_direct": direct / target - 1,
            "time_s": round(time.perf_counter() - t0, 3)}


# --------------------------------------------------------------------------- LE1
def le1_mesh(etype: str, n: int):
    """Quarter elliptic membrane (mm): inner ellipse x^2/2000^2 + y^2/1000^2 = 1, outer
    x^2/3250^2 + y^2/2750^2 = 1; mapped mesh with n elements across the width and 2n along
    the ellipses."""
    kind = _KIND[etype][0]
    with gmsh_session():
        occ = gmsh.model.occ
        pA, pB = occ.addPoint(0, 1000, 0), occ.addPoint(0, 2750, 0)
        pC, pD = occ.addPoint(3250, 0, 0), occ.addPoint(2000, 0, 0)
        ab = occ.addLine(pA, pB)
        bc = occ.addEllipseArc(pC, occ.addPoint(0, 0, 0), pC, pB)
        cd = occ.addLine(pC, pD)
        da = occ.addEllipseArc(pD, occ.addPoint(0, 0, 0), pD, pA)
        s = occ.addPlaneSurface([occ.addCurveLoop([ab, -bc, cd, da])])
        occ.synchronize()
        for c in (ab, cd):
            gmsh.model.mesh.setTransfiniteCurve(c, n + 1)
        for c in (bc, da):
            gmsh.model.mesh.setTransfiniteCurve(c, 2 * n + 1)
        gmsh.model.mesh.setTransfiniteSurface(s, cornerTags=[pA, pB, pC, pD])
        if kind == "quad":
            gmsh.model.mesh.setRecombine(2, s)
        gmsh.model.mesh.generate(2)
        return _finish(etype, {"boundaries": {"AB": [ab], "BC": [bc], "CD": [cd]}, "regions": {"bulk": [s]}}, 2)


def le1_solve(etype: str, n: int) -> dict:
    m = le1_mesh(etype, n)
    mat = Material(E=210e3, nu=0.3, thickness=100.0)
    X = m.nodes
    lc = LoadCase([DirichletBC(np.flatnonzero(_near(X[:, 0], 0.0, 3250)), (0,)),
                   DirichletBC(np.flatnonzero(_near(X[:, 1], 0.0, 3250)), (1,))],
                  [PressureLoad(m.facet_sets["BC"], -10.0)])      # 10 MPa outward normal tension
    t = time.perf_counter()
    r = solve(m, mat, lc)
    return _row(etype, n, m, _stresses(m, mat, r.u, _node(m, (2000.0, 0.0)), 1), LE1_TARGET, t)


# --------------------------------------------------------------------------- LE10
def le10_mesh(etype: str, n: int):
    """Thick elliptic plate (mm), the LE1 annulus 600 mm thick (z from -300 to 300), made of two
    halves joined at z = 0. Hexahedra: the mapped LE1 mesh (n across, 2n around) swept through
    each half with max(1, n/2) layers; tetrahedra: unstructured with the same element size."""
    kind = _KIND[etype][0]
    with gmsh_session():
        occ = gmsh.model.occ
        z0 = -300.0
        pA, pB = occ.addPoint(0, 1000, z0), occ.addPoint(0, 2750, z0)
        pC, pD = occ.addPoint(3250, 0, z0), occ.addPoint(2000, 0, z0)
        o = occ.addPoint(0, 0, z0)
        ab = occ.addLine(pA, pB)
        bc = occ.addEllipseArc(pC, o, pC, pB)
        cd = occ.addLine(pC, pD)
        da = occ.addEllipseArc(pD, o, pD, pA)
        s = occ.addPlaneSurface([occ.addCurveLoop([ab, -bc, cd, da])])
        # two halves, so that the mid-plane line of the outer face (uz = 0) is a mesh line
        layers = max(1, n // 2)
        vol = []
        base = [(2, s)]
        for _ in range(2):
            if kind == "hex":
                ext = occ.extrude(base, 0, 0, 300.0, numElements=[layers], recombine=True)
            else:
                ext = occ.extrude(base, 0, 0, 300.0)
            vol += [t for d, t in ext if d == 3]
            base = [ext[0]]                      # the top face of the half
        occ.synchronize()
        if kind == "hex":
            for c in (ab, cd):
                gmsh.model.mesh.setTransfiniteCurve(c, n + 1)
            for c in (bc, da):
                gmsh.model.mesh.setTransfiniteCurve(c, 2 * n + 1)
            gmsh.model.mesh.setTransfiniteSurface(s, cornerTags=[pA, pB, pC, pD])
            gmsh.model.mesh.setRecombine(2, s)
        else:
            h = 1250.0 / n          # the hexahedral edge across the width
            gmsh.option.setNumber("Mesh.MeshSizeMax", h)
            gmsh.option.setNumber("Mesh.MeshSizeMin", h / 4)
        faces = {"upper": [], "ABA'B'": [], "DCD'C'": [], "BCB'C'": []}
        for _, f in gmsh.model.getBoundary([(3, v) for v in vol], combined=True, oriented=False):
            cx, cy, cz = occ.getCenterOfMass(2, f)
            if abs(cz - 300.0) < 1e-6:
                faces["upper"].append(f)
            elif abs(cx) < 1e-6:
                faces["ABA'B'"].append(f)
            elif abs(cy) < 1e-6:
                faces["DCD'C'"].append(f)
            elif abs(abs(cz) - 300.0) > 1e-6 and math.hypot(cx, cy) > 2000.0:
                faces["BCB'C'"].append(f)
        gmsh.model.mesh.generate(3)
        return _finish(etype, {"boundaries": faces, "regions": {"bulk": vol}}, 3)


def le10_solve(etype: str, n: int) -> dict:
    m = le10_mesh(etype, n)
    mat = Material(E=210e3, nu=0.3)
    X = m.nodes
    outer = m.node_sets["BCB'C'"]
    mid = outer[_near(X[outer, 2], 0.0, 3250)]                     # mid-plane line of the outer face
    if len(mid) < 2:
        raise RuntimeError("no nodes on the mid-plane line of the outer face")
    lc = LoadCase([DirichletBC(m.node_sets["DCD'C'"], (1,)), DirichletBC(m.node_sets["ABA'B'"], (0,)),
                   DirichletBC(outer, (0, 1)), DirichletBC(mid, (2,))],
                  [PressureLoad(m.facet_sets["upper"], 1.0)])
    t = time.perf_counter()
    r = solve(m, mat, lc, method="auto")
    return _row(etype, n, m, _stresses(m, mat, r.u, _node(m, (2000.0, 0.0, 300.0)), 1), LE10_TARGET, t)


# --------------------------------------------------------------------------- LE11
def le11_mesh(etype: str, n: int):
    """Solid of revolution (m): spherical shell r 1.0-1.4 up to 45 degrees, a taper and a
    cylinder, a quarter (0-90 degrees). Hexahedra: the mapped profile mesh of the NAFEMS
    drawing (4n, 6n, 8n, 4n divisions) revolved with 12n layers; tetrahedra: unstructured."""
    kind = _KIND[etype][0]
    s45 = math.sin(math.pi / 4)
    z1, z2 = s45 + 0.69, s45 + 1.09
    with gmsh_session():
        occ = gmsh.model.occ
        o = occ.addPoint(0, 0, 0)
        p = [occ.addPoint(*q) for q in ((1.0, 0, 0), (1.4, 0, 0), (s45, 0, s45),
                                         (math.sqrt(1.4 ** 2 - s45 ** 2), 0, s45),
                                         (s45, 0, z1), (1.0, 0, z1), (s45, 0, z2), (1.0, 0, z2))]
        A, B, P4, P5, P6, P7, P8, P9 = p
        c1, c2 = occ.addCircleArc(A, o, P4), occ.addCircleArc(B, o, P5)
        l3, l4, l5 = occ.addLine(P4, P6), occ.addLine(P6, P8), occ.addLine(P8, P9)
        l6, l7, l8 = occ.addLine(P9, P7), occ.addLine(P7, P5), occ.addLine(B, A)
        l9, l10 = occ.addLine(P4, P5), occ.addLine(P6, P7)
        s1 = occ.addPlaneSurface([occ.addCurveLoop([l8, c1, l9, -c2])])
        s2 = occ.addPlaneSurface([occ.addCurveLoop([l7, -l9, l3, l10])])
        s3 = occ.addPlaneSurface([occ.addCurveLoop([l6, -l10, l4, l5])])
        surf = [(2, s1), (2, s2), (2, s3)]
        if kind == "hex":
            ext = occ.revolve(surf, 0, 0, 0, 0, 0, 1, math.pi / 2, numElements=[12 * n], recombine=True)
        else:
            ext = occ.revolve(surf, 0, 0, 0, 0, 0, 1, math.pi / 2)
        occ.synchronize()
        vol = [t for d, t in ext if d == 3]
        if kind == "hex":
            for c, k in ((l8, 4), (l9, 4), (l10, 4), (l5, 4), (c1, 6), (c2, 6), (l3, 8), (l7, 8), (l4, 4), (l6, 4)):
                gmsh.model.mesh.setTransfiniteCurve(c, k * n + 1)
            for sf in (s1, s2, s3):
                gmsh.model.mesh.setTransfiniteSurface(sf)
                gmsh.model.mesh.setRecombine(2, sf)
        else:
            gmsh.option.setNumber("Mesh.MeshSizeMax", 0.1 / n)
            gmsh.option.setNumber("Mesh.MeshSizeMin", 0.025 / n)
        gmsh.model.mesh.generate(3)
        return _finish(etype, {"boundaries": {}, "regions": {"bulk": vol}}, 3)


def le11_solve(etype: str, n: int) -> dict:
    m = le11_mesh(etype, n)
    mat = Material(E=210e3, nu=0.3, alpha=2.3e-4)          # MPa, lengths in m: stresses in MPa
    X = m.nodes
    zmax = X[:, 2].max()
    lc = LoadCase([DirichletBC(np.flatnonzero(_near(X[:, 1], 0.0, 2)), (1,)),
                   DirichletBC(np.flatnonzero(_near(X[:, 0], 0.0, 2)), (0,)),
                   DirichletBC(np.flatnonzero(_near(X[:, 2], 0.0, 2) | _near(X[:, 2], zmax, 2)), (2,))])
    T = np.hypot(X[:, 0], X[:, 1]) + X[:, 2]                # T = r + z (degrees Celsius)
    t = time.perf_counter()
    r = solve_thermal_stress(m, mat, lc, T, method="auto")
    i = _node(m, (1.0, 0.0, 0.0))
    # sigma = D (eps - alpha T I) with the recovered strain at the node
    return _row(etype, n, m, _stresses(m, mat, r.u, i, 2, T[i] * mat.thermal_strain(3)), LE11_TARGET, t)


# --------------------------------------------------------------------------- FV32
def fv32_mesh(etype: str, n: int):
    """Tapered membrane (m): length 10, width 5 at the clamped end and 1 at the free end;
    mapped mesh with 2n elements along and n across."""
    kind = _KIND[etype][0]
    with gmsh_session():
        occ = gmsh.model.occ
        p = [occ.addPoint(*q) for q in ((0, -2.5, 0), (10, -0.5, 0), (10, 0.5, 0), (0, 2.5, 0))]
        lines = [occ.addLine(p[i], p[(i + 1) % 4]) for i in range(4)]
        s = occ.addPlaneSurface([occ.addCurveLoop(lines)])
        occ.synchronize()
        for k, c in enumerate(lines):
            gmsh.model.mesh.setTransfiniteCurve(c, (2 * n if k % 2 == 0 else n) + 1)
        gmsh.model.mesh.setTransfiniteSurface(s, cornerTags=p)
        if kind == "quad":
            gmsh.model.mesh.setRecombine(2, s)
        gmsh.model.mesh.generate(2)
        return _finish(etype, {"boundaries": {}, "regions": {"bulk": [s]}}, 2)


def fv32_solve(etype: str, n: int) -> dict:
    m = fv32_mesh(etype, n)
    mat = Material(E=200e9, nu=0.3, rho=8000.0, thickness=0.05)
    t = time.perf_counter()
    r = modal_analysis(m, mat, LoadCase([DirichletBC(np.flatnonzero(_near(m.nodes[:, 0], 0.0, 10)), (0, 1))]),
                       n_modes=6)
    f = np.asarray(r.frequencies[:6], float)
    err = f / FV32_TARGET - 1
    return {"etype": etype, "n": n, "elements": int(m.n_elements), "dofs": int(m.n_dofs),
            "value": f.round(4).tolist(), "errors": err.tolist(), "error": float(np.abs(err).max()),
            "time_s": round(time.perf_counter() - t, 3)}


# --------------------------------------------------------------------------- runs, plots
def _study(fn, etypes, levels):
    return {e: [fn(e, n) for n in levels] for e in etypes}


def _plot(path, title, rows, target_label):
    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    for e, rs in rows.items():
        ax.loglog([r["dofs"] for r in rs], [max(abs(r["error"]), 1e-6) * 100 for r in rs], "o-", label=e)
    ax.axhline(1.0, color="0.6", lw=0.8, ls="--")
    ax.set_xlabel("degrees of freedom")
    ax.set_ylabel(f"|error| of {target_label} [%]")
    ax.set_title(title)
    ax.grid(True, which="both", lw=0.3)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


def _finest(rows, etypes):
    return {e: rows[e][-1]["error"] for e in etypes}


@benchmark("nafems_le1", group="NAFEMS", description=(
    "NAFEMS LE1 elliptic membrane (plane stress, 10 MPa normal tension on the outer ellipse): "
    "sigma_yy at D against the target 92.7 MPa, for tri3, tri6, quad4, quad8 and quad9 on mapped "
    "meshes refined three times."))
def nafems_le1(level: str = "full", outdir=None):
    levels = (4, 8, 16, 32) if level == "full" else (4, 8)
    et = ["tri3", "tri6", "quad4", "quad8", "quad9"]
    rows = _study(le1_solve, et, levels)
    fin = _finest(rows, et)
    path = _out(outdir, "nafems_le1.png")
    if path:
        _plot(path, "NAFEMS LE1: sigma_yy at D (target 92.7 MPa)", rows, "sigma_yy(D)")
    full = level == "full"
    ok = all(abs(fin[e]) < (0.005 if full else 0.05) for e in ("tri6", "quad8", "quad9")) and \
        all(abs(fin[e]) < (0.02 if full else 0.20) for e in ("tri3", "quad4"))
    return {"metrics": {"target": LE1_TARGET, "results": rows, "finest_error": fin},
            "figures": [path] if path else [], "passed": bool(ok),
            "criterion": "finest mesh (32 x 64 elements) within 0.5% of 92.7 MPa for the quadratic elements "
                         "(tri6, quad8, quad9) and within 2% for the linear elements (tri3, quad4); quick (8 x 16): "
                         "5% and 20%"}


@benchmark("nafems_le10", group="NAFEMS", description=(
    "NAFEMS LE10 thick plate under 1 MPa pressure: sigma_yy at D on the upper surface against the target "
    "-5.38 MPa, for hex8 and hex20 (swept mapped meshes) and tet4 and tet10 (unstructured)."))
def nafems_le10(level: str = "full", outdir=None):
    full = level == "full"
    rows = {"hex20": [le10_solve("hex20", n) for n in ((2, 4, 8, 16) if full else (2, 4))],
            "tet10": [le10_solve("tet10", n) for n in ((2, 4, 8, 16) if full else (2, 4))],
            "hex8": [le10_solve("hex8", n) for n in ((4, 8, 16, 32) if full else (4, 8))],
            "tet4": [le10_solve("tet4", n) for n in ((4, 8, 16, 32) if full else (4, 8))]}
    fin = _finest(rows, rows)
    path = _out(outdir, "nafems_le10.png")
    if path:
        _plot(path, "NAFEMS LE10: sigma_yy at D (target -5.38 MPa)", rows, "sigma_yy(D)")
    if full:
        ok = abs(fin["hex20"]) < 0.03 and abs(fin["tet10"]) < 0.03 and abs(fin["hex8"]) < 0.05 and abs(fin["tet4"]) < 0.10
    else:
        ok = abs(fin["hex20"]) < 0.10 and abs(fin["tet10"]) < 0.10
    return {"metrics": {"target": LE10_TARGET, "results": rows, "finest_error": fin},
            "figures": [path] if path else [], "passed": bool(ok),
            "criterion": "finest mesh within 3% of -5.38 MPa for hex20 and tet10, 5% for hex8 and 10% for tet4 "
                         "(quick, two coarse meshes: hex20 and tet10 within 10%)"}


@benchmark("nafems_le11", group="NAFEMS", description=(
    "NAFEMS LE11 solid cylinder/taper/sphere under the temperature field T = r + z (thermal stress): "
    "sigma_zz at A against the target -105 MPa, for hex20 (revolved mapped mesh, as in the NAFEMS "
    "drawing) and tet10 (unstructured)."))
def nafems_le11(level: str = "full", outdir=None):
    full = level == "full"
    rows = {"hex20": [le11_solve("hex20", n) for n in ((1, 2) if full else (1,))],
            "hex8": [le11_solve("hex8", n) for n in ((1, 2, 4) if full else (1,))],
            "tet10": [le11_solve("tet10", n) for n in ((1, 2) if full else (1,))]}
    fin = _finest(rows, rows)
    path = _out(outdir, "nafems_le11.png")
    if path:
        _plot(path, "NAFEMS LE11: sigma_zz at A (target -105 MPa)", rows, "sigma_zz(A)")
    ok = abs(fin["hex20"]) < 0.02 and abs(fin["tet10"]) < 0.03
    return {"metrics": {"target": LE11_TARGET, "results": rows, "finest_error": fin},
            "figures": [path] if path else [], "passed": bool(ok),
            "criterion": "finest mesh within 2% of -105 MPa for hex20 and within 3% for tet10; hex8 reported"}


@benchmark("nafems_fv32", group="NAFEMS", description=(
    "NAFEMS FV32 cantilevered tapered membrane (plane stress): the first six natural frequencies "
    "against the targets 44.623, 130.03, 162.70, 246.05, 379.90 and 391.44 Hz, for tri3, tri6, quad4, "
    "quad8 and quad9 on mapped meshes."))
def nafems_fv32(level: str = "full", outdir=None):
    levels = (2, 4, 8, 16) if level == "full" else (2, 4)
    et = ["tri3", "tri6", "quad4", "quad8", "quad9"]
    rows = _study(fv32_solve, et, levels)
    fin = _finest(rows, et)
    path = _out(outdir, "nafems_fv32.png")
    if path:
        _plot(path, "NAFEMS FV32: first six frequencies", rows, "largest frequency")
    full = level == "full"
    ok = all(fin[e] < (0.005 if full else 0.02) for e in ("tri6", "quad8", "quad9")) and \
        all(fin[e] < (0.03 if full else 0.25) for e in ("tri3", "quad4"))
    return {"metrics": {"target": FV32_TARGET.tolist(), "results": rows, "finest_error": fin},
            "figures": [path] if path else [], "passed": bool(ok),
            "criterion": "largest error of the six frequencies on the finest mesh (16 x 32 elements) below 0.5% for "
                         "the quadratic elements and below 3% for the linear elements; quick (4 x 8): 2% and 25%"}
