# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Engineering check of the strongly smoothed 2D design (GitHub issue #25).

The strongly smoothed design (:mod:`adaptosop.smooth_design`) is a new shape: a picture alone
does not say whether it still carries the load as the optimized design does. This module meshes
the smoothed shape itself, applies the supports and loads of the project to it and solves the
same static problem. It compares three states:

- **initial**: the full design domain, solid everywhere, before the optimization;
- **optimized**: the design after the AdaptOSOP run, element densities with the SIMP
  stiffness of the run; the stress is that of the solid material in the elements with density
  above 0.5, as in ``results.json`` (``max_von_mises_solid``);
- **smoothed**: the strongly smoothed design, re-meshed with triangles of the element size of
  the run and re-analysed as a solid part.

For each it gives the area, compliance, the displacement of the loaded nodes and the largest
and 99th-percentile von Mises stress, and it writes ``smoothed_check.png`` with the three
stress fields on one colour scale.

Supports and loads are found on the new mesh geometrically: a boundary node of the smoothed
part belongs to a set when it lies on a boundary edge of that set in the run's mesh (or, for
a set of single nodes, is the nearest boundary node). Nodal forces are totals spread over the
nodes of their set, so the load is the same on every mesh.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .model import Material, Mesh, NodalLoad, PressureLoad, TractionLoad

WORSE = 0.10          # relative increase of compliance or stress above which the run prints a note

_EDGES = {"tri3": [(0, 1), (1, 2), (2, 0)], "tri6": [(0, 1, 3), (1, 2, 4), (2, 0, 5)],
          "quad4": [(0, 1), (1, 2), (2, 3), (3, 0)],
          "quad8": [(0, 1, 4), (1, 2, 5), (2, 3, 6), (3, 0, 7)],
          "quad9": [(0, 1, 4), (1, 2, 5), (2, 3, 6), (3, 0, 7)]}


@dataclass
class StateResult:
    """One analysed state. ``von_mises``: per element (zero where not counted)."""
    mesh: Mesh
    von_mises: np.ndarray
    counted: np.ndarray               # elements whose stress counts (solid)
    compliance: float
    area: float
    load_displacement: float
    max_displacement: float
    extra: dict = field(default_factory=dict)

    def summary(self, domain_area: float) -> dict:
        vm = self.von_mises[self.counted]
        return {"area": float(self.area), "area_fraction": float(self.area / domain_area),
                "compliance": float(self.compliance), "load_displacement": float(self.load_displacement),
                "max_displacement": float(self.max_displacement),
                "max_von_mises": float(vm.max()) if len(vm) else 0.0,
                "von_mises_p99": float(np.percentile(vm, 99)) if len(vm) else 0.0,
                "n_elements": int(self.mesh.n_elements), **self.extra}


def boundary_edges(mesh: Mesh) -> np.ndarray:
    """Boundary edges of a 2D mesh, (n, 2) corner nodes or (n, 3) with the mid node last."""
    loc = _EDGES[mesh.etype]
    E = np.concatenate([mesh.elements[:, list(e)] for e in loc])
    key = np.sort(E[:, :2], axis=1)
    _, inv, cnt = np.unique(key, axis=0, return_inverse=True, return_counts=True)
    return E[cnt[inv.ravel()] == 1]


def _point_segment_distance(P, A, B):
    """Distance of every point P (n, 2) to the nearest segment A-B (m, 2)."""
    d = B - A
    L2 = np.maximum((d * d).sum(1), 1e-300)
    out = np.full(len(P), np.inf)
    for k in range(0, len(A), 2000):               # chunks: n x m can be large
        a, dd, l2 = A[k:k + 2000], d[k:k + 2000], L2[k:k + 2000]
        t = np.clip(((P[:, None, :] - a[None]) * dd[None]).sum(2) / l2[None], 0.0, 1.0)
        q = a[None] + t[..., None] * dd[None]
        out = np.minimum(out, np.linalg.norm(P[:, None, :] - q, axis=2).min(1))
    return out


def transfer_sets(old: Mesh, new: Mesh, names, tol: float) -> tuple[dict, dict]:
    """Node sets (and facet sets) of ``names`` on the new mesh: boundary nodes of ``new`` that
    lie within ``tol`` of the boundary edges of the set in ``old``. A set without edges (single
    nodes) gets the nearest boundary node of each of its nodes, if closer than 4 tol. Returns
    (node_sets, facet_sets); a set that matches nothing is left out."""
    oe, ne = boundary_edges(old), boundary_edges(new)
    bnodes = np.unique(ne[:, :2])
    node_sets, facet_sets = {}, {}
    for name in names:
        if name in old.facet_sets and len(old.facet_sets[name]):
            seg = old.facet_sets[name][:, :2]
        elif name in old.node_sets:
            s = np.zeros(old.n_nodes, bool)
            s[old.node_sets[name]] = True
            seg = oe[s[oe[:, 0]] & s[oe[:, 1]]][:, :2]
        else:
            continue
        if len(seg):
            dist = _point_segment_distance(new.nodes[bnodes], old.nodes[seg[:, 0]], old.nodes[seg[:, 1]])
            sel = bnodes[dist <= tol]
        else:
            P = old.nodes[old.node_sets[name]]
            dd = np.linalg.norm(new.nodes[bnodes][None] - P[:, None], axis=2)
            j = dd.argmin(1)
            sel = np.unique(bnodes[j[dd[np.arange(len(P)), j] <= 4 * tol]])
        if not len(sel):
            continue
        node_sets[name] = sel
        on = np.zeros(new.n_nodes, bool)
        on[sel] = True
        f = ne[on[ne[:, 0]] & on[ne[:, 1]]]
        if len(f):
            facet_sets[name] = f
            node_sets[name] = np.unique(np.concatenate([sel, f.ravel()]))
    return node_sets, facet_sets


def mesh_smoothed(sdz, h: float, order: int = 1) -> Mesh:
    """Triangle mesh (element size ``h``) of the strongly smoothed 2D design."""
    from ._gmsh import gmsh
    from .export import _quiet
    from .mesh import _extract, gmsh_session
    from .smooth_design import _occ_shape
    with gmsh_session(), _quiet():
        faces = _occ_shape(sdz.polys, sdz.domain)
        gmsh.option.setNumber("Mesh.MeshSizeMax", float(h))
        gmsh.option.setNumber("Mesh.MeshSizeMin", float(h) / 20)
        gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 12)
        gmsh.model.mesh.generate(2)
        if order == 2:
            gmsh.model.mesh.setOrder(2)
        return _extract({"boundaries": {}, "regions": {"domain": [t for _, t in faces]}}, 2)


def _loadcases(project: dict, mesh: Mesh) -> tuple[list, list]:
    """Load cases of the project on ``mesh`` (whose node and facet sets are already mapped) and
    their weights; a set that is missing on the mesh raises a KeyError naming it."""
    from .workflow import build_loadcase_fn, load_case_weights
    lcs = build_loadcase_fn(project)(mesh)
    lcs = lcs if isinstance(lcs, list) else [lcs]
    w = load_case_weights(project) or [1.0] * len(lcs)
    return lcs, w


def _sets_used(project: dict) -> list:
    from .workflow import _all_bcs, _all_loads
    names = []
    for b in _all_bcs(project):
        names += b["set"] if isinstance(b["set"], list) else [b["set"]]
    names += [ld["set"] for ld in _all_loads(project) if "set" in ld]
    return list(dict.fromkeys(names))


def _loaded_nodes(lcs) -> np.ndarray:
    lc = lcs[0]
    out = []
    for ld in lc.loads:
        if isinstance(ld, NodalLoad):
            out.append(np.atleast_1d(ld.nodes))
        elif isinstance(ld, (TractionLoad, PressureLoad)):
            out.append(np.unique(np.asarray(ld.facets)))
    return np.unique(np.concatenate(out)) if out else np.zeros(0, int)


def analyse(mesh: Mesh, material: Material, lcs, weights, scale=None, counted=None, method="auto") -> StateResult:
    """Static analysis of every load case; von Mises per element (largest over the cases,
    from the stress of the solid material), weighted compliance, mean displacement of the
    nodes loaded in the first case and largest displacement."""
    from .fem.post import element_stress, von_mises
    from .fem.solver import Assembler, assemble_loads, dirichlet_dofs, solve_system
    K = Assembler(mesh, material).K(scale)
    c, vm, us = 0.0, np.zeros(mesh.n_elements), []
    for w, lc in zip(weights, lcs):
        F = assemble_loads(mesh, lc, material.thickness)
        fixed, vals = dirichlet_dofs(mesh, lc.bcs)
        u = solve_system(K, F, fixed, vals, method, nodes=mesh.nodes)
        c += w * float(F @ u)
        vm = np.maximum(vm, von_mises(element_stress(mesh, material, u)))
        us.append(u)
    U = us[0].reshape(-1, mesh.dim)
    ln = _loaded_nodes(lcs)
    counted = np.ones(mesh.n_elements, bool) if counted is None else counted
    area = float(mesh.measures()[counted].sum())
    return StateResult(mesh, np.where(counted, vm, 0.0), counted, c, area,
                       float(np.linalg.norm(U[ln], axis=1).mean()) if len(ln) else 0.0,
                       float(np.linalg.norm(U, axis=1).max()))


def check_smoothed_2d(project: dict, mesh: Mesh, xphys, sdz, penal: float = 3.0, Emin: float = 1e-9) -> dict:
    """Analyse the initial domain, the optimized design and the strongly smoothed design
    ``sdz`` of a 2D topology run. Returns {"initial", "optimized", "smoothed": StateResult,
    "table": {...}} (the table is what ``results.json`` gets)."""
    from .workflow import build_material
    x = np.asarray(xphys, float)
    mat = build_material(project)
    lcs, w = _loadcases(project, mesh)
    initial = analyse(mesh, mat, lcs, w)
    solid = x > 0.5
    optimized = analyse(mesh, mat, lcs, w, scale=Emin + (1 - Emin) * x ** penal, counted=solid)
    optimized.area = float((mesh.measures() * x).sum())     # the volume of the design (densities)

    corner = mesh.linear() if mesh.order == 2 else mesh
    h = float(np.median(corner.element_size()))
    new = mesh_smoothed(sdz, h, mesh.order)
    names = _sets_used(project)
    new.node_sets, new.facet_sets = transfer_sets(mesh, new, names, 0.1 * h)
    missing = [n for n in names if n not in new.node_sets]
    if missing:
        raise ValueError("the strongly smoothed design does not reach the support or load set(s) "
                         + ", ".join(repr(n) for n in missing))
    lcs_new, _ = _loadcases(project, new)
    smoothed = analyse(new, mat, lcs_new, w)
    dom = float(mesh.measures().sum())
    table = {k: s.summary(dom) for k, s in (("initial", initial), ("optimized", optimized), ("smoothed", smoothed))}
    o, s = table["optimized"], table["smoothed"]
    change = {k: (s[k] - o[k]) / o[k] if o[k] else None
              for k in ("area", "compliance", "load_displacement", "max_von_mises", "von_mises_p99")}
    table["change_smoothed_vs_optimized"] = change
    worse = [k for k in ("compliance", "von_mises_p99") if change[k] is not None and change[k] > WORSE]
    table["worse"] = worse
    return {"initial": initial, "optimized": optimized, "smoothed": smoothed, "table": table,
            "domain": sdz.domain}


def figure(check: dict, path: str, anchors_old=None, anchors_new=None, dpi: int = 150):
    """``smoothed_check.png``: von Mises stress of the three states on one colour scale, with
    the numbers of the table under each picture."""
    import matplotlib
    matplotlib.use("Agg", force=False)
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection

    from .smooth_design import _draw_anchors
    from .viz import _polys
    st = [check["initial"], check["optimized"], check["smoothed"]]
    tab = check["table"]
    names = [("initial", "Initial design domain"), ("optimized", "After AdaptOSOP run"),
             ("smoothed", "Strongly smoothed (re-meshed)")]
    m0 = st[0].mesh
    lo, hi = m0.nodes.min(0), m0.nodes.max(0)
    w, hgt = hi - lo
    pad = 0.04 * max(w, hgt)
    row = w <= 1.6 * hgt
    nrow, ncol = (1, 3) if row else (3, 1)
    pw = 4.6 if row else 8.5
    ph = pw * (hgt + 2 * pad) / (w + 2 * pad)
    fig, axs = plt.subplots(nrow, ncol, figsize=(pw * ncol + 1.0, (ph + 1.05) * nrow + 0.4))
    vmax = max(tab["optimized"]["von_mises_p99"], tab["smoothed"]["von_mises_p99"], 1e-30)
    cmap = plt.get_cmap("viridis").copy()
    pc = None
    for ax, s, (key, title), anch in zip(axs, st, names, (anchors_old, anchors_old, anchors_new)):
        for L in check["domain"]:
            ax.plot(np.r_[L[:, 0], L[0, 0]], np.r_[L[:, 1], L[0, 1]], color="#b9bec8", lw=0.6, zorder=1)
        idx = np.flatnonzero(s.counted)
        pc = PolyCollection(_polys(s.mesh)[idx], array=s.von_mises[idx], cmap=cmap, edgecolors="face",
                            linewidths=0.0, antialiased=False, zorder=2)
        pc.set_clim(0, vmax)
        ax.add_collection(pc)
        _draw_anchors(ax, s.mesh, anch)
        ax.set_xlim(lo[0] - pad, hi[0] + pad)
        ax.set_ylim(lo[1] - pad, hi[1] + pad)
        ax.set_aspect("equal")
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(False)
        ax.set_title(title, fontsize=11, fontweight="bold")
        t = tab[key]
        txt = (f"area {100 * t['area_fraction']:.1f}% of the domain   compliance {t['compliance']:.4g}\n"
               f"max von Mises {t['max_von_mises']:.4g}   99th percentile {t['von_mises_p99']:.4g}")
        if key == "smoothed":
            ch = tab["change_smoothed_vs_optimized"]
            txt += (f"\nvs. after run: compliance {100 * ch['compliance']:+.1f}%, "
                    f"99th percentile {100 * ch['von_mises_p99']:+.1f}%")
        ax.text(0.5, -0.03, txt, transform=ax.transAxes, ha="center", va="top", fontsize=8, color="#3d4452")
    cb = fig.colorbar(pc, ax=list(axs), orientation="horizontal" if row else "vertical", extend="max",
                      fraction=0.04 if row else 0.03, pad=0.16 if row else 0.03, shrink=0.6)
    cb.set_label("von Mises stress (scale capped at the 99th percentile; peaks at supports and point "
                 "loads are singular)", fontsize=8)
    fig.savefig(path, dpi=dpi, bbox_inches="tight", pad_inches=0.15)
    plt.close(fig)
