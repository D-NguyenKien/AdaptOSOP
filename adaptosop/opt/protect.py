# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Protected regions next to loads and supports for stress-based topology optimization.

Where a force is applied or a support holds the part, the linear-elastic stress depends on
how the load is idealised and on the mesh: at a point load, at the edge of a clamped face or
at the edge of a loaded patch it is singular and keeps growing when the mesh is refined. A
stress limit that includes these elements is then unattainable (the run ends infeasible) or
mesh-dependent. The usual remedy in stress-based topology optimization is to keep a small
region around each load and support solid and to evaluate the stress constraint outside it
(Le et al. 2010; Holmberg, Torstenfelt, Klarbring 2013).

:func:`protected_elements` returns the elements whose centroid lies within ``radius`` of a
loaded or supported node, plus every element that touches such a node. The radius is a
physical length: it stays the same when an adaptive mesh is refined near the load, so the
protected region does not shrink onto the singularity.

References: C. Le, J. Norato, T. Bruns, C. Ha, D. Tortorelli, "Stress-based topology
optimization for continua", Struct. Multidisc. Optim. 41 (2010) 605-620; E. Holmberg,
B. Torstenfelt, A. Klarbring, "Stress constrained topology optimization", Struct. Multidisc.
Optim. 48 (2013) 33-47.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.spatial import cKDTree

from ..model import DirichletBC, LoadCase, NodalLoad, PressureLoad, TractionLoad


@dataclass
class ProtectOptions:
    """``radius``: protected distance from loaded / supported nodes (length units; default
    ``factor`` x the typical element size h). ``loads`` / ``supports``: which regions to protect.
    ``anchors``: 'point' protects only point-like loads and supports (a facet set smaller than
    4 h^(dim-1), or a node set that spans less than 2 h), where the stress is singular; 'all'
    also protects loads and supports on larger faces, whose stress peaks are usually only
    moved to the edge of the protected region.
    ``exclude_stress``: leave the protected elements out of the stress measure (constraint,
    objective and reported maximum); they are solid in any case. ``max_fraction``: the protected
    volume may use at most this fraction of the volume limit (the radius is reduced if needed)."""

    radius: float | None = None
    factor: float = 1.5
    anchors: str = "point"           # 'point': only point-like loads / supports; 'all': every one
    loads: bool = True
    supports: bool = True
    exclude_stress: bool = True
    max_fraction: float = 0.3

    def __post_init__(self):
        if self.radius is not None and self.radius < 0:
            raise ValueError("protect radius must be positive")
        if self.anchors not in ("point", "all"):
            raise ValueError("protect anchors must be 'point' or 'all'")
        if not 0 < self.max_fraction <= 1:
            raise ValueError("protect max_fraction must be in (0, 1]")


def protect_options(spec) -> ProtectOptions | None:
    """optimization.protect: true / false / {radius, factor, loads, supports, exclude_stress,
    max_fraction} -> ProtectOptions, or None when off."""
    if spec is None or spec is False:
        return None
    if spec is True:
        return ProtectOptions()
    if isinstance(spec, dict):
        if spec.get("enabled", True) is False:
            return None
        return ProtectOptions(**{k: v for k, v in spec.items() if k != "enabled"})
    raise ValueError("optimization.protect must be true, false or an object")


def _facet_measure(X: np.ndarray, F: np.ndarray) -> float:
    F = np.asarray(F, int)
    if F.ndim != 2 or len(F) == 0:
        return 0.0
    if F.shape[1] == 2 or X.shape[1] == 2:
        return float(np.linalg.norm(X[F[:, 1]] - X[F[:, 0]], axis=1).sum())
    a, b = X[F[:, 1]] - X[F[:, 0]], X[F[:, 2]] - X[F[:, 0]]
    return float(0.5 * np.linalg.norm(np.cross(a, b), axis=1).sum()) * (2.0 if F.shape[1] == 4 else 1.0)


def anchors(mesh, loadcases, loads: bool = True, supports: bool = True) -> list:
    """[(kind, nodes, size), ...] for every load and support of the load cases. ``size`` is the
    facet measure (length in 2D, area in 3D) of a surface load, or the bounding-box diagonal of
    the nodes (raised to dim - 1) of a nodal load or a support."""
    lcs = loadcases if isinstance(loadcases, (list, tuple)) else [loadcases]
    X, k = mesh.nodes, mesh.dim - 1
    out = []

    def extent(nodes):
        return float(np.linalg.norm(np.ptp(X[nodes], axis=0))) ** k if len(nodes) > 1 else 0.0

    for lc in lcs:
        if not isinstance(lc, LoadCase):
            continue
        if supports:
            for b in lc.bcs:
                if isinstance(b, DirichletBC):
                    n = np.unique(np.asarray(b.nodes, int).ravel())
                    out.append(("support", n, extent(n)))
        if loads:
            for ld in lc.loads:
                if isinstance(ld, NodalLoad):
                    n = np.unique(np.asarray(ld.nodes, int).ravel())
                    out.append(("load", n, extent(n)))
                elif isinstance(ld, (TractionLoad, PressureLoad)):
                    F = np.asarray(ld.facets, int)
                    out.append(("load", np.unique(F.ravel()), _facet_measure(X, F[:, :k + 1] if F.ndim == 2 else F)))
    return out


def anchor_nodes(mesh, loadcases, loads: bool = True, supports: bool = True, point_only: bool = False,
                 h: float | None = None) -> np.ndarray:
    """Nodes that carry an applied force or a prescribed displacement (all load cases); with
    ``point_only`` only those of point-like loads and supports (size below 4 h^(dim-1))."""
    h = h or typical_size(mesh)
    lim = 4.0 * h ** (mesh.dim - 1)
    sel = [n for _, n, size in anchors(mesh, loadcases, loads, supports) if not point_only or size < lim]
    return np.unique(np.concatenate(sel)) if sel else np.zeros(0, int)


def typical_size(mesh) -> float:
    """Median element size of the mesh."""
    return float(np.median(mesh.element_size()))


def protected_elements(mesh, loadcases, radius: float, loads: bool = True, supports: bool = True,
                       point_only: bool = False, h: float | None = None) -> np.ndarray:
    """Elements whose centroid is within ``radius`` of a loaded or supported node, and every
    element that has such a node (``point_only``: point-like loads and supports only, see
    :func:`anchor_nodes`)."""
    nodes = anchor_nodes(mesh, loadcases, loads, supports, point_only, h)
    if len(nodes) == 0:
        return np.zeros(0, int)
    hit = np.zeros(mesh.n_nodes, bool)
    hit[nodes] = True
    sel = hit[mesh.elements].any(axis=1)
    if radius > 0:
        d, _ = cKDTree(mesh.nodes[nodes]).query(mesh.centroids(), distance_upper_bound=radius)
        sel |= np.isfinite(d)
    return np.flatnonzero(sel)


def protect_fn(opts: ProtectOptions, loadcase_fn, h0: float | None = None, volfrac: float | None = None):
    """fn(mesh) -> protected element indices, with h and the radius fixed on the first mesh it sees
    (``opts.radius``, else ``opts.factor`` x ``h0``, else x the median element size) and reduced,
    if needed, so that the protected volume stays below ``max_fraction`` x ``volfrac``."""
    state = {"radius": opts.radius, "h": h0}
    point = opts.anchors == "point"

    def fn(mesh) -> np.ndarray:
        lcs = loadcase_fn(mesh)
        if state["h"] is None:
            state["h"] = typical_size(mesh)
        if state["radius"] is None:
            state["radius"] = opts.factor * state["h"]
        r = state["radius"]
        el = protected_elements(mesh, lcs, r, opts.loads, opts.supports, point, state["h"])
        if volfrac:
            v = mesh.measures()
            cap = opts.max_fraction * volfrac * v.sum()
            while r > 0 and v[el].sum() > cap:
                r = r * 0.7 if r > 0.1 * typical_size(mesh) else 0.0      # 0: touching elements only
                el = protected_elements(mesh, lcs, r, opts.loads, opts.supports, point, state["h"])
            state["radius"] = r
        fn.radius = state["radius"]
        return el

    fn.radius = state["radius"]
    return fn
