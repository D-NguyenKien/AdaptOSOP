# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Export of density designs as CAD (STEP) and printable (STL) geometry.

The element densities are averaged to the mesh vertices and the solid region rho >= iso
(default 0.5) is extracted with a piecewise-linear interpolation:

* 2D: marching triangles (quadrilaterals are split into four triangles about their centre).
  The region boundary is chained into closed rings. Parts on the density iso-line are
  smoothed (Taubin) and become splines; parts on the design-domain boundary stay straight
  lines. OpenCASCADE (through Gmsh) builds planar faces with holes, written as a 2D STEP
  file (``*_2d.step``, re-usable as ``cad_file`` geometry), and extruded to the thickness
  as a solid (``.step``, ``.stl``).
* 3D: marching tetrahedra (hexahedra are split into 24 tetrahedra about their face and body
  centres, so that neighbouring elements cut shared faces identically). The iso-surface is
  closed by the clipped boundary faces of the design domain, which gives a watertight,
  consistently oriented triangle surface. It is smoothed (Taubin; vertices on the domain
  boundary slide in it, moves that would fold a facet are undone) and written as binary STL. The STEP file is a solid with smooth B-spline faces
  (:mod:`adaptosop.export_smooth`: the surface is cut into patches, each fitted by a filling
  surface, and the faces are sewn); if that fails a check, or with
  ``step_surfaces="faceted"``, it is a faceted solid (one planar face per triangle).

Disconnected pieces smaller than ``min_part`` of the total area / volume are removed.
"""
from __future__ import annotations

import os
from dataclasses import dataclass, field

import numpy as np

from .model import Mesh

# hexahedron faces (VTK / Gmsh corner ordering)
HEX_FACES = ((0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7))
TET_FACES = ((1, 2, 3, 0), (0, 3, 2, 1), (0, 1, 3, 2), (0, 2, 1, 3))   # face + opposite vertex
T_CLAMP = 0.02          # crossing points are kept this far from the vertices (no degenerate facets)


@dataclass
class ExportOptions:
    iso: float | str = "volume"  # density threshold, or "volume": threshold that keeps the design volume
    smooth: int = 10            # Taubin smoothing passes of the iso-line / iso-surface
    min_part: float = 0.01      # remove pieces smaller than this fraction of the total area/volume
    thickness: float | None = None   # 2D: extrusion thickness of the solid (default: material thickness)
    formats: tuple = ("step", "stl")
    mesh_size: float | None = None   # 2D: element size of the STL triangulation (default: from the mesh)
    splines: bool = True        # 2D: iso-line parts as B-splines (else polylines)
    step_surfaces: str = "smooth"   # 3D STEP: "smooth" (B-spline faces, faceted if that fails) or "faceted"
    smooth_timeout: float = 300.0   # 3D: time limit (s) of the smooth STEP construction
    fillet: float | str | None = None   # 2D: radius of fillets at sharp corners where the iso-line
                                        # meets the domain boundary ("auto": 2 element sizes)
    step_mesh_check: float = 300.0  # 3D smooth STEP: mesh it again with Gmsh within this time (s);
                                    # if that fails, the faceted STEP is written (0: no check)
    refine: int = 1             # 3D: Loop subdivision levels of the design surface (crease-aware,
                                # each level halves the facet size; 0: the iso-surface as it is)
    smooth_radius: float = 0.0  # very smooth export (for 3D printing, assembly CAD): blend the element
                                # densities over this radius, in element sizes (about 2-3), and
                                # export the level set of the blended field; 0: off
                                # (see VERY_SMOOTH_RADIUS and export_very_smooth)

    def __post_init__(self):
        self.formats = tuple(self.formats)
        bad = set(self.formats) - {"step", "stl"}
        if bad:
            raise ValueError(f"unknown export formats {sorted(bad)}; use 'step' and/or 'stl'")
        if self.step_surfaces not in ("smooth", "faceted"):
            raise ValueError("step_surfaces must be 'smooth' or 'faceted'")
        if self.fillet is not None and self.fillet != "auto" and not (
                isinstance(self.fillet, (int, float)) and self.fillet >= 0):
            raise ValueError("fillet must be a radius >= 0 or 'auto'")
        if self.iso != "volume" and not (isinstance(self.iso, (int, float)) and 0 < self.iso < 1):
            raise ValueError("iso must be between 0 and 1, or 'volume'")
        if not isinstance(self.refine, int) or isinstance(self.refine, bool) or not 0 <= self.refine <= 3:
            raise ValueError("refine must be an integer from 0 to 3")
        if isinstance(self.smooth_radius, bool) or not isinstance(self.smooth_radius, (int, float)) \
                or not 0 <= self.smooth_radius <= 10:
            raise ValueError("smooth_radius must be a number from 0 (off) to 10 element sizes")


VERY_SMOOTH_RADIUS = 2.5   # default blending radius (element sizes) of the very smooth export


@dataclass
class ExportResult:
    files: dict = field(default_factory=dict)
    dim: int = 2
    area: float = 0.0            # 2D: area of the exported region
    volume: float = 0.0          # 3D: enclosed volume; 2D: area x thickness
    volume_fraction: float = 0.0  # exported area / volume over the design domain
    design_volume_fraction: float = 0.0   # sum(x_e v_e) / sum(v_e) of the density design
    n_parts: int = 0
    n_removed: int = 0
    n_holes: int = 0
    n_triangles: int = 0
    watertight: bool = True
    curves: str = ""             # 2D: "splines" / "polylines"; 3D STEP faces: "smooth" / "faceted"
    iso: float = 0.5             # threshold used
    step_info: dict = field(default_factory=dict)   # 3D smooth STEP: patches, checks, or why it fell back
    smoothing: dict = field(default_factory=dict)   # smooth_radius > 0: radius, and the number of parts
                                                    # and holes before / after the blending
    corners: list = field(default_factory=list)      # 2D: corners where the iso-line meets the domain
                                                     # boundary {x, y, angle (void side), fillet, anchored}

    def summary(self) -> dict:
        return {k: v for k, v in self.__dict__.items()}


# ----------------------------------------------------------------------------- densities and simplices
def nodal_density(mesh: Mesh, x: np.ndarray) -> np.ndarray:
    """Volume-weighted average of the element densities at the corner nodes (other nodes: 0)."""
    el = mesh.corner_elements
    v = mesh.measures()
    num = np.zeros(mesh.n_nodes)
    den = np.zeros(mesh.n_nodes)
    np.add.at(num, el, (np.asarray(x, float) * v)[:, None])
    np.add.at(den, el, v[:, None])
    out = np.zeros(mesh.n_nodes)
    used = den > 0
    out[used] = num[used] / den[used]
    return out


def _simplices(mesh: Mesh, rho: np.ndarray):
    """Linear simplices (triangles in 2D, tetrahedra in 3D) carrying the vertex densities.
    Returns (points, values, simplices); extra centre points are appended after the nodes."""
    el = mesh.corner_elements
    pts, vals = [mesh.nodes], [rho]
    n = mesh.n_nodes
    kind = {"tri3": "tri", "tri6": "tri", "quad4": "quad", "quad8": "quad", "quad9": "quad",
            "tet4": "tet", "tet10": "tet", "hex8": "hex", "hex20": "hex"}.get(mesh.etype)
    if kind is None:
        raise ValueError(f"design export needs continuum elements, not {mesh.etype}")
    if kind in ("tri", "tet"):
        return mesh.nodes, rho, el
    if kind == "quad":
        c = n + np.arange(len(el))
        pts.append(mesh.nodes[el].mean(1))
        vals.append(rho[el].mean(1))
        tris = np.concatenate([np.column_stack([el[:, i], el[:, (i + 1) % 4], c]) for i in range(4)])
        return np.vstack(pts), np.concatenate(vals), tris
    # hexahedra: face centres shared between neighbours, plus one body centre per element
    faces = np.concatenate([el[:, f] for f in HEX_FACES])                      # (6 ne, 4)
    key = np.sort(faces, axis=1)
    uniq, finv = np.unique(key, axis=0, return_inverse=True)
    finv = finv.ravel()
    fc = n + finv
    pts.append(mesh.nodes[uniq].mean(1))
    vals.append(rho[uniq].mean(1))
    ne = len(el)
    bc = n + len(uniq) + np.arange(ne)
    pts.append(mesh.nodes[el].mean(1))
    vals.append(rho[el].mean(1))
    tets = []
    for k, f in enumerate(HEX_FACES):
        fk = fc[k * ne:(k + 1) * ne]
        for i in range(4):
            a, b = el[:, f[i]], el[:, f[(i + 1) % 4]]
            tets.append(np.column_stack([a, b, fk, bc]))
    tets = np.concatenate(tets)
    P = np.vstack(pts)
    # positive orientation
    d = np.einsum("ij,ij->i", np.cross(P[tets[:, 1]] - P[tets[:, 0]], P[tets[:, 2]] - P[tets[:, 0]]),
                  P[tets[:, 3]] - P[tets[:, 0]])
    tets[d < 0] = tets[d < 0][:, [1, 0, 2, 3]]
    return P, np.concatenate(vals), tets


class _Verts:
    """Vertex store: mesh points ('node' ids) and crossing points on edges (keyed by the edge)."""

    def __init__(self, P, vals, iso):
        self.P, self.vals, self.iso = P, vals, iso
        self.ids: dict = {}
        self.coords: list = []
        self.edge_pt: list = []        # True for crossing points
        self.ends: list = []           # (i, j) mesh points of the edge of a crossing point

    def node(self, i):
        k = ("n", int(i))
        if k not in self.ids:
            self.ids[k] = len(self.coords)
            self.coords.append(self.P[i])
            self.edge_pt.append(False)
            self.ends.append((i, i))
        return self.ids[k]

    def cross(self, i, j):
        i, j = int(i), int(j)
        k = ("e", min(i, j), max(i, j))
        if k not in self.ids:
            vi, vj = self.vals[i], self.vals[j]
            t = np.clip((self.iso - vi) / (vj - vi), T_CLAMP, 1 - T_CLAMP)
            self.ids[k] = len(self.coords)
            self.coords.append(self.P[i] + t * (self.P[j] - self.P[i]))
            self.edge_pt.append(True)
            self.ends.append((i, j))
        return self.ids[k]

    def array(self):
        return np.array(self.coords, float), np.array(self.edge_pt, bool)


def _clip_polygon(vs: _Verts, cyc, inside):
    """Vertices (store ids) of the part of the polygon ``cyc`` (point ids, in order) where
    the density is >= iso."""
    out = []
    m = len(cyc)
    for a in range(m):
        i, j = cyc[a], cyc[(a + 1) % m]
        if inside[i]:
            out.append(vs.node(i))
        if inside[i] != inside[j]:
            out.append(vs.cross(i, j))
    return out


def _taubin(V, nbrs, movable, passes, ends=None, P=None, lam=0.5, mu=-0.53):
    """Taubin smoothing (shrinkage-free) of the movable vertices over the neighbour lists.
    With ``ends``/``P`` every vertex is kept on its mesh edge (P[i] -> P[j], parameter clamped
    to [T_CLAMP, 1 - T_CLAMP]): each facet stays inside its simplex, so the smoothed curve or
    surface cannot intersect itself."""
    if passes <= 0 or not movable.any():
        return V
    V = V.copy()
    idx = np.flatnonzero(movable)
    rows = np.concatenate([np.full(len(nbrs[i]), k) for k, i in enumerate(idx)])
    cols = np.concatenate([nbrs[i] for i in idx])
    cnt = np.array([len(nbrs[i]) for i in idx], float)
    if ends is not None:
        A, B = P[ends[idx, 0]], P[ends[idx, 1]]
        D = B - A
        DD = np.maximum(np.einsum("ij,ij->i", D, D), 1e-300)
    for _ in range(passes):
        for f in (lam, mu):
            avg = np.zeros((len(idx), V.shape[1]))
            np.add.at(avg, rows, V[cols])
            avg /= np.maximum(cnt, 1)[:, None]
            Vn = V[idx] + f * (avg - V[idx])
            if ends is not None:
                t = np.clip(np.einsum("ij,ij->i", Vn - A, D) / DD, T_CLAMP, 1 - T_CLAMP)
                Vn = A + t[:, None] * D
            V[idx] = Vn
    return V


def _offset(V, movable, ends, P, vals, iso, delta):
    """Move the movable crossing points by the length ``delta`` along their mesh edges, towards
    the void end (delta > 0: the region grows). Used to restore the volume after smoothing: the
    region measure is continuous and monotone in delta, unlike in the threshold."""
    if delta == 0 or not movable.any():
        return V
    V = V.copy()
    idx = np.flatnonzero(movable)
    a, b = ends[idx, 0], ends[idx, 1]
    A, D = P[a], P[b] - P[a]
    L = np.maximum(np.linalg.norm(D, axis=1), 1e-300)
    sgn = np.where(vals[a] >= iso, 1.0, -1.0)            # +1: b is the void end
    t = np.einsum("ij,ij->i", V[idx] - A, D) / L ** 2
    t = np.clip(t + sgn * delta / L, T_CLAMP, 1 - T_CLAMP)
    V[idx] = A + t[:, None] * D
    return V


MAX_MOVE = 0.5          # 3D smoothing: a vertex moves at most this fraction of its mesh edge


def _face_normals(V, F):
    return np.cross(V[F[:, 1]] - V[F[:, 0]], V[F[:, 2]] - V[F[:, 0]])


def _smooth_surface(V, F, nbrs, movable, onb, ends, P, passes, lam=0.5, mu=-0.53):
    """Taubin smoothing of a 3D iso-surface. Vertices inside the design domain move freely
    (a true low-pass filter), each at most MAX_MOVE x the length of its mesh edge from where
    it started; vertices on the domain boundary slide along their mesh edge, so they stay on
    the boundary. Moves that flip a facet are undone (no folds)."""
    if passes <= 0 or not movable.any():
        return V
    V0 = V
    free = movable & ~onb
    idx = np.flatnonzero(movable)
    pos = np.full(len(V), -1)
    pos[idx] = np.arange(len(idx))
    rows = np.concatenate([np.full(len(nbrs[i]), k) for k, i in enumerate(idx)])
    cols = np.concatenate([nbrs[i] for i in idx])
    cnt = np.maximum([len(nbrs[i]) for i in idx], 1).astype(float)
    A, B = P[ends[idx, 0]], P[ends[idx, 1]]
    D = B - A
    DD = np.maximum(np.einsum("ij,ij->i", D, D), 1e-300)
    cap = MAX_MOVE * np.sqrt(DD)
    fr = free[idx]
    V = V.copy()
    for _ in range(passes):
        for f in (lam, mu):
            avg = np.zeros((len(idx), V.shape[1]))
            np.add.at(avg, rows, V[cols])
            Vn = V[idx] + f * (avg / cnt[:, None] - V[idx])
            t = np.clip(np.einsum("ij,ij->i", Vn - A, D) / DD, T_CLAMP, 1 - T_CLAMP)
            on_edge = A + t[:, None] * D
            d = Vn - V0[idx]
            n = np.linalg.norm(d, axis=1)
            sc = np.minimum(1.0, cap / np.maximum(n, 1e-300))
            Vn = np.where(fr[:, None], V0[idx] + d * sc[:, None], on_edge)
            V[idx] = Vn
    # undo the moves around facets that flipped (or became degenerate)
    n0 = _face_normals(V0, F)
    for _ in range(10):
        n1 = _face_normals(V, F)
        bad = np.einsum("ij,ij->i", n0, n1) <= 0.05 * np.einsum("ij,ij->i", n0, n0)
        if not bad.any():
            break
        reset = np.unique(F[bad])
        V[reset] = V0[reset]
    return V


def _offset_surface(V, F, movable, onb, ends, P, vals, iso, delta):
    """Grow (delta > 0) or shrink the 3D region by the length ``delta``: vertices inside the
    domain move along the outward vertex normal, those on the domain boundary along their
    mesh edge (:func:`_offset`). Used to restore the volume after smoothing."""
    if delta == 0 or not movable.any():
        return V
    V = _offset(V, movable & onb, ends, P, vals, iso, delta)
    free = np.flatnonzero(movable & ~onb)
    if len(free):
        fn = _face_normals(V, F)
        vn = np.zeros_like(V)
        for k in range(3):
            np.add.at(vn, F[:, k], fn)
        vn /= np.maximum(np.linalg.norm(vn, axis=1), 1e-300)[:, None]
        V[free] = V[free] + delta * vn[free]
    return V


def _region_measure(P, vals, simp, iso) -> float:
    """Exact measure of {f >= iso} for the piecewise-linear f on the simplices: for a linear
    function on a simplex with distinct vertex values f_i, the fraction of the simplex where
    f >= s is  sum_i (f_i - s)_+^d / prod_{j != i} (f_i - f_j)  (d = dimension)."""
    d = simp.shape[1] - 1
    X = P[simp]
    if d == 2:
        meas = 0.5 * np.abs((X[:, 1, 0] - X[:, 0, 0]) * (X[:, 2, 1] - X[:, 0, 1])
                            - (X[:, 1, 1] - X[:, 0, 1]) * (X[:, 2, 0] - X[:, 0, 0]))
    else:
        meas = np.abs(np.einsum("ij,ij->i", np.cross(X[:, 1] - X[:, 0], X[:, 2] - X[:, 0]), X[:, 3] - X[:, 0])) / 6
    f = vals[simp]
    frac = (f >= iso).all(1).astype(float)          # fully solid simplices; void ones stay 0
    cut = (f >= iso).any(1) & (f < iso).any(1)
    # sorted values, made distinct; one side of the cut is not cancelled by equal values
    fc = np.sort(f[cut], axis=1) + 1e-7 * np.arange(d + 1)[None, :]
    fr = np.zeros(len(fc))
    for i in range(d + 1):
        den = np.ones(len(fc))
        for j in range(d + 1):
            if j != i:
                den *= fc[:, i] - fc[:, j]
        fr += np.maximum(fc[:, i] - iso, 0.0) ** d / den
    frac[cut] = np.clip(fr, 0.0, 1.0)
    return float(np.dot(frac, meas))


def _iso_level(mesh: Mesh, x, opts, field=None) -> tuple[float, np.ndarray, np.ndarray, np.ndarray]:
    """Threshold and simplices: opts.iso, or the level whose region has the design volume.
    ``field`` (a :class:`~adaptosop.smooth_field.SmoothDensity`): its values at the points
    instead of the nodal densities."""
    rho = nodal_density(mesh, x)
    P, vals, simp = _simplices(mesh, rho)
    if field is not None:
        vals = field(P)
    if opts.iso != "volume":
        return float(opts.iso), P, vals, simp
    v = mesh.measures()
    target = float(np.dot(x, v))
    lo, hi = 0.02, 0.98
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if _region_measure(P, vals, simp, mid) > target:
            lo = mid
        else:
            hi = mid
        if hi - lo < 1e-4:
            break
    return 0.5 * (lo + hi), P, vals, simp


# ----------------------------------------------------------------------------- 2D
def _shoelace(Q):
    x, y = Q[:, 0], Q[:, 1]
    return 0.5 * float(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))


def design_contours(mesh: Mesh, x: np.ndarray, opts: ExportOptions | None = None, offset: float = 0.0,
                    anchors: np.ndarray | None = None, field=None):
    """2D: rings of the region rho >= iso. Returns (V, rings, iso_segment flags, info);
    rings are lists of vertex ids, counter-clockwise for outer boundaries and clockwise for
    holes; ``flags[r][k]`` is True when the segment from vertex k to k+1 lies on the iso-line.
    ``anchors``: coordinates of supported and loaded nodes; fillets (``opts.fillet``) are made
    only where the domain-boundary run at a corner touches one of them (all corners if None)."""
    opts = opts or ExportOptions()
    if mesh.dim != 2:
        raise ValueError("design_contours is for 2D meshes")
    iso, P, vals, tris = _iso_level(mesh, x, opts, field)
    vals = np.where(np.abs(vals - iso) < 1e-12, iso + 1e-12, vals)
    inside = vals >= iso
    vs = _Verts(P, vals, iso)
    tri_out = []
    for t in tris[inside[tris].any(1)]:
        poly = _clip_polygon(vs, t, inside)
        for k in range(1, len(poly) - 1):
            tri_out.append((poly[0], poly[k], poly[k + 1]))
    V, is_edge = vs.array()
    T = np.array(tri_out, int).reshape(-1, 3)
    if len(T) == 0:
        raise ValueError("no material above the iso level")
    d1, d2 = V[T[:, 1]] - V[T[:, 0]], V[T[:, 2]] - V[T[:, 0]]
    a = d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0]
    T[a < 0] = T[a < 0][:, [0, 2, 1]]
    # region boundary: directed edges without their reverse
    E = np.concatenate([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]])
    present = set(map(tuple, E))
    bnd = [e for e in map(tuple, E) if (e[1], e[0]) not in present]
    nxt: dict = {}
    for s, e in bnd:
        nxt.setdefault(s, []).append(e)
    rings = []
    while nxt:
        s0 = next(iter(nxt))
        ring, cur = [s0], s0
        while True:
            nl = nxt[cur]
            n_ = nl.pop()
            if not nl:
                del nxt[cur]
            if n_ == s0:
                break
            ring.append(n_)
            cur = n_
            if cur not in nxt:          # open chain (should not happen): stop
                break
        if len(ring) >= 3:
            rings.append(ring)
    # smoothing of the iso-line vertices (both neighbours on the iso-line)
    nbrs = [np.zeros(0, int)] * len(V)
    movable = np.zeros(len(V), bool)
    for r in rings:
        m = len(r)
        for k in range(m):
            p, c, q = r[k - 1], r[k], r[(k + 1) % m]
            if is_edge[p] and is_edge[c] and is_edge[q]:
                movable[c] = True
                nbrs[c] = np.array([p, q])
    ends = np.array(vs.ends)
    V = _offset(_taubin(V, nbrs, movable, opts.smooth, ends, P), movable, ends, P, vals, iso, offset)
    flags = [[bool(is_edge[r[k]] and is_edge[r[(k + 1) % len(r)]]) for k in range(len(r))] for r in rings]
    radius = opts.fillet
    if radius == "auto":
        radius = FILLET_AUTO * float(np.median(mesh.element_size()))
    V, rings, flags, corners = _fillet_corners(V, rings, flags, _domain_segments(P, tris), radius or 0.0,
                                               anchors=anchors)
    areas = np.array([_shoelace(V[r]) for r in rings])
    # nesting: each hole belongs to the smallest outer ring containing it; drop small pieces
    from matplotlib.path import Path
    outer = [i for i in range(len(rings)) if areas[i] > 0]
    holes = [i for i in range(len(rings)) if areas[i] <= 0]
    paths = {i: Path(V[rings[i]]) for i in outer}
    owner = {}
    for h in holes:
        p = V[rings[h][0]]
        cand = [i for i in outer if paths[i].contains_point(p, radius=0)]
        if not cand:   # fall back to the centroid of the hole ring
            cand = [i for i in outer if paths[i].contains_point(V[rings[h]].mean(0))]
        owner[h] = min(cand, key=lambda i: areas[i]) if cand else None
    net = {i: areas[i] + sum(areas[h] for h in holes if owner.get(h) == i) for i in outer}
    total = sum(net.values())
    keep_outer = [i for i in outer if net[i] >= opts.min_part * total]
    keep = []
    for i in keep_outer:
        keep.append((i, [h for h in holes if owner.get(h) == i and -areas[h] >= 1e-3 * opts.min_part * total]))
    info = {"area": float(sum(net[i] for i, _ in keep)), "n_parts": len(keep), "iso": iso,
            "n_removed": len(outer) - len(keep), "n_holes": sum(len(h) for _, h in keep)}
    kept = {i for o, hs in keep for i in [o] + hs}
    info["corners"] = [c for c in corners if c["ring"] in kept]
    for c in info["corners"]:
        del c["ring"]
    return V, rings, flags, keep, info


SHARP_CORNER = 120.0    # degrees: a void-side angle below this at an iso-line / boundary corner is sharp
FILLET_AUTO = 2.0       # fillet "auto": this many element sizes


def _domain_segments(P, tris):
    """Boundary segments (n, 2, 2) of the design domain (triangle edges used once)."""
    E = np.sort(np.concatenate([tris[:, [0, 1]], tris[:, [1, 2]], tris[:, [2, 0]]]), axis=1)
    u, c = np.unique(E, axis=0, return_counts=True)
    b = u[c == 1]
    return np.stack([P[b[:, 0]], P[b[:, 1]]], axis=1)


def _seg_dist(q, S):
    """Distance from point q to the nearest segment of S (n, 2, 2)."""
    a, d = S[:, 0], S[:, 1] - S[:, 0]
    t = np.clip(np.einsum("ij,ij->i", q - a, d) / np.maximum(np.einsum("ij,ij->i", d, d), 1e-300), 0, 1)
    return float(np.min(np.linalg.norm(a + t[:, None] * d - q, axis=1)))


def _point_along(V, ids, dist):
    """Point at arc length ``dist`` along the polyline V[ids], and the index of the first vertex
    beyond it (None if the polyline is shorter)."""
    acc = 0.0
    for k in range(1, len(ids)):
        a, b = V[ids[k - 1]], V[ids[k]]
        L = float(np.linalg.norm(b - a))
        if acc + L >= dist:
            return a + (dist - acc) / max(L, 1e-300) * (b - a), k
        acc += L
    return None, None


def _fillet_corners(V, rings, flags, segs, radius, n_arc=8, anchors=None):
    """Find the corners where an iso-line run meets a domain-boundary run and measure the
    void-side angle between the iso-line and the continuation of the boundary. With
    ``radius`` > 0, sharp corners (< SHARP_CORNER) get a circular fillet on the void side:
    the boundary run is extended along the domain boundary and joined to the iso-line by an
    arc tangent to both, which removes the notch (material is added). Returns the new
    (V, rings, flags) and the corner list [{x, y, angle, fillet, anchored, ring}]. With
    ``anchors`` (points), only corners whose boundary run starts at an anchor are filleted:
    at a free edge the void beyond the corner is not part of the part, and a fillet there
    only adds a flange."""
    h = float(np.median(np.linalg.norm(segs[:, 1] - segs[:, 0], axis=1))) if len(segs) else 1.0
    tree = None
    if anchors is not None and len(anchors):
        from scipy.spatial import cKDTree
        tree = cKDTree(np.asarray(anchors, float)[:, :2])
    V = [tuple(v) for v in V]
    corners = []
    new_rings, new_flags = [], []
    for ri, (r, fl) in enumerate(zip(rings, flags)):
        r, fl = list(r), list(fl)
        m = len(r)
        Va = np.array(V)
        trans = [k for k in range(m) if fl[k] != fl[k - 1]]
        edits = []
        for k in trans:
            c = Va[r[k]]
            to_iso = fl[k]                         # boundary run -> iso run at vertex k
            if to_iso:
                prev = Va[r[k - 1]]
                eb = c - prev
                nb_pt = prev
                n_iso = next((j for j in range(1, m) if not fl[(k + j) % m]), m)
                iso_ids = [r[(k + j) % m] for j in range(n_iso + 1)]
            else:
                nxt = Va[r[(k + 1) % m]]
                eb = c - nxt
                nb_pt = nxt
                n_iso = next((j for j in range(1, m) if not fl[(k - j - 1) % m]), m)
                iso_ids = [r[(k - j) % m] for j in range(n_iso + 1)]
            nb = np.linalg.norm(eb)
            if nb < 1e-300 or len(iso_ids) < 2:
                continue
            eb /= nb
            probe, _ = _point_along(Va, iso_ids, min(h, 0.3 * _length(Va, iso_ids)))
            if probe is None:
                continue
            ei = probe - c
            ei /= max(np.linalg.norm(ei), 1e-300)
            ang = float(np.degrees(np.arccos(np.clip(eb @ ei, -1, 1))))
            anchored = None if tree is None else bool(tree.query(nb_pt)[0] < 1e-6 * max(h, 1.0))
            rec = {"x": float(c[0]), "y": float(c[1]), "angle": round(ang, 1), "fillet": 0.0,
                   "anchored": anchored, "ring": ri}
            corners.append(rec)
            if radius <= 0 or ang >= SHARP_CORNER or ang < 5 or anchored is False:
                continue
            th = np.radians(ang)
            for rr in (radius, radius / 2, radius / 4):
                t = rr / np.tan(th / 2)
                tb = c + t * eb
                ti, j = _point_along(Va, iso_ids, t)
                if ti is None or j > 0.5 * len(iso_ids) or _seg_dist(tb, segs) > 1e-6 * max(h, 1.0):
                    continue
                if _seg_dist(c + 0.5 * t * eb, segs) > 1e-6 * max(h, 1.0):
                    continue
                bis = eb + ei
                bis /= max(np.linalg.norm(bis), 1e-300)
                ctr = c + rr / np.sin(th / 2) * bis
                a0, a1 = np.arctan2(*(tb - ctr)[::-1]), np.arctan2(*(ti - ctr)[::-1])
                da = (a1 - a0 + np.pi) % (2 * np.pi) - np.pi
                arc = [ctr + rr * np.array([np.cos(a0 + da * s), np.sin(a0 + da * s)])
                       for s in np.linspace(0, 1, n_arc + 1)[1:-1]]
                edits.append((k, to_iso, j, [tb] + arc + [ti]))
                rec["fillet"] = float(rr)
                break
        if not edits:
            new_rings.append(r)
            new_flags.append(fl)
            continue
        # rebuild the ring: replace vertex k and the first j-1 iso vertices by the fillet points
        drop, insert = set(), {}
        for k, to_iso, j, pts in edits:
            ids = []
            for p in pts:
                V.append(tuple(p))
                ids.append(len(V) - 1)
            if to_iso:
                drop.update((k + q) % m for q in range(j))
                insert[(k + j) % m] = ("before", ids)
            else:
                drop.update((k - q) % m for q in range(j))
                insert[(k + 1) % m] = ("before", ids[::-1])
        nr = []
        for idx in range(m):
            if idx in insert:
                for q, vid in enumerate(insert[idx][1]):
                    nr.append(vid)
            if idx not in drop:
                nr.append(r[idx])
        # flags: a segment is on the iso-line unless both ends are on the domain boundary
        Vn = np.array(V)
        onb = [_seg_dist(Vn[v], segs) < 1e-6 * max(h, 1.0) for v in nr]
        mm = len(nr)
        nf = [not (onb[q] and onb[(q + 1) % mm] and _seg_dist(0.5 * (Vn[nr[q]] + Vn[nr[(q + 1) % mm]]), segs)
                   < 1e-6 * max(h, 1.0)) for q in range(mm)]
        new_rings.append(nr)
        new_flags.append(nf)
    return np.array(V), new_rings, new_flags, corners


def _length(V, ids):
    return float(np.linalg.norm(np.diff(V[ids], axis=0), axis=1).sum())


def _occ_faces_2d(V, rings, flags, keep, splines=True, lc=1.0):
    """Planar OCC faces (in the active Gmsh model) of the kept rings. Iso-line runs become cubic
    B-splines with the smoothed contour points as control points (no overshoot), domain-boundary
    runs straight lines. Returns the face tags."""
    from ._gmsh import gmsh
    occ = gmsh.model.occ
    ptag: dict = {}

    def pt(i):
        if i not in ptag:
            ptag[i] = occ.addPoint(V[i, 0], V[i, 1], 0.0, lc)
        return ptag[i]

    def curve(run, iso):
        ids = [pt(i) for i in run]
        if iso and splines and len(run) >= 4:
            return [occ.addBSpline(ids)]
        return _polyline(ids, V, run)

    def loop(r_idx, hole):
        r, fl = list(rings[r_idx]), list(flags[r_idx])
        m = len(r)
        if hole:   # Gmsh/OCC wants the holes oriented like the outer boundary
            fl = [fl[(m - 2 - k) % m] for k in range(m)]
            r = r[::-1]
        start = next((k for k in range(m) if fl[k] != fl[k - 1]), None)
        curves = []
        if start is None:            # one type all around: split into pieces
            nseg = max(4, m // 60) if fl[0] else 1
            cuts = np.linspace(0, m, nseg + 1).astype(int)
            for a, b in zip(cuts[:-1], cuts[1:]):
                curves += curve([r[k % m] for k in range(a, b + 1)], fl[0])
            return occ.addCurveLoop(curves)
        k, done = start, 0
        while done < m:
            typ = fl[k]
            run = [r[k]]
            while done < m and fl[k] == typ:
                k = (k + 1) % m
                run.append(r[k])
                done += 1
            curves += curve(run, typ)
        return occ.addCurveLoop(curves)

    faces = []
    for o, hs in keep:
        faces.append(occ.addPlaneSurface([loop(o, False)] + [loop(h, True) for h in hs]))
    return faces


def _polyline(ids, V, run):
    """Straight segments; collinear interior points are skipped."""
    from ._gmsh import gmsh
    occ = gmsh.model.occ
    keep = [0]
    for k in range(1, len(run) - 1):
        a, b, c = V[run[keep[-1]]], V[run[k]], V[run[k + 1]]
        cr = abs((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]))
        if cr > 1e-9 * max(np.dot(c - a, c - a), 1e-30):
            keep.append(k)
    keep.append(len(run) - 1)
    return [occ.addLine(ids[keep[i]], ids[keep[i + 1]]) for i in range(len(keep) - 1)]


# ----------------------------------------------------------------------------- 3D
SKIN = 0.25             # 3D: material layers on the domain boundary thinner than this x their mesh
                        # edges are removed (a thin skin cannot be meshed again; see #20)


def _remove_skins(P, vals, tets, iso, rel=SKIN):
    """Values with the thin skins of material on the design-domain boundary removed: a boundary
    node above the iso level whose edges into the domain all leave the material within ``rel``
    x their length (a layer much thinner than an element, nearly parallel to the boundary)
    gets the largest value of its inner neighbours, which is below the level. Returns the new
    values and the number of nodes changed."""
    fl = np.concatenate([tets[:, list(f[:3])] for f in TET_FACES])
    _, inv, cnt = np.unique(np.sort(fl, axis=1), axis=0, return_inverse=True, return_counts=True)
    isb = np.zeros(len(P), bool)
    isb[fl[cnt[inv.ravel()] == 1].ravel()] = True
    E = np.concatenate([tets[:, [i, j]] for i in range(4) for j in range(i + 1, 4)])
    E = np.unique(np.sort(E, axis=1), axis=0)
    a, b = E[:, 0], E[:, 1]
    m1, m2 = isb[a] & ~isb[b], isb[b] & ~isb[a]
    bn, inn = np.r_[a[m1], b[m2]], np.r_[b[m1], a[m2]]
    if len(bn) == 0:
        return vals, 0
    inside = vals >= iso
    frac = np.where(inside[inn], np.inf,
                    np.where(inside[bn], (vals[bn] - iso) / np.maximum(vals[bn] - vals[inn], 1e-300), 0.0))
    reach = np.full(len(P), -np.inf)
    np.maximum.at(reach, bn, frac)
    skin = isb & inside & (reach >= 0) & (reach < rel)
    if not skin.any():
        return vals, 0
    best = np.full(len(P), -np.inf)
    np.maximum.at(best, bn, vals[inn])
    vals = vals.copy()
    vals[skin] = np.minimum(best[skin], iso - 1e-9)
    return vals, int(skin.sum())


def design_surface(mesh: Mesh, x: np.ndarray, opts: ExportOptions | None = None, offset: float = 0.0,
                   field=None):
    """3D: watertight triangle surface (V, F) of the region rho >= iso, outward oriented.
    ``field``: extract the level set of this smooth field instead (see :func:`_level_surface`)."""
    opts = opts or ExportOptions()
    if mesh.dim != 3:
        raise ValueError("design_surface is for 3D meshes")
    iso, P, vals, tets = _iso_level(mesh, x, opts, field)
    vals, n_skin = _remove_skins(P, vals, tets, iso)
    vals = np.where(np.abs(vals - iso) < 1e-12, iso + 1e-12, vals)
    inside = vals >= iso
    vs = _Verts(P, vals, iso)
    F = []
    # iso-surface inside the tetrahedra
    cnt = inside[tets].sum(1)
    for t in tets[(cnt > 0) & (cnt < 4)]:
        ins = [i for i in t if inside[i]]
        out = [i for i in t if not inside[i]]
        if len(ins) == 1 or len(ins) == 3:
            a = ins[0] if len(ins) == 1 else out[0]
            others = out if len(ins) == 1 else ins
            tri = [vs.cross(a, b) for b in others]
            F.append(_orient(tri, vs, P[ins].mean(0) - P[out].mean(0), inward=True))
        else:
            q = [vs.cross(ins[0], out[0]), vs.cross(ins[0], out[1]), vs.cross(ins[1], out[1]),
                 vs.cross(ins[1], out[0])]
            g = P[ins].mean(0) - P[out].mean(0)
            F.append(_orient([q[0], q[1], q[2]], vs, g, inward=True))
            F.append(_orient([q[0], q[2], q[3]], vs, g, inward=True))
    # boundary faces of the design domain, clipped to the solid region
    fl = np.concatenate([tets[:, list(f[:3])] for f in TET_FACES])
    opp = np.concatenate([tets[:, f[3]] for f in TET_FACES])
    key = np.sort(fl, axis=1)
    _, inv, counts = np.unique(key, axis=0, return_inverse=True, return_counts=True)
    inv = inv.ravel()
    bmask = counts[inv] == 1
    bfaces, bopp = fl[bmask], opp[bmask]
    sel = inside[bfaces].any(1)
    boundary_pts = set(np.unique(bfaces).tolist())
    for f, o in zip(bfaces[sel], bopp[sel]):
        poly = _clip_polygon(vs, f, inside)
        out_dir = P[f].mean(0) - P[o]
        for k in range(1, len(poly) - 1):
            F.append(_orient([poly[0], poly[k], poly[k + 1]], vs, out_dir, inward=False))
    V, is_edge = vs.array()
    F = np.array(F, int).reshape(-1, 3)
    if len(F) == 0:
        raise ValueError("no material above the iso level")
    # smoothing: crossing points inside the domain move freely, those on the domain boundary
    # slide along their mesh edges (so they stay in it); neighbours of a domain-boundary
    # vertex are only those on the boundary as well
    onb = np.zeros(len(V), bool)
    for k, idx in vs.ids.items():
        if k[0] == "n" or (k[1] in boundary_pts and k[2] in boundary_pts):
            onb[idx] = True
    E = np.concatenate([F[:, [0, 1]], F[:, [1, 2]], F[:, [2, 0]]])
    E = np.unique(np.sort(E, 1), axis=0)
    nb = [[] for _ in range(len(V))]
    for a, b in E:
        if onb[a] == onb[b] or not onb[a]:
            nb[a].append(b)
        if onb[a] == onb[b] or not onb[b]:
            nb[b].append(a)
    nbrs = [np.array(n, int) for n in nb]
    movable = is_edge & np.array([len(n) > 0 for n in nbrs])
    ends = np.array(vs.ends)
    V = _smooth_surface(V, F, nbrs, movable, onb, ends, P, opts.smooth)
    V = _offset_surface(V, F, movable, onb, ends, P, vals, iso, offset)
    V, F, info = _remove_small_parts(V, F, opts.min_part, onb)
    info["iso"] = iso
    info["skin_nodes"] = n_skin
    return V, F, info


def _orient(tri, vs, direction, inward):
    """Order the triangle so that its normal points against ``direction`` (inward=True: the
    direction points into the solid) or along it (inward=False: outward direction)."""
    A, B, C = (np.asarray(vs.coords[i]) for i in tri)
    n = np.cross(B - A, C - A)
    s = float(np.dot(n, direction))
    if (inward and s > 0) or (not inward and s < 0):
        return [tri[0], tri[2], tri[1]]
    return list(tri)


def mesh_volume(V, F) -> float:
    """Enclosed volume of a closed, outward oriented triangle surface."""
    return float(np.einsum("ij,ij->i", V[F[:, 0]], np.cross(V[F[:, 1]], V[F[:, 2]])).sum() / 6.0)


def surface_check(F) -> dict:
    """Topology of a triangle surface: every edge shared by exactly two triangles with opposite
    directions (closed, manifold, consistently oriented)."""
    E = np.concatenate([F[:, [0, 1]], F[:, [1, 2]], F[:, [2, 0]]])
    und = np.sort(E, 1)
    _, c = np.unique(und, axis=0, return_counts=True)
    _, cd = np.unique(E, axis=0, return_counts=True)
    return {"closed": bool(np.all(c == 2)), "oriented": bool(np.all(cd == 1)),
            "n_edges": int(len(c)), "max_edge_use": int(c.max())}


def orient_surface(V, F):
    """Consistently orient a closed manifold triangle surface (breadth-first propagation over
    shared edges), each connected part with outward normals (positive enclosed volume)."""
    from collections import deque
    F = F.copy()
    nf = len(F)
    edge_faces: dict = {}
    for f, tri in enumerate(F):
        for k in range(3):
            a, b = int(tri[k]), int(tri[(k + 1) % 3])
            edge_faces.setdefault((min(a, b), max(a, b)), []).append(f)
    seen = np.zeros(nf, bool)
    comp = np.full(nf, -1)
    nc = 0
    for f0 in range(nf):
        if seen[f0]:
            continue
        seen[f0] = True
        comp[f0] = nc
        q = deque([f0])
        while q:
            f = q.popleft()
            tri = F[f]
            for k in range(3):
                a, b = int(tri[k]), int(tri[(k + 1) % 3])
                for g in edge_faces[(min(a, b), max(a, b))]:
                    if g == f or seen[g]:
                        continue
                    t = F[g]
                    # consistent: the neighbour traverses the shared edge as b -> a
                    if any(int(t[j]) == a and int(t[(j + 1) % 3]) == b for j in range(3)):
                        F[g] = t[[0, 2, 1]]
                    seen[g] = True
                    comp[g] = nc
                    q.append(g)
        nc += 1
    for c in range(nc):
        sel = comp == c
        if mesh_volume(V, F[sel]) < 0:
            F[sel] = F[sel][:, [0, 2, 1]]
    return F


def _components(F, nv):
    import scipy.sparse as sp
    from scipy.sparse.csgraph import connected_components
    E = np.concatenate([F[:, [0, 1]], F[:, [1, 2]]])
    A = sp.coo_matrix((np.ones(len(E)), (E[:, 0], E[:, 1])), shape=(nv, nv))
    return connected_components(A, directed=False)[1]


def _remove_small_parts(V, F, min_part, onb=None):
    lab = _components(F, len(V))[F[:, 0]]
    vols = {c: mesh_volume(V, F[lab == c]) for c in np.unique(lab)}
    total = sum(v for v in vols.values() if v > 0)
    keep_c = [c for c, v in vols.items() if v >= min_part * total or v < 0]
    # negative-volume components are internal voids: keep those inside kept parts (all here)
    big = [c for c in keep_c if vols[c] > 0]
    removed = len([c for c, v in vols.items() if v > 0]) - len(big)
    F = F[np.isin(lab, keep_c)]
    used = np.unique(F)
    remap = -np.ones(len(V), int)
    remap[used] = np.arange(len(used))
    info = {"n_parts": len(big), "n_removed": removed, "n_holes": len(keep_c) - len(big)}
    if onb is not None:
        info["on_boundary"] = np.asarray(onb, bool)[used]    # vertices in the design-domain boundary
    return V[used], remap[F], info


def write_stl(path: str, V: np.ndarray, F: np.ndarray, name: str = "adaptosop design") -> str:
    """Binary STL."""
    V = np.asarray(V, float)
    if V.shape[1] == 2:
        V = np.column_stack([V, np.zeros(len(V))])
    n = np.cross(V[F[:, 1]] - V[F[:, 0]], V[F[:, 2]] - V[F[:, 0]])
    n /= np.maximum(np.linalg.norm(n, axis=1), 1e-300)[:, None]
    rec = np.zeros(len(F), dtype=[("n", "<f4", 3), ("v", "<f4", (3, 3)), ("a", "<u2")])
    rec["n"] = n
    rec["v"] = V[F]
    with open(path, "wb") as f:
        f.write(name.encode()[:80].ljust(80, b" "))
        f.write(np.uint32(len(F)).tobytes())
        f.write(rec.tobytes())
    return path


def read_stl(path: str):
    """Binary STL -> (V, F) with merged vertices."""
    with open(path, "rb") as f:
        f.read(80)
        n = int(np.frombuffer(f.read(4), "<u4")[0])
        rec = np.frombuffer(f.read(50 * n), dtype=[("n", "<f4", 3), ("v", "<f4", (3, 3)), ("a", "<u2")])
    P = rec["v"].reshape(-1, 3).astype(float)
    V, inv = np.unique(P, axis=0, return_inverse=True)
    return V, inv.ravel().reshape(-1, 3)


def _r(v: float) -> str:
    """STEP real: always with a decimal point."""
    t = f"{float(v):.10G}"
    if "E" in t:
        m, e = t.split("E")
        return (m if "." in m else m + ".") + "E" + e
    return t if "." in t else t + "."


def write_faceted_step(path: str, V: np.ndarray, F: np.ndarray, name: str = "adaptosop_design") -> str:
    """STEP (AP214) file with a faceted B-rep solid: one planar triangular face per facet
    (FACETED_BREP of FACE_SURFACEs on PLANEs bounded by POLY_LOOPs; read by OpenCASCADE and FreeCAD)."""
    import datetime
    V = np.asarray(V, float)
    lines = []
    k = [0]

    def ent(txt):
        k[0] += 1
        lines.append(f"#{k[0]}={txt};")
        return k[0]

    ctx = ent("APPLICATION_CONTEXT('automotive design')")
    ent(f"APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000,#{ctx})")
    pctx = ent(f"PRODUCT_CONTEXT('',#{ctx},'mechanical')")
    prod = ent(f"PRODUCT('{name}','{name}','',(#{pctx}))")
    pdfw = ent(f"PRODUCT_DEFINITION_FORMATION('','',#{prod})")
    pdctx = ent(f"PRODUCT_DEFINITION_CONTEXT('part definition',#{ctx},'design')")
    pd = ent(f"PRODUCT_DEFINITION('design','',#{pdfw},#{pdctx})")
    pds = ent(f"PRODUCT_DEFINITION_SHAPE('','',#{pd})")
    lu = ent("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))")
    au = ent("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))")
    su = ent("(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT())")
    unc = ent(f"UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-07),#{lu},'distance_accuracy_value','')")
    gctx = ent(f"(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{unc}))"
               f"GLOBAL_UNIT_ASSIGNED_CONTEXT((#{lu},#{au},#{su}))REPRESENTATION_CONTEXT('',''))")
    p0 = k[0] + 1
    for p in V:
        ent(f"CARTESIAN_POINT('',({_r(p[0])},{_r(p[1])},{_r(p[2])}))")
    A, B, C = V[F[:, 0]], V[F[:, 1]], V[F[:, 2]]
    N = np.cross(B - A, C - A)
    N /= np.maximum(np.linalg.norm(N, axis=1), 1e-300)[:, None]
    U = (B - A) / np.maximum(np.linalg.norm(B - A, axis=1), 1e-300)[:, None]
    faces = []
    for (a, b, c), n, u in zip(F, N, U):
        loop = ent(f"POLY_LOOP('',(#{p0 + a},#{p0 + b},#{p0 + c}))")
        bound = ent(f"FACE_OUTER_BOUND('',#{loop},.T.)")
        dn = ent(f"DIRECTION('',({_r(n[0])},{_r(n[1])},{_r(n[2])}))")
        du = ent(f"DIRECTION('',({_r(u[0])},{_r(u[1])},{_r(u[2])}))")
        ax3 = ent(f"AXIS2_PLACEMENT_3D('',#{p0 + a},#{dn},#{du})")
        plane = ent(f"PLANE('',#{ax3})")
        faces.append(ent(f"FACE_SURFACE('',(#{bound}),#{plane},.T.)"))
    shell = ent("CLOSED_SHELL('',(" + ",".join(f"#{f}" for f in faces) + "))")
    brep = ent(f"FACETED_BREP('{name}',#{shell})")
    origin = ent("CARTESIAN_POINT('',(0.,0.,0.))")
    dz = ent("DIRECTION('',(0.,0.,1.))")
    dx = ent("DIRECTION('',(1.,0.,0.))")
    ax = ent(f"AXIS2_PLACEMENT_3D('',#{origin},#{dz},#{dx})")
    rep_ = ent(f"FACETED_BREP_SHAPE_REPRESENTATION('',(#{ax},#{brep}),#{gctx})")
    ent(f"SHAPE_DEFINITION_REPRESENTATION(#{pds},#{rep_})")
    now = datetime.datetime.now().strftime("%Y-%m-%dT%H:%M:%S")
    head = ["ISO-10303-21;", "HEADER;", "FILE_DESCRIPTION(('AdaptOSOP topology optimization design'),'2;1');",
            f"FILE_NAME('{os.path.basename(path)}','{now}',('AdaptOSOP'),(''),'AdaptOSOP','AdaptOSOP','');",
            "FILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));", "ENDSEC;", "DATA;"]
    with open(path, "w") as f:
        f.write("\n".join(head + lines + ["ENDSEC;", "END-ISO-10303-21;", ""]))
    return path


def step_volume(path: str) -> float:
    """Volume of the solids in a STEP file (OpenCASCADE through Gmsh); a check of the export."""
    from ._gmsh import gmsh

    from .mesh import gmsh_session
    with gmsh_session(), _quiet():
        ents = gmsh.model.occ.importShapes(path)
        gmsh.model.occ.synchronize()
        dim = max(d for d, _ in ents)
        return float(sum(gmsh.model.occ.getMass(d, t) for d, t in ents if d == dim))


class _quiet:
    """Silence output written by OpenCASCADE directly to the C-level stdout."""

    def __enter__(self):
        import sys
        sys.stdout.flush()
        self.fd = os.dup(1)
        self.null = os.open(os.devnull, os.O_WRONLY)
        os.dup2(self.null, 1)
        return self

    def __exit__(self, *exc):
        os.dup2(self.fd, 1)
        os.close(self.fd)
        os.close(self.null)
        return False


# ----------------------------------------------------------------------------- driver
def _volume_matched(extract, measure, target, opts, h, tol=1e-3, max_iter=30):
    """With iso = 'volume' and smoothing: smoothing changes the region measure by up to a few
    percent; it is restored by moving the smoothed crossing points along their mesh edges by a
    common length delta (``_offset``), found by the Illinois (regula falsi) method."""
    r = extract(opts, 0.0)
    if opts.iso != "volume" or opts.smooth <= 0:
        return r
    f0 = measure(r) - target
    if abs(f0) <= tol * target:
        return r
    best = (abs(f0), r)
    a, fa = 0.0, f0
    b = -h if f0 > 0 else h
    rb = extract(opts, b)
    fb = measure(rb) - target
    best = min(best, (abs(fb), rb), key=lambda t: t[0])
    if fa * fb > 0:               # not bracketed within one element size: keep the closest
        return best[1]
    for _ in range(max_iter):
        c = b - fb * (b - a) / (fb - fa) if fb != fa else 0.5 * (a + b)
        rc = extract(opts, c)
        fc = measure(rc) - target
        best = min(best, (abs(fc), rc), key=lambda t: t[0])
        if abs(fc) <= tol * target:
            break
        if fc * fb < 0:
            a, fa = b, fb
        else:
            fa = fa / 2
        b, fb = c, fc
    return best[1]


def step_mesh_check(path: str, h: float, timeout: float, memory_gb: float | None = None) -> dict:
    """Mesh a STEP solid into tetrahedra once, in a child process with a time and memory limit
    (default memory limit: half the RAM). Smooth B-spline faces can make Gmsh stall or use a lot
    of memory; an exported file that fails here is not usable as ``cad_file`` geometry."""
    import time
    from . import mesh as M
    if memory_gb is None:
        try:
            memory_gb = 0.5 * os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES") / 1024 ** 3
        except (ValueError, OSError, AttributeError):
            memory_gb = None
    t0 = time.perf_counter()
    try:
        mm = M.generate({"type": "cad_file", "path": path}, h=h, timeout=timeout, memory_gb=memory_gb)
    except Exception as e:                       # noqa: BLE001 - reported, then the faceted fallback
        return {"ok": False, "error": str(e).split(". Try")[0], "h": h,
                "time": round(time.perf_counter() - t0, 1)}
    return {"ok": True, "n_elements": int(mm.n_elements), "h": h, "time": round(time.perf_counter() - t0, 1)}


def _level_surface(mesh: Mesh, x, opts: ExportOptions, field, target: float):
    """3D, ``smooth_radius`` > 0: the surface of the region field >= iso, on the smooth level set
    itself. The iso-surface of the field sampled at the mesh points is extracted and smoothed as
    usual; then its vertices are moved onto the level set by Newton steps along the gradient
    (domain-face vertices within their face), alternated with a tangential relaxation that evens
    out the triangles. With iso = "volume" the level is adjusted (secant method) until the
    surface encloses the design volume; then the surface is refined (``opts.refine``) and moved
    onto the level set again. Returns (V, F, planar, info, h_surf)."""
    from .smooth_field import DomainFaces, boundary_constraints, project, relax
    from .subdivision import refine_surface
    V, F, info = design_surface(mesh, x, opts, 0.0, field)
    planar = np.asarray(info["on_boundary"], bool)[F].all(axis=1)
    h_surf = float(np.mean(np.linalg.norm(V[F[:, 1]] - V[F[:, 0]], axis=1)))
    iso = float(info["iso"])

    def fit(V, F, kind, A, level, passes):
        # vertices off the domain faces must not leave the domain through them
        free = kind == 0
        V, _ = project(V, field, level, kind, A, step, level=onlevel)
        V = faces.clamp(V, free)
        for _ in range(passes):
            V = relax(V, F, kind, A, 2)
            V, _ = project(V, field, level, kind, A, 0.5 * step, iters=3, level=onlevel)
            V = faces.clamp(V, free)
        return V

    def match(V, F, kind, A, level, passes, tol=1e-3):
        W = fit(V, F, kind, A, level, passes)
        if opts.iso != "volume":
            return W, level
        a, va = level, mesh_volume(W, F)
        if abs(va - target) <= tol * target:
            return W, level
        b = level * (1.02 if va > target else 0.98)
        Wb = fit(V, F, kind, A, b, passes)
        vb = mesh_volume(Wb, F)
        best = min([(abs(va - target), W, a), (abs(vb - target), Wb, b)], key=lambda t: t[0])
        for _ in range(6):
            if abs(vb - target) <= tol * target or vb == va:
                break
            c = b - (vb - target) * (b - a) / (vb - va)
            a, va = b, vb
            b = float(np.clip(c, 0.02, 0.98))
            Wb = fit(V, F, kind, A, b, passes)
            vb = mesh_volume(Wb, F)
            best = min(best, (abs(vb - target), Wb, b), key=lambda t: t[0])
        return best[1], best[2]

    faces = DomainFaces(V, F, planar, h_surf)
    kind, A, onlevel = boundary_constraints(V, F, planar)
    step = 0.5 * h_surf
    V, iso = match(V, F, kind, A, iso, 3)
    if opts.refine > 0:
        V, F, planar = refine_surface(V, F, planar, levels=opts.refine)
        kind, A, onlevel = boundary_constraints(V, F, planar)
        step = 0.5 * h_surf / 2 ** opts.refine
        V = fit(V, F, kind, A, iso, 3)
    # where the level set grazes a domain face, triangles were pushed into it: they are part of
    # the plane face
    planar = faces.lying_in(V, F, planar)
    info["iso"] = iso
    return V, F, planar, info, h_surf


def _genus(V, F) -> int:
    """Total genus (number of through-holes) of a closed triangle surface."""
    E = np.unique(np.sort(np.concatenate([F[:, [0, 1]], F[:, [1, 2]], F[:, [2, 0]]]), 1), axis=0)
    parts = len(np.unique(_components(F, len(V))[np.unique(F)]))
    chi = len(np.unique(F)) - len(E) + len(F)
    return int(round((2 * parts - chi) / 2))


def _topology_change(mesh: Mesh, x, opts: ExportOptions, V, F, info) -> dict:
    """Parts and through-holes of the blended surface and of the plain one: blending removes
    members and holes smaller than about the radius."""
    V0, F0, info0 = design_surface(mesh, x, ExportOptions(iso=opts.iso, smooth=0, min_part=opts.min_part))
    out = {"radius": opts.smooth_radius, "n_parts": [int(info0["n_parts"]), int(info["n_parts"])],
           "holes": [_genus(V0, F0), _genus(V, F)]}
    out["changed"] = out["n_parts"][0] != out["n_parts"][1] or out["holes"][0] != out["holes"][1]
    return out


def export_design(mesh: Mesh, x: np.ndarray, path: str, opts: ExportOptions | None = None,
                  thickness: float | None = None, anchors: np.ndarray | None = None) -> ExportResult:
    """Export the density design ``x`` (one value per element of ``mesh``). ``path`` is the
    file name without extension (e.g. 'out/design'): writes design.step / design.stl, and in
    2D also design_2d.step (planar face). ``thickness`` (2D) defaults to opts.thickness or 1."""
    from ._gmsh import gmsh

    from .mesh import gmsh_session
    opts = opts or ExportOptions()
    base = os.path.splitext(path)[0]
    os.makedirs(os.path.dirname(os.path.abspath(base)), exist_ok=True)
    v = mesh.measures()
    res = ExportResult(dim=mesh.dim, design_volume_fraction=float(np.dot(x, v) / v.sum()))
    h = float(np.median(mesh.element_size()))
    field = None
    if opts.smooth_radius > 0:
        from .smooth_field import SmoothDensity
        field = SmoothDensity(mesh, x, opts.smooth_radius * h)
    if mesh.dim == 3 and field is not None:
        V, F, planar, info, h_surf = _level_surface(mesh, x, opts, field, float(np.dot(x, v)))
        res.smoothing = _topology_change(mesh, x, opts, V, F, info)
    elif mesh.dim == 3:
        V, F, info = _volume_matched(lambda o, d: design_surface(mesh, x, o, d),
                                     lambda r: mesh_volume(r[0], r[1]), float(np.dot(x, v)), opts, h)
        planar = np.asarray(info["on_boundary"], bool)[F].all(axis=1)
        h_surf = float(np.mean(np.linalg.norm(V[F[:, 1]] - V[F[:, 0]], axis=1)))
    if mesh.dim == 3:
        if opts.refine > 0 and field is None:
            # smoother STL and data for the smooth STEP (#20): crease smoothing and Loop subdivision
            from .subdivision import refine_surface
            V, F, planar = refine_surface(V, F, planar, levels=opts.refine)
        res.volume = mesh_volume(V, F)
        res.volume_fraction = res.volume / float(v.sum())
        res.n_triangles = len(F)
        chk = surface_check(F)
        res.watertight = chk["closed"] and chk["oriented"]
        res.n_parts, res.n_removed, res.n_holes = info["n_parts"], info["n_removed"], info["n_holes"]
        res.iso = info["iso"]
        res.curves = "faceted"
        if "stl" in opts.formats:
            res.files["stl"] = write_stl(base + ".stl", V, F)
        if "step" in opts.formats:
            res.files["step"] = base + ".step"
            if opts.step_surfaces == "smooth":
                from .export_smooth import SmoothOptions, smooth_step_isolated
                lc = opts.mesh_size or h
                check = None
                if opts.step_mesh_check > 0:
                    def check(p):
                        return step_mesh_check(p, lc, opts.step_mesh_check)
                try:
                    if field is None:
                        scale, sizes = h_surf, (8.0, 6.0, 11.0)
                    else:
                        # the level set of the blended field is smooth: larger faces (12 edge
                        # lengths across) with more knots follow it closely
                        scale, sizes = 0.75 * h_surf, (16.0, 12.0, 22.0)
                    # trimming the finer faces of a blended surface takes longer: 3 x the time limit
                    timeout = opts.smooth_timeout * (3 if field is not None else 1)
                    res.step_info = smooth_step_isolated(res.files["step"], V, F, SmoothOptions(scale=scale),
                                                         planar=planar, timeout=timeout,
                                                         mesh_check=check, sizes=sizes)
                    res.curves = "smooth"
                except RuntimeError as e:
                    res.step_info = {"fallback": f"faceted STEP written: {e}"}
            if res.curves == "faceted":
                write_faceted_step(res.files["step"], V, F)
        return res
    T = thickness if thickness is not None else (opts.thickness if opts.thickness is not None else 1.0)
    V, rings, flags, keep, info = _volume_matched(lambda o, d: design_contours(mesh, x, o, d, anchors, field),
                                                  lambda r: r[-1]["area"], float(np.dot(x, v)), opts, h)
    res.area = info["area"]
    res.volume = res.area * T
    res.volume_fraction = res.area / float(v.sum())
    res.n_parts, res.n_removed, res.n_holes = info["n_parts"], info["n_removed"], info["n_holes"]
    res.iso = info["iso"]
    res.corners = info.get("corners", [])
    lc = opts.mesh_size or float(np.median(mesh.element_size()))
    res.curves = "splines" if opts.splines else "polylines"
    for attempt in ((opts.splines,) if not opts.splines else (True, False)):
        try:
            with gmsh_session(), _quiet():
                faces = _occ_faces_2d(V, rings, flags, keep, splines=attempt, lc=lc)
                gmsh.model.occ.synchronize()
                if "step" in opts.formats:
                    res.files["step_2d"] = base + "_2d.step"
                    gmsh.write(res.files["step_2d"])
                gmsh.model.occ.extrude([(2, f) for f in faces], 0, 0, T)
                gmsh.model.occ.synchronize()
                if "step" in opts.formats:
                    res.files["step"] = base + ".step"
                    gmsh.write(res.files["step"])
                if "stl" in opts.formats:
                    gmsh.option.setNumber("Mesh.MeshSizeMax", lc)
                    gmsh.option.setNumber("Mesh.Binary", 1)
                    gmsh.model.mesh.generate(2)
                    res.files["stl"] = base + ".stl"
                    gmsh.write(res.files["stl"])
            res.curves = "splines" if attempt else "polylines"
            break
        except Exception:
            if not attempt:
                raise
    if "stl" in res.files:   # Gmsh's surface triangles: orient them consistently outward and rewrite
        Vs, Fs = read_stl(res.files["stl"])
        Fs = orient_surface(Vs, Fs)
        write_stl(res.files["stl"], Vs, Fs)
        res.n_triangles = len(Fs)
        chk = surface_check(Fs)
        res.watertight = chk["closed"] and chk["oriented"]
    return res


def export_very_smooth(mesh: Mesh, x, base: str, radius: float = VERY_SMOOTH_RADIUS,
                       opts: ExportOptions | None = None, **kw) -> ExportResult:
    """The very smooth design files ``<base>_smooth.step`` / ``.stl`` (for 3D printing and for
    assembly CAD): :func:`export_design` with the element densities blended over ``radius``
    element sizes (``smooth_radius``). ``opts`` gives the other export settings; the files of
    the normal export are left as they are. In 2D the shape is the strongly smoothed design of
    :func:`~adaptosop.smooth_design.smooth_design_2d` (smooth periodic splines cut to the design
    domain, also drawn in design_smoothed.png); ``smooth`` (2D, keyword): that design if it was
    already computed with the same radius."""
    from dataclasses import replace
    opts = replace(opts or ExportOptions(), smooth_radius=float(radius))
    smooth = kw.pop("smooth", None)
    if mesh.dim == 2:
        return _very_smooth_2d(mesh, x, base + "_smooth", opts, smooth, kw.get("thickness"))
    return export_design(mesh, x, base + "_smooth", opts, **kw)


def _very_smooth_2d(mesh: Mesh, x, base: str, opts: ExportOptions, smooth=None, thickness=None) -> ExportResult:
    from .smooth_design import smooth_design_2d, write_smooth_files_2d
    x = np.asarray(x, float)
    v = mesh.measures()
    sdz = smooth if smooth is not None else smooth_design_2d(mesh, x, opts.smooth_radius, min_part=opts.min_part)
    T = thickness if thickness is not None else (opts.thickness if opts.thickness is not None else 1.0)
    res = ExportResult(dim=2, design_volume_fraction=float(np.dot(x, v) / v.sum()))
    res.area = float(sdz.area)
    res.volume = res.area * T
    res.volume_fraction = res.area / float(v.sum())
    res.n_parts, res.n_holes, res.iso = sdz.n_parts, sdz.n_holes, float(sdz.iso)
    res.n_removed = int(sdz.info.get("dropped_small_parts", 0))
    res.curves = "splines"
    lc = opts.mesh_size or float(np.median(mesh.element_size()))
    res.files = write_smooth_files_2d(sdz, base, T, opts.formats, lc)
    if "stl" in res.files:
        Vs, Fs = read_stl(res.files["stl"])
        res.n_triangles = len(Fs)
        chk = surface_check(Fs)
        res.watertight = chk["closed"] and chk["oriented"]
    from .smooth_design import design_counts_2d
    raw = design_counts_2d(mesh, x, ExportOptions(iso=opts.iso, smooth=0, min_part=opts.min_part))
    res.smoothing = {"radius": opts.smooth_radius, "n_parts": [raw[0], sdz.n_parts], "holes": [raw[1], sdz.n_holes]}
    res.smoothing["changed"] = bool(sdz.exact) and (res.smoothing["n_parts"][0] != sdz.n_parts
                                                    or res.smoothing["holes"][0] != sdz.n_holes)
    return res
