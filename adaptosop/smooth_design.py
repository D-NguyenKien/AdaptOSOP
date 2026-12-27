# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""The strongly smoothed design of a topology run (GitHub issue #23).

The element densities ``x`` are blended into a smooth field phi with
:class:`~adaptosop.smooth_field.SmoothDensity` (moving least squares with a linear basis over
``radius`` element sizes; the design stays attached to supports and loads). The smoothed design
is the level set of phi that keeps the design volume:

* 2D: phi is sampled on a fine grid (``grid`` points per element size); the closed iso-lines
  are fitted with smooth periodic splines and faired (:func:`fair_curve`: the total variation
  of the tangent angle is penalized, so members that are straight in the design come out
  straight while arcs stay arcs, GitHub issue #24); holes smaller than the smoothing radius and
  parts below ``min_part`` of the area are dropped; the shape is cut to the design domain, so the
  edges and corners of the domain stay straight and sharp. The area of the cut shape is
  measured exactly (OpenCASCADE through Gmsh) and the level is corrected until it is within
  0.2 % of the design area. :func:`write_smooth_files_2d` writes it as ``design_smooth.step``
  (extruded), ``design_smooth_2d.step`` (planar face) and ``design_smooth.stl``.
* 3D: the iso-surface of the very smooth export (the surface of ``design_smooth.stl``).

:func:`smoothed_figure` writes ``design_smoothed.png``: "After AdaptOSOP run" (the element
densities, or in 3D the surface of ``design.stl``) next to "Strongly smoothed", at the same
scale and view, with supports and loads marked.
"""
from __future__ import annotations

import os
from dataclasses import dataclass, field

import numpy as np

from .mesh import Mesh

SMOOTH_FIGURE_RADIUS = 2.5      # default blending radius (element sizes): that of the very smooth export
SPLINE_SIGMA = 0.35             # 2D: rms deviation of the fitted splines from the iso-lines (element sizes)
FAIR_WEIGHT = 60.0              # 2D: weight of the fairing (element sizes); straight members stay straight
FAIR_FULL_LENGTH = 60.0         # 2D: curves shorter than this (element sizes) are faired less
FAIR_CORNER_TURN = 8.0          # 2D: largest turn (degrees) between samples half an element apart
FAIR_EDGE_BAND = 2.0            # 2D: unfaired outside the domain, blended over this band (element sizes)
STUB_WIDTH = 2.5                # 2D: dead-end spikes thinner than this (element sizes) are cut off
MIN_MEMBER = 2.0                # 2D: thinner members of the smoothed design are reported (element sizes)
GRAY_MAX = 0.15                 # 2D: a greyer design is reported (a filtered SIMP design: about 0.1)
MEMBER_LENGTH = 4.0             # 2D: thin pieces shorter than this (element sizes) are not members
LOST_AREA = 4.0                 # 2D: lost pieces of the design of at least this area (element sizes^2) are reported
SPLINE_CHUNK = 40               # 2D STEP: points per spline segment
AREA_TOL = 2e-3                 # 2D: relative area tolerance of the volume-keeping level


@dataclass
class SmoothDesign2D:
    """A strongly smoothed 2D design. ``polys``: [(outer curve, [hole curves])], closed smooth
    curves (n, 2), outer boundaries counter-clockwise and holes clockwise, before the cut to the
    domain; ``domain``: the boundary loops of the design domain, oriented the same way."""
    polys: list
    domain: list
    radius: float                   # blending radius (element sizes)
    iso: float
    design_area: float
    area: float = float("nan")      # of the shape cut to the domain
    n_parts: int = 0
    n_holes: int = 0
    exact: bool = False             # area and counts from OpenCASCADE (else from the grid)
    info: dict = field(default_factory=dict)

    @property
    def curves(self) -> list:
        """All curves (outer boundaries and holes)."""
        return [c for o, hs in self.polys for c in [o] + list(hs)]

    @property
    def area_ratio(self) -> float:
        return self.area / self.design_area


# ----------------------------------------------------------------------------- domain
def _shoelace(Q) -> float:
    x, y = Q[:, 0], Q[:, 1]
    return 0.5 * float(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))


def domain_loops(mesh: Mesh) -> list:
    """Boundary loops (closed point lists, last point not repeated) of a 2D mesh: the edges of
    the corner elements used once, linked; outer loops counter-clockwise, holes clockwise."""
    from matplotlib.path import Path
    el = mesh.corner_elements
    k = el.shape[1]
    E = np.concatenate([el[:, [i, (i + 1) % k]] for i in range(k)])
    key = np.sort(E, axis=1)
    _, inv, cnt = np.unique(key, axis=0, return_inverse=True, return_counts=True)
    B = E[cnt[inv.ravel()] == 1]
    nbr: dict = {}
    for a, b in B:
        nbr.setdefault(int(a), []).append(int(b))
        nbr.setdefault(int(b), []).append(int(a))
    loops, seen = [], set()
    for s in list(nbr):
        if s in seen:
            continue
        loop, prev, cur = [s], None, s
        seen.add(s)
        while True:
            nxt = [n for n in nbr[cur] if n != prev]
            if not nxt:
                break
            n = nxt[0] if (prev is not None or len(nxt) == 1) else nxt[0]
            if n == s:
                break
            if n in seen:
                break
            loop.append(n)
            seen.add(n)
            prev, cur = cur, n
        if len(loop) >= 3:
            loops.append(mesh.nodes[loop, :2].astype(float))
    areas = [abs(_shoelace(L)) for L in loops]
    order = np.argsort(areas)[::-1]
    loops = [loops[i] for i in order]
    out = []
    for i, L in enumerate(loops):
        depth = sum(Path(loops[j]).contains_point(L[0] + 1e-9 * (L.mean(0) - L[0]))
                    for j in range(len(loops)) if j != i and abs(_shoelace(loops[j])) > abs(_shoelace(L)))
        ccw = _shoelace(L) > 0
        out.append(L if (depth % 2 == 0) == ccw else L[::-1])
    return out


def _signed_distance(Q, loops):
    """Signed distance of the points Q to the domain boundary (positive inside)."""
    from matplotlib.path import Path
    from scipy.spatial import cKDTree
    A = np.concatenate([L for L in loops])
    Bn = np.concatenate([np.roll(L, -1, axis=0) for L in loops])
    seg_len = np.linalg.norm(Bn - A, axis=1)
    # samples along each segment; the distance is the exact one to the segments next to the
    # nearest sample
    ns = np.maximum(2, np.ceil(seg_len / (0.25 * np.median(seg_len))).astype(int))
    sid = np.repeat(np.arange(len(A)), ns)
    t = np.concatenate([np.linspace(0, 1, n) for n in ns])
    S = A[sid] + t[:, None] * (Bn[sid] - A[sid])
    _, j = cKDTree(S).query(Q)
    seg = sid[j]
    start = np.concatenate([[0], np.cumsum([len(L) for L in loops])])
    loop_of = np.searchsorted(start, seg, side="right") - 1
    d = np.full(len(Q), np.inf)
    for off in (-1, 0, 1):
        # neighbouring segments in the same loop
        n_l = start[loop_of + 1] - start[loop_of]
        s = start[loop_of] + (seg - start[loop_of] + off) % n_l
        a, b = A[s], Bn[s]
        ab = b - a
        tt = np.clip(np.einsum("ij,ij->i", Q - a, ab) / np.maximum(np.einsum("ij,ij->i", ab, ab), 1e-300), 0, 1)
        d = np.minimum(d, np.linalg.norm(Q - (a + tt[:, None] * ab), axis=1))
    verts = np.concatenate([np.vstack([L, L[:1]]) for L in loops])
    codes = np.concatenate([[Path.MOVETO] + [Path.LINETO] * (len(L) - 1) + [Path.CLOSEPOLY] for L in loops])
    inside = Path(verts, codes).contains_points(Q)
    return np.where(inside, d, -d)


# ----------------------------------------------------------------------------- 2D
def _filled(gen, level):
    """[(outer ring, [hole rings])] of the region field >= level (rings without the repeated
    end point)."""
    out = []
    pts, offs = gen.filled(level, np.inf)
    for P, o in zip(pts, offs):
        rings = [P[o[i]:o[i + 1] - 1] for i in range(len(o) - 1)]
        rings = [r for r in rings if len(r) >= 3]
        if rings:
            out.append((rings[0], rings[1:]))
    return out


def _region_area(polys) -> float:
    return sum(abs(_shoelace(o)) - sum(abs(_shoelace(h)) for h in hs) for o, hs in polys)


def _resample(R, step):
    """The closed polyline R resampled every ``step`` along its length."""
    R2 = np.vstack([R, R[:1]])
    d = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(R2, axis=0), axis=1))]
    n = max(int(round(d[-1] / step)), 8)
    t = np.linspace(0.0, d[-1], n, endpoint=False)
    return np.column_stack([np.interp(t, d, R2[:, 0]), np.interp(t, d, R2[:, 1])])


def fair_curve(Q, lam: float, iters: int = 300):
    """Fair the closed polyline Q (points equally spaced): the points P that minimize

        1/2 sum |P_i - Q_i|^2 + lam * sum |P_{i-1} - 2 P_i + P_{i+1}|.

    The second term is, up to the spacing, the total variation of the tangent angle: the total
    of the absolute turning along the curve. A wave on a straight member turns one way and back
    and costs its whole turning, so it is ironed flat; an arc turns one way only and costs the
    same however it is drawn, so it stays an arc; a corner costs only its angle, so it stays a
    corner. Convex; solved by ADMM, with the linear step diagonal in Fourier space (the
    second difference of a closed curve is circulant)."""
    n = len(Q)
    rho = lam
    dk = 2.0 * np.cos(2.0 * np.pi * np.arange(n) / n) - 2.0     # eigenvalues of the 2nd difference
    denom = (1.0 + rho * dk ** 2)[:, None]

    def d2(P):
        return np.roll(P, 1, axis=0) - 2.0 * P + np.roll(P, -1, axis=0)

    FQ = np.fft.fft(Q, axis=0)
    P = Q.copy()
    z = d2(P)
    u = np.zeros_like(z)
    for _ in range(iters):
        P = np.real(np.fft.ifft((FQ + rho * dk[:, None] * np.fft.fft(z - u, axis=0)) / denom, axis=0))
        v = d2(P) + u
        nv = np.linalg.norm(v, axis=1, keepdims=True)
        z = np.maximum(1.0 - (lam / rho) / np.maximum(nv, 1e-300), 0.0) * v      # group shrinkage
        u = v - z
    return P


def _turning(C):
    """Turning angle (radians) at each point of the closed polyline C."""
    d = np.roll(C, -1, axis=0) - C
    a = np.arctan2(d[:, 1], d[:, 0])
    return np.abs((a - np.roll(a, 1) + np.pi) % (2 * np.pi) - np.pi)


def _round_corners(C, max_turn_deg, iters=80):
    """Round the corners left by the fairing: points that turn by more than
    ``max_turn_deg`` (and two neighbours on each side) are moved towards the middle of their
    neighbours until no point turns that much; straight parts away from corners are not
    touched."""
    lim = np.radians(max_turn_deg)
    C = C.copy()
    for _ in range(iters):
        bad = _turning(C) > lim
        if not bad.any():
            break
        m = bad.copy()
        for k in (1, 2):
            m |= np.roll(bad, k) | np.roll(bad, -k)
        mid = 0.5 * (np.roll(C, 1, axis=0) + np.roll(C, -1, axis=0))
        C[m] = 0.5 * C[m] + 0.5 * mid[m]
    return C


def _cut_stubs(C, width, loops=None, max_cuts=50, stats=None):
    """Cut dead-end spikes off a closed curve (material on its left): a piece of material that
    leaves the curve through a neck narrower than ``width`` and comes back (a curve length of
    at least twice the neck plus 0.4 width), on average thinner than ``width``, lying inside
    the design domain; also a blunt nub, and an acute free tip where it is thinner than width. Such a stub is what is left of a thin member that the design itself does
    not complete (a grey crossing of thin braces): it carries no load. A thin member that
    connects two places is bounded by two curves and is never cut; nor is a member that
    reaches the domain boundary (a support or a load)."""
    from scipy.spatial import cKDTree
    inside = np.ones(len(C), bool) if loops is None else _signed_distance(C, loops) > 0
    for _ in range(max_cuts):
        n = len(C)
        if n < 16:
            break
        seg = np.linalg.norm(np.roll(C, -1, axis=0) - C, axis=1)
        s = np.concatenate([[0.0], np.cumsum(seg)])
        L = s[-1]
        best, best_arc = None, 0.0
        for i, j in cKDTree(C).query_pairs(width, output_type="ndarray"):
            i, j = (i, j) if i < j else (j, i)
            a = s[j] - s[i]
            if a <= L - a:
                idx, arc = np.arange(i, j + 1), a
            else:
                idx, arc = np.r_[np.arange(j, n), np.arange(0, i + 1)], L - a
            d = float(np.linalg.norm(C[i] - C[j]))
            if arc < 2.0 * d + 0.4 * width or arc <= best_arc or not inside[idx].all():
                continue
            area = _shoelace(C[idx])
            if area <= 0 or 2.0 * area / arc > width:     # a void inlet, or not thin
                continue
            best, best_arc = idx, arc
        if best is None:
            break
        keep = np.ones(n, bool)
        keep[best[1:-1]] = False
        C, inside = C[keep], inside[keep]
        if stats is not None:
            stats["stubs_cut"] = stats.get("stubs_cut", 0) + 1
    return C


def _spline_ring(R, sigma, step, fair=0.0, loops=None, stats=None):
    """A smooth closed curve through the ring R: a periodic smoothing spline with rms deviation
    ``sigma``, sampled about every ``step``; R itself if the fit fails. ``fair`` > 0: the curve
    is then faired (:func:`fair_curve` with that weight), so members that are straight in the
    design come out straight, and its corners are rounded. With the domain boundary ``loops``,
    the curve keeps the spline outside the domain and blends into the faired curve within
    FAIR_EDGE_BAND element sizes inside it, so the faired shape meets the domain boundary
    (supports and loads) where the design does (fairing alone rounds the end of a member that
    stands on a support away from it)."""
    from scipy.interpolate import splev, splprep
    R = R[np.r_[True, np.linalg.norm(np.diff(R, axis=0), axis=1) > 1e-12]]
    if len(R) < 8:
        return R
    try:
        tck, _ = splprep([R[:, 0], R[:, 1]], s=len(R) * sigma ** 2, per=1, quiet=2)
        length = float(np.sum(np.linalg.norm(np.diff(np.vstack([R, R[:1]]), axis=0), axis=1)))
        n = int(np.clip(length / step, 48, 4000))
        x, y = splev(np.linspace(0, 1, n, endpoint=False), tck)
        C = np.column_stack([x, y])
        if fair > 0:
            C = _resample(_cut_stubs(_resample(C, length / n), STUB_WIDTH * step / 0.5, loops, stats=stats), length / n)
            # small holes and parts: less fairing (they have no long members to straighten)
            lam = fair * min(1.0, length / (FAIR_FULL_LENGTH * step / 0.5))
            Cf = _round_corners(fair_curve(C, lam), FAIR_CORNER_TURN)
            if loops is not None:
                band = FAIR_EDGE_BAND * step / 0.5
                t = np.clip(_signed_distance(C, loops) / band, 0.0, 1.0)
                a = (1.0 - t * t * (3.0 - 2.0 * t))[:, None]       # 1 outside, 0 deeper than band
                Cf = a * C + (1.0 - a) * Cf
            C = Cf
    except Exception:            # noqa: BLE001 - keep the polyline
        return R
    if not np.isfinite(C).all():
        return R
    # the same signed area as R: an offset along the normals (to the right of the direction of
    # travel, which increases the signed area of either orientation)
    T = np.roll(C, -1, axis=0) - np.roll(C, 1, axis=0)
    nrm = np.column_stack([T[:, 1], -T[:, 0]])
    nrm /= np.maximum(np.linalg.norm(nrm, axis=1, keepdims=True), 1e-300)
    length = float(np.sum(np.linalg.norm(np.roll(C, -1, axis=0) - C, axis=1)))
    C = C + (_shoelace(R) - _shoelace(C)) / max(length, 1e-300) * nrm
    if _self_intersects(C):
        return R
    return C


def _self_intersects(C) -> bool:
    """True if the closed polyline C crosses itself (sweep over segment bounding boxes)."""
    A, B = C, np.roll(C, -1, axis=0)
    n = len(C)
    lo, hi = np.minimum(A, B), np.maximum(A, B)
    order = np.argsort(lo[:, 0])
    for a in range(n):
        i = order[a]
        for b in range(a + 1, n):
            j = order[b]
            if lo[j, 0] > hi[i, 0]:
                break
            if abs(i - j) <= 1 or abs(i - j) == n - 1 or lo[j, 1] > hi[i, 1] or hi[j, 1] < lo[i, 1]:
                continue
            p, r, q, s = A[i], B[i] - A[i], A[j], B[j] - A[j]
            den = r[0] * s[1] - r[1] * s[0]
            if den == 0:
                continue
            t = ((q[0] - p[0]) * s[1] - (q[1] - p[1]) * s[0]) / den
            u = ((q[0] - p[0]) * r[1] - (q[1] - p[1]) * r[0]) / den
            if 0 < t < 1 and 0 < u < 1:
                return True
    return False


def _thinnest(S, far, X, Y, dx, h, t_lim):
    """(thickness, location) of the thinnest member of the boolean raster S (spacing dx): the
    pieces of the centre lines of S (the ridges of the distance to the void) inside ``far``
    where the thickness (twice that distance) is below t_lim and that are at least
    MEMBER_LENGTH element sizes long; a piece's thickness is its median. The teeth of jagged
    element edges and the tips of the corners between two members have short centre lines
    and are not members. (t_lim, None) if there is none."""
    from scipy import ndimage as ndi
    if not (S & far).any():
        return float("nan"), None
    D = ndi.distance_transform_edt(S) * dx
    ridge = S & far & (D >= ndi.maximum_filter(D, size=3) - 1e-9) & (2 * D < t_lim)
    lab, n = ndi.label(ndi.binary_dilation(ridge, iterations=1), structure=np.ones((3, 3)))
    lab = np.where(ridge, lab, 0)
    best = (float(t_lim), None)
    for k, sl in enumerate(ndi.find_objects(lab), 1):
        if sl is None:
            continue
        m = lab[sl] == k
        if m.sum() * dx < MEMBER_LENGTH * h:
            continue
        tk = float(np.median(2 * D[sl][m]))
        if tk < best[0]:
            iy, ix = np.argwhere(m)[m.sum() // 2]
            best = (tk, (float(X[sl][iy, ix]), float(Y[sl][iy, ix])))
    return best


def _grid(lo, hi, dx):
    xs, ys = np.arange(lo[0], hi[0], dx), np.arange(lo[1], hi[1], dx)
    X, Y = np.meshgrid(xs, ys)
    return X, Y, np.column_stack([X.ravel(), Y.ravel()])


def _raster_shape(curves, Q):
    from matplotlib.path import Path
    wind = np.zeros(len(Q))
    for c in curves:                     # outer curves count +1, holes -1
        wind += np.sign(_shoelace(c)) * Path(c).contains_points(Q)
    return wind > 0.5


def _raster_design(mesh: Mesh, x, Q, threshold=0.5):
    import matplotlib.tri as mtri
    e = mesh.elements
    if e.shape[1] in (4, 8, 9):
        tris, owner = np.vstack([e[:, [0, 1, 2]], e[:, [0, 2, 3]]]), np.r_[np.arange(len(e)), np.arange(len(e))]
    else:
        tris, owner = e[:, :3], np.arange(len(e))
    tri = mtri.Triangulation(mesh.nodes[:, 0], mesh.nodes[:, 1], tris)
    k = np.asarray(tri.get_trifinder()(Q[:, 0], Q[:, 1]))
    return (k >= 0) & (np.asarray(x, float)[owner[np.maximum(k, 0)]] >= threshold)


def member_thickness(curves, domain, h, dx=None, t_lim=None):
    """(thinnest member thickness, its location) of a smoothed 2D shape, at least 1.5 element
    sizes inside the domain (where the cut to the domain boundary makes members look thin).
    The shape is rasterized with spacing dx (default h / 6); only members thinner than t_lim
    (default 8 h) and at least MEMBER_LENGTH element sizes long are looked at (see
    :func:`_thinnest`); (t_lim, None) if there is none."""
    dx = dx or h / 6
    P = np.concatenate(curves)
    X, Y, Q = _grid(P.min(0) - 2 * dx, P.max(0) + 2 * dx, dx)
    sdist = _signed_distance(Q, domain)
    S = (_raster_shape(curves, Q) & (sdist > 0)).reshape(X.shape)
    return _thinnest(S, (sdist > 1.5 * h).reshape(X.shape), X, Y, dx, h, t_lim or 8.0 * h)


def design_member_thickness(mesh: Mesh, x, threshold: float = 0.5, dx=None, t_lim=None):
    """(thinnest member thickness, its location) of the design region x >= threshold of a 2D
    mesh (element densities, rasterized with spacing dx, default h / 6), as
    :func:`member_thickness`."""
    h = float(np.median(mesh.element_size()))
    dx = dx or h / 6
    X, Y, Q = _grid(mesh.nodes[:, :2].min(0) - 2 * dx, mesh.nodes[:, :2].max(0) + 2 * dx, dx)
    S = _raster_design(mesh, x, Q, threshold).reshape(X.shape)
    far = (_signed_distance(Q, domain_loops(mesh)) > 1.5 * h).reshape(X.shape)
    return _thinnest(S, far, X, Y, dx, h, t_lim or 8.0 * h)


def lost_material(mesh: Mesh, x, sdz: "SmoothDesign2D", dx=None):
    """Pieces of the design (x >= 0.5) that the strongly smoothed design does not keep: more
    than one element size away from the smoothed shape, each at least LOST_AREA square
    element sizes. Returns [(area in square element sizes, (x, y))], largest first. (A member
    thinner than the blending keeps is lost; the smoothed outline of a member that is kept
    lies within about one element size of its edges.)"""
    from scipy import ndimage as ndi
    h = float(np.median(mesh.element_size()))
    dx = dx or h / 6
    X, Y, Q = _grid(mesh.nodes[:, :2].min(0) - 2 * dx, mesh.nodes[:, :2].max(0) + 2 * dx, dx)
    Sd = _raster_design(mesh, x, Q).reshape(X.shape)
    Ss = (_raster_shape(sdz.curves, Q).reshape(X.shape) if sdz.curves else np.zeros(X.shape, bool))
    lost = Sd & (ndi.distance_transform_edt(~Ss) * dx > h)
    lab, n = ndi.label(lost, structure=np.ones((3, 3)))
    out = []
    for k, sl in enumerate(ndi.find_objects(lab), 1):
        m = lab[sl] == k
        a = m.sum() * dx * dx / h ** 2
        if a >= LOST_AREA:
            iy, ix = np.argwhere(m)[m.sum() // 2]
            out.append((float(a), (float(X[sl][iy, ix]), float(Y[sl][iy, ix]))))
    return sorted(out, reverse=True)

def quality_2d(mesh: Mesh, x, sdz: "SmoothDesign2D") -> dict:
    """The fixed criteria of the strongly smoothed 2D design (GitHub issue #25), each measured
    and compared with its limit; ``warnings``: the criteria not met, in plain words.

    1. the design is nearly black and white: grayness (mean 4 x (1 - x)) at most GRAY_MAX;
    2. every member of the design (x >= 0.5) is at least STUB_WIDTH element sizes thick, the
       width that the blending keeps (thinner members are thinned or lost, and their ends are
       left as dead-end spikes);
    3. no piece of the design of LOST_AREA square element sizes or more is lost: every part of
       the design lies within one element size of the smoothed shape (:func:`lost_material`);
    4. dead-end spikes thinner than STUB_WIDTH are cut off (the one change made to the shape
       beyond the blending and fairing: a dead end carries no load); their number;
    5. every member of the smoothed design is at least MIN_MEMBER element sizes thick;
    6. the area is that of the design within AREA_TOL.
    (The supports and loads must be reached, and stiffness and stress are compared with the
    design, in :func:`adaptosop.smooth_check.check_smoothed_2d`.) Criteria 2 and 4 are
    measured at least 1.5 element sizes inside the domain."""
    x = np.asarray(x, float)
    h = float(np.median(mesh.element_size()))
    v = mesh.measures()
    gray = float((4 * x * (1 - x) * v).sum() / v.sum())
    t_d, at_d = design_member_thickness(mesh, x, t_lim=STUB_WIDTH * h)
    t_s, at_s = (member_thickness(sdz.curves, sdz.domain, h, t_lim=MIN_MEMBER * h) if sdz.curves
                 else (float("nan"), None))
    q = {"grayness": gray, "grayness_max": GRAY_MAX,
         "design_min_member": t_d / h, "design_min_member_at": at_d, "design_min_member_limit": STUB_WIDTH,
         "lost": [{"area": a, "at": p} for a, p in lost_material(mesh, x, sdz)], "lost_area_limit": LOST_AREA,
         "stubs_cut": int(sdz.info.get("stubs_cut", 0)),
         "smoothed_min_member": t_s / h, "smoothed_min_member_at": at_s, "smoothed_min_member_limit": MIN_MEMBER,
         "area_ratio": float(sdz.area_ratio), "area_tol": AREA_TOL}
    w = []

    def at(p):
        return f" near ({p[0]:.3g}, {p[1]:.3g})" if p else ""

    if gray > GRAY_MAX:
        w.append(f"the design is grey (grayness {gray:.2f} > {GRAY_MAX:.2f}): the smoothed outline depends on "
                 "where the grey is cut; use projection (Heaviside) in the optimization")
    if at_d is not None:
        w.append(f"the design has members {t_d / h:.1f} element sizes thick{at(at_d)}, thinner than the "
                 f"{STUB_WIDTH:g} the blending keeps: they come out thinner or are lost; use a larger filter "
                 "radius (rmin) in the optimization")
    if q["lost"]:
        a = sum(d["area"] for d in q["lost"])
        w.append(f"{len(q['lost'])} piece(s) of the design ({a:.0f} square element sizes in all, the largest"
                 f"{at(q['lost'][0]['at'])}) are not in the smoothed design: members too thin or too grey for the "
                 "blending; use a larger filter radius (rmin) or projection (Heaviside) in the optimization")
    if q["stubs_cut"]:
        w.append(f"{q['stubs_cut']} dead-end spike(s) (the ends of thin members that the blending loses) "
                 "were cut off")
    if at_s is not None:
        w.append(f"the smoothed design has a member {t_s / h:.1f} element sizes thick{at(at_s)}, thinner "
                 f"than {MIN_MEMBER:g}")
    if abs(sdz.area_ratio - 1.0) > AREA_TOL:
        w.append(f"the area is {100 * sdz.area_ratio:.1f}% of the design")
    q["warnings"] = w
    return q


def smooth_design_2d(mesh: Mesh, x, radius: float = SMOOTH_FIGURE_RADIUS, grid: int = 4,
                     sigma: float = SPLINE_SIGMA, min_part: float = 0.01, exact: bool = True,
                     fair: float = FAIR_WEIGHT) -> SmoothDesign2D:
    """The strongly smoothed design of the 2D density design ``x`` (see the module docstring).
    ``radius`` and ``sigma`` in element sizes (median); ``grid``: grid points per element size.
    ``exact``: measure the area and count parts and holes with OpenCASCADE (Gmsh) and correct
    the level; else the grid estimate is used."""
    import contourpy

    from .smooth_field import SmoothDensity
    if mesh.dim != 2:
        raise ValueError("smooth_design_2d is for 2D meshes")
    x = np.asarray(x, float)
    h = float(np.median(mesh.element_size()))
    v = mesh.measures()
    target = float(np.dot(x, v))
    R = radius * h
    dx = h / grid
    loops = domain_loops(mesh)
    lo_, hi_ = mesh.nodes[:, :2].min(0) - R - 3 * dx, mesh.nodes[:, :2].max(0) + R + 3 * dx
    xs = np.arange(lo_[0], hi_[0] + dx, dx)
    ys = np.arange(lo_[1], hi_[1] + dx, dx)
    X, Y = np.meshgrid(xs, ys)
    Q = np.column_stack([X.ravel(), Y.ravel()])
    phi = SmoothDensity(mesh, x, R)(Q).reshape(X.shape) if R > 0 else None
    if phi is None:
        raise ValueError("radius must be positive")
    sd = _signed_distance(Q, loops).reshape(X.shape)
    phi_gen = contourpy.contour_generator(xs, ys, phi, fill_type="OuterOffset")
    min_hole = np.pi * (0.5 * R) ** 2
    inside = sd >= 0
    phi_in = np.sort(phi[inside].ravel())[::-1]          # descending: the k largest values

    def grid_area(iso):
        g = np.minimum(phi - iso, sd)
        return _region_area(_filled(contourpy.contour_generator(xs, ys, g, fill_type="OuterOffset"), 0.0))


    def count_level(goal):
        """The level whose number of grid points inside the domain above it, times dx^2, is goal."""
        k = int(np.clip(round(goal / dx ** 2), 1, len(phi_in) - 1))
        return float(np.clip(0.5 * (phi_in[k - 1] + phi_in[k]), 0.02, 0.98))

    def level_for(goal, tol=2e-4):
        """The level whose grid area (cut to the domain) is ``goal``: from the point count,
        then the Illinois method on the contour area (decreasing in the level)."""
        a = count_level(goal)
        fa = grid_area(a) - goal
        if abs(fa) <= tol * goal:
            return a
        b = float(np.clip(a + (0.02 if fa > 0 else -0.02), 0.02, 0.98))
        fb = grid_area(b) - goal
        while fa * fb > 0 and 0.02 < b < 0.98:          # widen until bracketed
            a, fa = b, fb
            b = float(np.clip(b + (0.05 if fb > 0 else -0.05), 0.02, 0.98))
            fb = grid_area(b) - goal
        if fa * fb > 0:
            return b
        side = 0
        for _ in range(30):
            c = (a * fb - b * fa) / (fb - fa)
            fc = grid_area(c) - goal
            if abs(fc) <= tol * goal:
                return c
            if fc * fb < 0:
                a, fa = b, fb
                side = 0
            else:
                if side == 1:
                    fa *= 0.5
                side = 1
            b, fb = c, fc
        return b

    iso = level_for(target)

    fair_w = fair * h

    def curves_at(level):
        polys = _filled(phi_gen, level)
        total = _region_area(polys)
        out, n_drop_holes, n_drop_parts, stats = [], 0, 0, {"stubs_cut": 0}
        for o, hs in polys:
            net = abs(_shoelace(o)) - sum(abs(_shoelace(hh)) for hh in hs)
            if net < min_part * total:
                n_drop_parts += 1
                continue
            oc = _spline_ring(o if _shoelace(o) > 0 else o[::-1], sigma * h, 0.5 * h, fair_w, loops, stats)
            hc = []
            for hh in hs:
                if abs(_shoelace(hh)) < min_hole:
                    n_drop_holes += 1
                    continue
                hc.append(_spline_ring(hh if _shoelace(hh) < 0 else hh[::-1], sigma * h, 0.5 * h, fair_w, loops,
                                       stats))
            out.append((oc, hc))
        return out, {"dropped_small_holes": n_drop_holes, "dropped_small_parts": n_drop_parts, **stats}

    def build(iso):
        polys, drop = curves_at(iso)
        sdz = SmoothDesign2D(polys, loops, radius, iso, target, area=grid_area(iso), info=dict(drop))
        if exact:
            fit_area(sdz)
        return sdz

    def fit_area(sdz):
        try:
            bias = 0.0
            best = None
            for it in range(6):
                area, n_parts, n_holes = _occ_measure(sdz.polys, loops)
                sdz.area, sdz.n_parts, sdz.n_holes, sdz.exact = area, n_parts, n_holes, True
                if best is None or abs(area - target) < abs(best[0] - target):
                    best = (area, n_parts, n_holes, sdz.iso, sdz.polys, dict(sdz.info))
                if abs(area / target - 1.0) <= AREA_TOL:
                    break
                if it == 5:                 # the closest of the attempts
                    sdz.area, sdz.n_parts, sdz.n_holes, sdz.iso, sdz.polys, sdz.info = best
                    break
                # the splines and the dropped pieces change the area by about the same amount at a
                # nearby level: find the level whose grid area makes up for it
                bias += area - target
                sdz.iso = level_for(target - bias)
                sdz.polys, drop = curves_at(sdz.iso)
                sdz.info.update(drop)
        except Exception as e:      # noqa: BLE001 - grid estimate instead
            sdz.info["occ_error"] = str(e)
            sdz.exact = False
            sdz.area = grid_area(sdz.iso)

    sdz = build(iso)
    return sdz


# ----------------------------------------------------------------------------- OpenCASCADE
def _occ_shape(polys, loops):
    """Build (in the current Gmsh model) the smooth shape cut to the domain; returns the
    surface dim-tags."""
    from ._gmsh import gmsh
    occ = gmsh.model.occ

    def loop(P, spline):
        pts = [occ.addPoint(float(p[0]), float(p[1]), 0.0) for p in P]
        if spline:
            # interpolating splines through at most SPLINE_CHUNK points each: OpenCASCADE's
            # interpolation through hundreds of points can loop or lose area
            n = len(pts)
            k = max(1, int(np.ceil(n / SPLINE_CHUNK)))
            cuts = [int(round(i * n / k)) for i in range(k)] + [n]
            ring = pts + [pts[0]]
            c = [occ.addSpline(ring[cuts[i]:cuts[i + 1] + 1]) for i in range(k)]
        else:
            c = [occ.addLine(pts[i], pts[(i + 1) % len(pts)]) for i in range(len(pts))]
        return occ.addCurveLoop(c)

    def faces(rings, spline):
        return [(2, occ.addPlaneSurface([loop(r, spline)])) for r in rings]

    def solid(outer, holes):
        # one boolean for all holes (a hole loop inside the face would not be checked)
        return occ.cut(outer, holes)[0] if holes else outer

    region = solid(faces([o for o, _ in polys], True), faces([hh for _, hs in polys for hh in hs], True))
    dom = solid(faces([L for L in loops if _shoelace(L) > 0], False),
                faces([L for L in loops if _shoelace(L) <= 0], False))
    out = occ.intersect(region, dom)[0]
    occ.synchronize()
    return out


def _occ_measure(polys, loops):
    """(area, number of parts, number of holes) of the smooth shape cut to the domain."""
    from ._gmsh import gmsh

    from .export import _quiet
    from .mesh import gmsh_session
    with gmsh_session(), _quiet():
        faces = _occ_shape(polys, loops)
        area = sum(gmsh.model.occ.getMass(2, t) for _, t in faces)
        holes = sum(len(gmsh.model.occ.getCurveLoops(t)[0]) - 1 for _, t in faces)
    return float(area), len(faces), int(holes)


def write_smooth_files_2d(sdz: SmoothDesign2D, base: str, thickness: float = 1.0,
                          formats=("step", "stl"), mesh_size: float | None = None) -> dict:
    """``<base>.step`` (the smooth shape extruded by ``thickness``), ``<base>_2d.step`` (planar
    face) and ``<base>.stl``. Returns {kind: path}."""
    from ._gmsh import gmsh

    from .export import _quiet, orient_surface, read_stl, write_stl
    from .mesh import gmsh_session
    files = {}
    os.makedirs(os.path.dirname(os.path.abspath(base)) or ".", exist_ok=True)
    with gmsh_session(), _quiet():
        faces = _occ_shape(sdz.polys, sdz.domain)
        if "step" in formats:
            files["step_2d"] = base + "_2d.step"
            gmsh.write(files["step_2d"])
        gmsh.model.occ.extrude(faces, 0, 0, float(thickness))
        gmsh.model.occ.synchronize()
        if "step" in formats:
            files["step"] = base + ".step"
            gmsh.write(files["step"])
        if "stl" in formats:
            if mesh_size:
                gmsh.option.setNumber("Mesh.MeshSizeMax", float(mesh_size))
            gmsh.option.setNumber("Mesh.Binary", 1)
            gmsh.model.mesh.generate(2)
            files["stl"] = base + ".stl"
            gmsh.write(files["stl"])
    if "stl" in files:
        V, F = read_stl(files["stl"])
        write_stl(files["stl"], V, orient_surface(V, F))
    return files


def design_counts_2d(mesh: Mesh, x, opts=None) -> tuple[int, int]:
    """(parts, holes) of the 2D design as the normal export sees it, without pinholes (holes
    smaller than a quarter of an element)."""
    from .export import ExportOptions, design_contours
    V, rings, _, keep, info = design_contours(mesh, np.asarray(x, float), opts or ExportOptions())
    pin = 0.25 * float(np.median(mesh.measures()))
    holes = sum(abs(_shoelace(V[rings[hh]])) >= pin for _, hs in keep for hh in hs)
    return int(info["n_parts"]), int(holes)


# ----------------------------------------------------------------------------- figure
def _compound_path(rings):
    from matplotlib.path import Path
    verts = np.concatenate([np.vstack([r, r[:1]]) for r in rings])
    codes = np.concatenate([[Path.MOVETO] + [Path.LINETO] * (len(r) - 1) + [Path.CLOSEPOLY] for r in rings])
    return Path(verts, codes)


def _draw_anchors(ax, mesh, anchors, dim=2):
    """Supports (triangles) and loads (red arrows or dots) on top of a picture."""
    if not anchors:
        return
    span = float(np.ptp(mesh.nodes[:, :dim], axis=0).max())
    for a in anchors:
        kind, nodes = a[0], np.asarray(a[2], int)
        P = mesh.nodes[nodes]
        if dim == 3:
            if len(P) > 40:            # a few markers per set: the part stays visible behind them
                P = P[np.linspace(0, len(P) - 1, 40).astype(int)]
            ax.scatter(P[:, 0], P[:, 1], P[:, 2], marker="^" if kind == "support" else "o", s=7, alpha=0.8,
                       c="#1f5fbf" if kind == "support" else "#d6292b", depthshade=False, linewidths=0, zorder=5)
            continue
        if kind == "support":
            ax.plot(P[:, 0], P[:, 1], "^", ms=4.5, mfc="#1f5fbf", mec="white", mew=0.4, zorder=5)
        else:
            d = a[3] if len(a) > 3 and a[3] is not None else None
            if d is not None and np.linalg.norm(d[:2]) > 0 and len(P) <= 3:
                u = np.asarray(d[:2], float) / np.linalg.norm(d[:2]) * 0.08 * span
                for p in P:
                    ax.annotate("", xy=p[:2], xytext=p[:2] - u, zorder=6,
                                arrowprops=dict(arrowstyle="-|>", color="#d6292b", lw=1.6, mutation_scale=11))
            else:
                ax.plot(P[:, 0], P[:, 1], "o", ms=3.5, mfc="#d6292b", mec="white", mew=0.4, zorder=6)


def _figure_2d(mesh, x, sdz: SmoothDesign2D, path, anchors=None, title=None, crit=None, dpi=150):
    import matplotlib
    matplotlib.use("Agg", force=False)
    import matplotlib.pyplot as plt
    from matplotlib.patches import PathPatch

    from .viz import plot_density
    lo, hi = mesh.nodes[:, :2].min(0), mesh.nodes[:, :2].max(0)
    w, hgt = hi - lo
    pad = 0.04 * max(w, hgt)
    side_by_side = w <= 1.6 * hgt
    nrow, ncol = (1, 2) if side_by_side else (2, 1)
    pw = 5.2 if side_by_side else 9.0
    ph = pw * (hgt + 2 * pad) / (w + 2 * pad)
    fig, axs = plt.subplots(nrow, ncol, figsize=(pw * ncol + 0.3, ph * nrow + 0.9 + 0.35 * nrow))
    a0, a1 = axs
    plot_density(mesh, x, ax=a0)
    for L in sdz.domain:
        a1.plot(np.r_[L[:, 0], L[0, 0]], np.r_[L[:, 1], L[0, 1]], color="#b9bec8", lw=0.6, zorder=1)
    clip = PathPatch(_compound_path(sdz.domain), facecolor="none", edgecolor="none")
    a1.add_patch(clip)
    shape = PathPatch(_compound_path(sdz.curves), facecolor="black", edgecolor="none", zorder=2)
    a1.add_patch(shape)
    shape.set_clip_path(clip)
    for ax, t in ((a0, "After AdaptOSOP run"), (a1, "Strongly smoothed")):
        _draw_anchors(ax, mesh, anchors)
        ax.set_xlim(lo[0] - pad, hi[0] + pad)
        ax.set_ylim(lo[1] - pad, hi[1] + pad)
        ax.set_aspect("equal")
        ax.set_xticks([])
        ax.set_yticks([])
        for s in ax.spines.values():
            s.set_visible(False)
        ax.set_title(t, fontsize=12, fontweight="bold")
    note = f"densities blended over {sdz.radius:g} element sizes; area {100 * sdz.area_ratio:.1f}% of the design"
    if crit and "smoothed_min_member" in crit:
        t = crit["smoothed_min_member"]
        note += (f"; thinnest member {t:.1f} element sizes" if crit.get("smoothed_min_member_at")
                 else f"; no member thinner than {t:g} element sizes")
        if crit.get("stubs_cut"):
            note += f"; {crit['stubs_cut']} dead-end spike(s) cut off"
    a1.text(0.5, -0.02, note, transform=a1.transAxes, ha="center", va="top", fontsize=8, color="#5b6475")
    warn = [w.split(":")[0] for w in (crit or {}).get("warnings", []) if "dead-end" not in w]
    if warn:
        a1.text(0.5, -0.02 - 0.075 * (1 if side_by_side else 1.6), "check: " + "; ".join(warn),
                transform=a1.transAxes, ha="center", va="top", fontsize=7.5, color="#b4441b", wrap=True)
    marks = [(crit or {}).get("design_min_member_at")] + [d["at"] for d in (crit or {}).get("lost", [])]
    for p in marks:
        if p:
            a0.plot(*p, "o", ms=14, mfc="none", mec="#d6292b", mew=1.4, zorder=7)
    p = (crit or {}).get("smoothed_min_member_at")
    if p:
        a1.plot(*p, "o", ms=14, mfc="none", mec="#d6292b", mew=1.4, zorder=7)
    if title:
        fig.suptitle(title, fontsize=10, color="#5b6475")
    fig.tight_layout()
    fig.savefig(path, dpi=dpi, bbox_inches="tight", pad_inches=0.15)
    plt.close(fig)


def _render_surface(ax, V, F, lims, view):
    from matplotlib.colors import LightSource
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    T = V[F]
    n = np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0])
    n /= np.maximum(np.linalg.norm(n, axis=1, keepdims=True), 1e-300)
    ls = LightSource(azdeg=315, altdeg=45)
    light = ls.direction if hasattr(ls, "direction") else np.array([-0.5, 0.5, 0.7])
    shade = 0.35 + 0.65 * np.abs(n @ (light / np.linalg.norm(light)))
    base = np.array([0.62, 0.66, 0.74])
    cols = np.clip(shade[:, None] * base, 0, 1)
    # edges in the face colour: no seams between the triangles
    ax.computed_zorder = False          # markers of supports and loads stay on top
    ax.add_collection3d(Poly3DCollection(T, facecolors=cols, edgecolors=cols, linewidths=0.15, zorder=1))
    for i, f in enumerate((ax.set_xlim, ax.set_ylim, ax.set_zlim)):
        f(lims[0][i], lims[1][i])
    ax.set_box_aspect(lims[1] - lims[0])
    ax.view_init(*view)
    ax.set_axis_off()


def _figure_3d(mesh, raw, smooth, path, anchors=None, title=None, info="", dpi=150):
    import matplotlib
    matplotlib.use("Agg", force=False)
    import matplotlib.pyplot as plt
    lo, hi = mesh.nodes.min(0), mesh.nodes.max(0)
    lims = np.array([lo, hi])
    fig = plt.figure(figsize=(11, 5.2))
    for k, (VF, t) in enumerate(((raw, "After AdaptOSOP run"), (smooth, "Strongly smoothed"))):
        ax = fig.add_subplot(1, 2, k + 1, projection="3d")
        _render_surface(ax, VF[0], VF[1], lims, (24, -58))
        _draw_anchors(ax, mesh, anchors, dim=3)
        ax.set_title(t, fontsize=12, fontweight="bold")
    if info:
        fig.text(0.75, 0.04, info, ha="center", fontsize=8, color="#5b6475")
    if title:
        fig.suptitle(title, fontsize=10, color="#5b6475")
    fig.subplots_adjust(left=0, right=1, bottom=0.06, top=0.9, wspace=0)
    fig.savefig(path, dpi=dpi, bbox_inches="tight", pad_inches=0.15)
    plt.close(fig)


def smooth_surface_3d(mesh: Mesh, x, radius: float = SMOOTH_FIGURE_RADIUS, opts=None):
    """(V, F, info) of the strongly smoothed 3D design: the volume-keeping iso-surface of the
    blended densities (the surface of the very smooth export)."""
    from dataclasses import replace

    from .export import ExportOptions, _level_surface, _topology_change
    from .smooth_field import SmoothDensity
    opts = replace(opts or ExportOptions(), smooth_radius=float(radius))
    x = np.asarray(x, float)
    h = float(np.median(mesh.element_size()))
    fld = SmoothDensity(mesh, x, radius * h)
    V, F, _, info, _ = _level_surface(mesh, x, opts, fld, float(np.dot(x, mesh.measures())))
    info = dict(info)
    info["smoothing"] = _topology_change(mesh, x, opts, V, F, info)
    return V, F, info


def raw_surface_3d(mesh: Mesh, x, opts=None):
    """(V, F) of the design surface of the normal export (the surface of ``design.stl``)."""
    from .export import ExportOptions, _volume_matched, design_surface, mesh_volume
    opts = opts or ExportOptions()
    x = np.asarray(x, float)
    h = float(np.median(mesh.element_size()))
    V, F, _ = _volume_matched(lambda o, d: design_surface(mesh, x, o, d), lambda r: mesh_volume(r[0], r[1]),
                              float(np.dot(x, mesh.measures())), opts, h)
    return V, F


def smoothed_figure(mesh: Mesh, x, path: str, radius: float = SMOOTH_FIGURE_RADIUS, anchors=None,
                    title: str | None = None, opts=None, smooth: SmoothDesign2D | None = None) -> dict:
    """Write ``path`` (design_smoothed.png): the design after the run next to the strongly
    smoothed design, at the same scale and view. ``anchors``: [(kind, name, node ids[,
    direction])] of supports ("support") and loads ("load"), drawn on both pictures. ``smooth``
    (2D): a :class:`SmoothDesign2D` already computed. Returns a summary: radius, volume ratio,
    parts and holes of the design and of the smoothed design, and whether they changed."""
    import time
    t0 = time.perf_counter()
    x = np.asarray(x, float)
    os.makedirs(os.path.dirname(os.path.abspath(path)) or ".", exist_ok=True)
    if mesh.dim == 2:
        sdz = smooth if smooth is not None else smooth_design_2d(mesh, x, radius)
        try:
            raw_counts = design_counts_2d(mesh, x, opts)
        except Exception:        # noqa: BLE001 - no counts for the comparison
            raw_counts = None
        try:
            crit = quality_2d(mesh, x, sdz)
        except Exception as e:      # noqa: BLE001 - the figure is drawn anyway
            crit = {"error": str(e), "warnings": []}
        _figure_2d(mesh, x, sdz, path, anchors, title, crit)
        out = {"file": os.path.basename(path), "radius": radius, "volume_ratio": sdz.area_ratio, "criteria": crit,
               "n_parts": sdz.n_parts, "n_holes": sdz.n_holes, "exact": sdz.exact}
        out.update({k: v for k, v in sdz.info.items() if v})
        if raw_counts is not None:
            out["design_n_parts"], out["design_n_holes"] = raw_counts
            out["changed"] = bool(sdz.exact and (sdz.n_parts, sdz.n_holes) != raw_counts)
    else:
        from .export import mesh_volume
        Vr, Fr = raw_surface_3d(mesh, x, opts)
        Vs, Fs, info = smooth_surface_3d(mesh, x, radius, opts)
        target = float(np.dot(x, mesh.measures()))
        ratio = mesh_volume(Vs, Fs) / target
        sm = info.get("smoothing") or {}
        _figure_3d(mesh, (Vr, Fr), (Vs, Fs), path, anchors, title,
                   f"densities blended over {radius:g} element sizes; volume {100 * ratio:.1f}% of the design")
        out = {"file": os.path.basename(path), "radius": radius, "volume_ratio": ratio}
        if sm:
            out["design_n_parts"], out["n_parts"] = sm["n_parts"]
            out["design_n_holes"], out["n_holes"] = sm["holes"]
            out["changed"] = bool(sm.get("changed"))
    out["time_s"] = time.perf_counter() - t0
    return out
