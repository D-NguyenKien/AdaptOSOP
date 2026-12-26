# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Smooth 3D STEP export: the exported triangle surface of a design as a solid bounded by
smooth (B-spline) faces instead of one planar face per triangle.

Steps (all on the closed, consistently oriented triangle surface of :mod:`adaptosop.export`):

1. **Segmentation into disk-shaped patches.** Edges where the surface folds sharply (dihedral
   angle above ``feature_angle``, e.g. where the iso-surface meets a face of the design domain)
   always separate patches. Inside each region bounded by such edges, seeds are placed by
   farthest-point sampling (one per ``patch_size``^2 of area) and the triangles are assigned
   to the nearest seed along the surface (multi-source Dijkstra on the triangle adjacency;
   crossing a bend costs more). A patch that is not a topological disk (one boundary loop,
   Euler characteristic 1), whose normals turn by more than ``max_turn``, or that touches
   itself at a vertex is split again.
2. **Patch boundaries.** Vertices shared by three or more patches are corners; the boundary
   between two patches is cut at the corners into chains (closed chains get three corners).
   Each chain becomes a curve (an interpolating spline through every ``stride``-th vertex, or
   a line). Every face gets its own copy of its curves (OpenCASCADE's filling algorithm
   changes the edges it is built on, and can crash when a later face reuses them).
3. **Faces.** Each patch becomes an OpenCASCADE filling surface (BRepFill_Filling, through
   Gmsh) bounded by its curves and passing near interior points of the patch. Planar patches
   become plane surfaces.
4. **Solid.** The faces of each connected part are sewn (tolerance ``sew_rel`` x the mean edge
   length) into a closed shell and a solid, written as STEP. The enclosed volume, the distance
   of the triangle vertices to the smooth faces, and the re-imported STEP file are checked;
   :func:`smooth_step` raises if a check fails, and the caller then writes the faceted STEP.

OpenCASCADE can crash or stall on an unlucky filling surface, so :mod:`adaptosop.export` runs
:func:`smooth_step` in a child process with a time limit (:func:`smooth_step_isolated`).
"""
from __future__ import annotations

import heapq
from dataclasses import dataclass

import numpy as np


@dataclass
class SmoothOptions:
    patch_size: float | None = None     # target patch diameter (default 8 x the mean edge length)
    feature_angle: float = 40.0         # dihedral angle (degrees) that always separates patches
    max_turn: float = 70.0              # largest angle between a patch normal and its mean normal
    stride: int | None = None           # boundary vertices skipped between spline points (default: auto)
    interior_points: int = 40           # interior constraint points per filling surface
    max_patches: int = 4000
    min_patch: float = 0.1              # patches smaller than this x patch_size^2 are merged into a neighbour
    max_merges: int = 10                # patches merged after a failed face
    tol_volume: float = 0.03            # accepted relative volume difference to the triangle surface
    tol_deviation: float = 1.5          # accepted largest vertex-to-face distance / mean edge length
    degree: int = 2                     # filling surfaces: initial degree,
    curve_points: int = 10              # points per boundary curve,
    max_degree: int = 4                 # largest degree and
    max_segments: int = 2               # number of spans (simple surfaces are fast to mesh in CAD)
    tol3d_rel: float = 0.01             # distance to the boundary curves / mean edge length
    sew_rel: float = 0.05               # sewing tolerance / mean edge length
    num_iter: int = 2                   # filling surfaces: solver iterations
    anisotropic: bool = False           # filling surfaces: anisotropic parametrization
    faces: str = "fit"                  # curved faces: "fit" (least-squares B-spline, trimmed by its
                                        # curves; a filling where that is not possible) or "filling"
    fit_rings: int = 1                  # fitted faces: vertex rings next to the boundary left out of the fit
    fit_bend: float = 0.1               # fitted faces: bending penalty
    fit_weight: float = 100.0           # fitted faces: weight of the boundary-curve samples
    trim: str = "3d"                    # fitted faces: trimmed by the 3D curves ("3d") or their
                                        # projections in the parameter plane ("2d")
    scale: float | None = None          # length scale of patches, curves and tolerances (default:
                                        # the mean edge length of the surface)


# ----------------------------------------------------------------------------- triangle topology
def _edges(F):
    """Unique undirected edges, the edge index of each triangle side (k: v[k] -> v[k+1]) and the
    two triangles of each edge (closed manifold surface)."""
    E = np.vstack([F[:, [0, 1]], F[:, [1, 2]], F[:, [2, 0]]])
    key = np.sort(E, axis=1)
    uniq, inv = np.unique(key, axis=0, return_inverse=True)
    inv = inv.ravel()
    te = inv.reshape(3, -1).T                      # (nf, 3) edge of side k
    owner = np.tile(np.arange(len(F)), 3)
    order = np.argsort(inv, kind="stable")
    cnt = np.bincount(inv, minlength=len(uniq))
    if np.any(cnt != 2):
        raise ValueError("the surface is not a closed 2-manifold")
    et = owner[order].reshape(-1, 2)               # (ne, 2) triangles of each edge
    return uniq, te, et


def _geometry(V, F):
    n = np.cross(V[F[:, 1]] - V[F[:, 0]], V[F[:, 2]] - V[F[:, 0]])
    a = 0.5 * np.linalg.norm(n, axis=1)
    n = n / np.maximum(2 * a, 1e-300)[:, None]
    return n, a, V[F].mean(axis=1)


def _components(nf, et, allowed):
    """Connected triangle sets through the edges where ``allowed``."""
    parent = np.arange(nf)

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for (a, b) in et[allowed]:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb
    roots = np.array([find(i) for i in range(nf)])
    _, lab = np.unique(roots, return_inverse=True)
    return lab


# ----------------------------------------------------------------------------- segmentation
class _Segmenter:
    def __init__(self, V, F, opts: SmoothOptions, boundary=None, planar=None):
        self.V, self.F, self.o = V, F, opts
        self.E, self.te, self.et = _edges(F)
        n, self.a, self.c = _geometry(V, F)
        # the triangle normals of a marching-tetrahedra surface are noisy: use the normals
        # averaged over the vertices (area weighted) for the bends inside the iso-surface
        vn = np.zeros_like(V)
        for k in range(3):
            np.add.at(vn, F[:, k], n * self.a[:, None])
        sn = vn[F].sum(axis=1)
        sn /= np.maximum(np.linalg.norm(sn, axis=1), 1e-300)[:, None]
        if planar is not None:              # triangles on a face of the design domain
            tb = np.asarray(planar, bool)
        elif boundary is not None:          # ... or all of whose vertices are on the domain boundary
            tb = np.asarray(boundary, bool)[F].all(axis=1)
        else:
            tb = np.zeros(len(F), bool)
        sn[tb] = n[tb]                      # domain-face triangles are planar: exact normals
        self.n, self.tb = sn, tb
        cosang = np.einsum("ij,ij->i", self.n[self.et[:, 0]], self.n[self.et[:, 1]])
        self.feature = cosang < np.cos(np.radians(opts.feature_angle))
        self.feature |= tb[self.et[:, 0]] != tb[self.et[:, 1]]      # iso-surface meets the domain boundary
        d = np.linalg.norm(self.c[self.et[:, 0]] - self.c[self.et[:, 1]], axis=1)
        self.w = d * (1.0 + 4.0 * (1.0 - np.clip(cosang, -1, 1)))     # bends cost more
        nf = len(F)
        self.nbr = [[] for _ in range(nf)]
        for k, (a, b) in enumerate(self.et):
            if not self.feature[k]:
                self.nbr[a].append((b, self.w[k]))
                self.nbr[b].append((a, self.w[k]))
        L = np.linalg.norm(V[self.E[:, 0]] - V[self.E[:, 1]], axis=1)
        self.h = opts.scale or float(np.mean(L))
        self.size = opts.patch_size or 8.0 * self.h

    def _dijkstra(self, seeds, region):
        """Assign the triangles of ``region`` (bool mask) to the nearest seed."""
        lab = np.full(len(self.F), -1)
        dist = np.full(len(self.F), np.inf)
        pq = []
        for k, s in enumerate(seeds):
            dist[s] = 0.0
            lab[s] = k
            pq.append((0.0, s))
        heapq.heapify(pq)
        while pq:
            d, i = heapq.heappop(pq)
            if d > dist[i]:
                continue
            for j, w in self.nbr[i]:
                if region[j] and d + w < dist[j]:
                    dist[j] = d + w
                    lab[j] = lab[i]
                    heapq.heappush(pq, (d + w, j))
        return lab, dist

    def _fps(self, idx, k, first=None):
        """k farthest-point seeds (Euclidean, triangle centroids) among triangles ``idx``."""
        c = self.c[idx]
        s = [int(np.argmax(self.a[idx]))] if first is None else [int(np.flatnonzero(idx == first)[0])]
        d = np.linalg.norm(c - c[s[0]], axis=1)
        for _ in range(k - 1):
            j = int(np.argmax(d))
            if d[j] <= 0:
                break
            s.append(j)
            d = np.minimum(d, np.linalg.norm(c - c[j], axis=1))
        return [int(idx[j]) for j in s]

    def run(self) -> np.ndarray:
        nf = len(self.F)
        region = _components(nf, self.et, ~self.feature)
        labels = np.full(nf, -1)
        nxt = 0
        for r in range(region.max() + 1):
            idx = np.flatnonzero(region == r)
            # a flat region on a face of the design domain becomes one plane face (with holes)
            k = 1 if self._plane(idx) else max(1, int(round(self.a[idx].sum() / self.size ** 2)))
            seeds = self._fps(idx, k)
            mask = region == r
            lab, _ = self._dijkstra(seeds, mask)
            for q in np.unique(lab[idx]):
                labels[idx[lab[idx] == q]] = nxt
                nxt += 1
        # split patches until each is a disk with a bounded turn of its normal
        for _ in range(60):
            bad = [p for p in range(labels.max() + 1) if not self._ok(labels, p)]
            if not bad:
                break
            if labels.max() + 1 + len(bad) > self.o.max_patches:
                raise RuntimeError("too many patches")
            for p in bad:
                idx = np.flatnonzero(labels == p)
                if len(idx) < 2:
                    continue
                seeds = self._fps(idx, 2)
                mask = labels == p
                lab, _ = self._dijkstra(seeds, mask)
                new = labels.max() + 1
                labels[idx[lab[idx] == 1]] = new
                rest = idx[lab[idx] < 0]
                if len(rest):                       # unreachable pieces (cut by a feature): own patches
                    sub = _components(nf, self.et, ~self.feature)
                    for q in np.unique(sub[rest]):
                        labels[rest[sub[rest] == q]] = labels.max() + 1
        else:
            raise RuntimeError("patch segmentation did not converge")
        labels = np.unique(labels, return_inverse=True)[1].ravel()
        # small patches (left over by the splitting) have many corners for their size and are
        # the ones OpenCASCADE's filling fails on: merge each into a neighbour when the result
        # is still a valid patch
        small = self.o.min_patch * self.size ** 2
        area = np.bincount(labels, self.a)
        for p in np.argsort(area):
            if area[p] >= small or not np.any(labels == p):
                continue
            merged = self.merge(labels, p)
            if merged is not None:
                labels = merged
        # tiny patches cut off by sharp edges (a few triangles folded at a crease) would become
        # tiny faces that stall the meshing of the solid: merge them across the sharp edge
        area = np.bincount(labels, self.a)
        for p in np.argsort(area):
            if area[p] >= 0.05 * small or not np.any(labels == p):
                continue
            merged = self.merge(labels, p, turn=False, across=True)
            if merged is not None:
                labels = merged
        labels = self.straighten(labels)
        return np.unique(labels, return_inverse=True)[1].ravel()

    def straighten(self, labels, passes: int = 10):
        """Remove the teeth of the patch boundaries (a triangle with two neighbours in another
        patch moves to that patch, if both patches stay valid): the boundaries then follow the
        mesh edges with less zigzag, so smooth curves fit them closely."""
        labels = labels.copy()
        a, b = self.et[~self.feature, 0], self.et[~self.feature, 1]
        for _ in range(passes):
            diff = labels[a] != labels[b]
            nb = {}
            for x, y in zip(a[diff], b[diff]):
                nb.setdefault(int(x), []).append(int(y))
                nb.setdefault(int(y), []).append(int(x))
            changed = 0
            for t, ys in nb.items():
                v, c = np.unique(labels[ys], return_counts=True)
                if c.max() < 2:
                    continue
                q, p = v[c.argmax()], labels[t]
                labels[t] = q
                if np.any(labels == p) and self._ok(labels, p, False) and self._ok(labels, q, False):
                    changed += 1
                else:
                    labels[t] = p
            if not changed:
                break
        return labels

    def merge(self, labels, p, turn: bool = True, across: bool = False):
        """Labels with patch ``p`` merged into the neighbour (across a non-feature edge, or any
        edge if ``across``; curved neighbours first) with the longest common boundary for which
        the merged patch is valid; None if there is none."""
        la, lb = labels[self.et[:, 0]], labels[self.et[:, 1]]
        on = ((la == p) != (lb == p)) & (True if across else ~self.feature)
        if not on.any():
            return None
        nb = np.where(la[on] == p, lb[on], la[on])
        cand, cnt = np.unique(nb, return_counts=True)
        if across:                  # a curved piece must not make a plane face curved
            flat = np.array([self._plane(np.flatnonzero(labels == q)) for q in cand])
            order = np.lexsort((-cnt, flat))
            if not self._plane(np.flatnonzero(labels == p)):
                order = order[~flat[order]]
        else:
            order = np.argsort(-cnt)
        for q in cand[order]:
            new = labels.copy()
            new[labels == p] = q
            if self._ok(new, q, turn):
                return new
        return None

    def _plane(self, idx) -> bool:
        """Do the triangles ``idx`` lie in one plane of the design domain? (All on the domain
        boundary, with one normal: the triangles on a curved domain face, such as a hole, are
        patches like the others.)"""
        if len(idx) == 0 or not self.tb[idx].all():
            return False
        nm = (self.n[idx] * self.a[idx, None]).sum(axis=0)
        nm /= max(np.linalg.norm(nm), 1e-300)
        return bool(np.min(self.n[idx] @ nm) > 0.9995)

    def _ok(self, labels, p, turn: bool = True) -> bool:
        idx = np.flatnonzero(labels == p)
        if len(idx) == 0:
            return True
        if len(idx) == 1:
            return True
        nm = (self.n[idx] * self.a[idx, None]).sum(axis=0)
        nm /= max(np.linalg.norm(nm), 1e-300)
        if turn and np.min(self.n[idx] @ nm) < np.cos(np.radians(self.o.max_turn)):
            return False
        # connected through non-feature edges?
        e = self.te[idx].ravel()
        ue, cnt = np.unique(e, return_counts=True)
        inner = ue[cnt == 2]
        bnd = ue[cnt == 1]
        nv = len(np.unique(self.F[idx]))
        plane = self._plane(idx)
        if nv - len(ue) + len(idx) != 1 and not plane:    # Euler characteristic of a disk
            return False
        bv = self.E[bnd].ravel()
        _, vc = np.unique(bv, return_counts=True)
        if np.any(vc != 2):                         # the boundary touches itself
            return False
        if plane:                                   # plane face: connected, holes allowed
            return _connected(idx, self.et, self.feature)
        # one boundary loop: |boundary edges| == |boundary vertices| and connected
        if len(bnd) != len(np.unique(bv)):
            return False
        loops = _count_loops(self.E[bnd])
        return loops == 1 and len(inner) >= 0


def _connected(idx, et, feature) -> bool:
    """Are the triangles ``idx`` connected through non-feature edges?"""
    inside = np.zeros(int(et.max()) + 1, bool)
    inside[idx] = True
    e = et[inside[et[:, 0]] & inside[et[:, 1]] & ~feature]
    adj = {int(t): [] for t in idx}
    for x, y in e:
        adj[int(x)].append(int(y))
        adj[int(y)].append(int(x))
    seen, stack = set(), [int(idx[0])]
    while stack:
        u = stack.pop()
        if u not in seen:
            seen.add(u)
            stack.extend(adj[u])
    return len(seen) == len(idx)


def _count_loops(edges) -> int:
    adj = {}
    for a, b in edges:
        adj.setdefault(int(a), []).append(int(b))
        adj.setdefault(int(b), []).append(int(a))
    seen, loops = set(), 0
    for v in adj:
        if v in seen:
            continue
        loops += 1
        stack = [v]
        while stack:
            u = stack.pop()
            if u in seen:
                continue
            seen.add(u)
            stack.extend(w for w in adj[u] if w not in seen)
    return loops


class FillError(RuntimeError):
    """OpenCASCADE could not build the face of patch ``patch``."""

    def __init__(self, patch, msg):
        super().__init__(msg)
        self.patch = patch


def segment(V, F, opts: SmoothOptions | None = None, boundary=None, planar=None) -> np.ndarray:
    """Patch label of every triangle (disk-shaped patches, see the module docstring).
    ``boundary``: vertices on the design-domain boundary (their triangles are planar faces), or
    ``planar``: per triangle, True on a face of the design domain."""
    return _Segmenter(np.asarray(V, float), np.asarray(F, int), opts or SmoothOptions(), boundary, planar).run()


# ----------------------------------------------------------------------------- boundaries
def _patch_loops(F, idx):
    """Ordered boundary vertex cycles of the patch ``idx`` (triangle orientation). A disk has
    one; a planar face with holes has one per hole as well."""
    half = set()
    for t in idx:
        f = F[t]
        for k in range(3):
            half.add((int(f[k]), int(f[(k + 1) % 3])))
    nxt = {}
    for (a, b) in half:
        if (b, a) not in half:
            if a in nxt:
                raise RuntimeError("boundary loop is not simple")
            nxt[a] = b
    loops, seen = [], set()
    for start in sorted(nxt):
        if start in seen:
            continue
        loop, v = [start], nxt[start]
        seen.add(start)
        while v != start:
            if v in seen or v not in nxt:
                raise RuntimeError("boundary loop is not simple")
            loop.append(v)
            seen.add(v)
            v = nxt[v]
        loops.append(loop)
    return loops


def _patch_loop(F, idx):
    """The boundary cycle of the disk patch ``idx``."""
    loops = _patch_loops(F, idx)
    if len(loops) != 1:
        raise RuntimeError("boundary loop is not simple")
    return loops[0]


def boundary_graph(V, F, labels):
    """Corners, chains (vertex lists between corners, shared by two patches) and, per patch, its
    boundary cycles, each a list of (chain index, forward?), the outer one first, and the
    vertex cycles themselves. Only planar patches have more than one cycle."""
    npatch = labels.max() + 1
    cycles = []
    for p in range(npatch):
        idx = np.flatnonzero(labels == p)
        cyc = _patch_loops(F, idx)
        if len(cyc) > 1:              # outer cycle first: the largest area in the patch plane
            c = V[np.unique(F[idx])].mean(axis=0)
            n = np.cross(V[F[idx, 1]] - V[F[idx, 0]], V[F[idx, 2]] - V[F[idx, 0]]).sum(axis=0)

            def area(lp):
                P = V[lp] - c
                return float(np.dot(np.cross(P, np.roll(P, -1, axis=0)).sum(axis=0), n))
            cyc.sort(key=area, reverse=True)
        cycles.append(cyc)
    all_loops = [lp for cyc in cycles for lp in cyc]
    owner = [p for p, cyc in enumerate(cycles) for _ in cyc]
    vp = {}
    for p, lp in zip(owner, all_loops):
        for v in lp:
            vp.setdefault(v, set()).add(p)
    corner = {v for v, ps in vp.items() if len(ps) >= 3}
    # the patch on the other side of each directed boundary edge
    other = {}
    for p, lp in zip(owner, all_loops):
        for i, v in enumerate(lp):
            other[(v, lp[(i + 1) % len(lp)])] = p
    # a vertex where the neighbouring patch changes along a loop is also a corner
    for lp in all_loops:
        m = len(lp)
        nb = [other.get((lp[(i + 1) % m], lp[i])) for i in range(m)]
        for i in range(m):
            if nb[i] != nb[i - 1]:
                corner.add(lp[i])
    # closed boundaries without corners: three evenly spaced corners
    for lp in all_loops:
        if not any(v in corner for v in lp):
            m = len(lp)
            corner.update(lp[(k * m) // 3] for k in range(3))
    chains, key2chain = [], {}
    patch_chains = []
    for cyc in cycles:
        seqs = []
        for lp in cyc:
            m = len(lp)
            s0 = next(i for i in range(m) if lp[i] in corner)
            lp = lp[s0:] + lp[:s0]
            cut = [i for i in range(m) if lp[i] in corner] + [m]
            seq = []
            for a, b in zip(cut[:-1], cut[1:]):
                vs = lp[a:b + 1] if b < m else lp[a:] + [lp[0]]
                key = tuple(vs)
                rkey = tuple(reversed(vs))
                if rkey in key2chain:
                    seq.append((key2chain[rkey], False))
                elif key in key2chain:
                    seq.append((key2chain[key], True))
                else:
                    key2chain[key] = len(chains)
                    chains.append(list(vs))
                    seq.append((len(chains) - 1, True))
            seqs.append(seq)
        patch_chains.append(seqs)
    return sorted(corner), chains, patch_chains, cycles


# ----------------------------------------------------------------------------- B-spline fitting
def _clamped_knots(a, b, spans, k):
    return np.concatenate([[a] * k, np.linspace(a, b, spans + 1), [b] * k])


def _occ_knots(t):
    """OCC form of a knot vector: distinct knots and their multiplicities."""
    u, m = np.unique(np.asarray(t, float), return_counts=True)
    return u.tolist(), m.tolist()


def _basis(x, t, k):
    from scipy.interpolate import BSpline
    return BSpline.design_matrix(np.clip(x, t[k], t[-k - 1]), t, k).toarray()


def _second_diff(m):
    D = np.zeros((max(m - 2, 0), m))
    for i in range(m - 2):
        D[i, i:i + 3] = (1.0, -2.0, 1.0)
    return D


def fit_curve(P, h, k=3, bend=0.1):
    """Clamped B-spline curve through the end points of the polyline ``P`` and close to its
    other points: least squares with about one span per ``h`` of length (at most one per two
    points) and a small bending penalty, which removes the zigzag of a polyline taken from a
    triangle mesh. Returns (control points, knot vector, degree)."""
    P = np.asarray(P, float)
    n = len(P)
    if n == 2:
        return P.copy(), np.array([0.0, 0.0, 1.0, 1.0]), 1
    s = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]
    s /= s[-1]
    L = float(np.linalg.norm(np.diff(P, axis=0), axis=1).sum())
    spans = int(np.clip(round(L / h), 1, max(1, (n - 1) // 2)))
    k = min(k, n - 1)
    t = _clamped_knots(0.0, 1.0, spans, k)
    B = _basis(s, t, k)
    m = B.shape[1]
    C = np.zeros((m, 3))
    C[0], C[-1] = P[0], P[-1]
    if m > 2:
        D = _second_diff(m) * bend
        A = np.vstack([B[:, 1:-1], D[:, 1:-1]])
        rhs = np.vstack([P - np.outer(B[:, 0], P[0]) - np.outer(B[:, -1], P[-1]),
                         -np.outer(D[:, 0], P[0]) - np.outer(D[:, -1], P[-1])])
        C[1:-1] = np.linalg.lstsq(A, rhs, rcond=None)[0]
    return C, t, k


def eval_curve(C, t, k, x):
    from scipy.interpolate import BSpline
    return BSpline(t, C, k)(np.clip(x, 0.0, 1.0))


# ----------------------------------------------------------------------------- OpenCASCADE solid
def solid_parts(V, F, comp):
    """Group the closed surface components (label per triangle) into solids: [(outer, [voids])].
    A component with negative enclosed volume is a void, assigned to the smallest outer
    component that contains it (generalised winding number)."""
    from .export import mesh_volume
    ids = np.unique(comp)
    vol = {c: mesh_volume(V, F[comp == c]) for c in ids}
    outer = sorted((c for c in ids if vol[c] > 0), key=lambda c: vol[c])
    parts = {c: [] for c in outer}
    for c in ids:
        if vol[c] > 0:
            continue
        q = V[F[comp == c][0, 0]]
        for o in outer:
            T = V[F[comp == o]] - q
            a, b, d = T[:, 0], T[:, 1], T[:, 2]
            la, lb, ld = (np.linalg.norm(t, axis=1) for t in (a, b, d))
            num = np.einsum("ij,ij->i", a, np.cross(b, d))
            den = la * lb * ld + np.einsum("ij,ij->i", a, b) * ld + np.einsum("ij,ij->i", b, d) * la \
                + np.einsum("ij,ij->i", d, a) * lb
            if abs(np.sum(2 * np.arctan2(num, den)) / (4 * np.pi)) > 0.5:
                parts[o].append(c)
                break
    return [(o, parts[o]) for o in outer]


def _planar(P, tol):
    c = P.mean(axis=0)
    _, s, vt = np.linalg.svd(P - c, full_matrices=False)
    return s[-1] / np.sqrt(len(P)) < tol, vt[-1], c


def _fps_points(P, k, first=0):
    """Indices of k points of P chosen by farthest-point sampling."""
    k = min(k, len(P))
    if k <= 0:
        return np.zeros(0, int)
    sel = [first]
    d = np.linalg.norm(P - P[first], axis=1)
    for _ in range(k - 1):
        j = int(np.argmax(d))
        if d[j] <= 0:
            break
        sel.append(j)
        d = np.minimum(d, np.linalg.norm(P - P[j], axis=1))
    return np.array(sel, int)


def _constraint_points(V, F, idx, loop, inner, n, rng):
    """Interior constraint points of a filling surface: half of them on the ring of vertices
    next to the patch boundary (they fix the direction in which the face leaves its boundary
    curves, which matters where it meets another face at an acute angle), the rest spread
    over the patch by farthest-point sampling."""
    if len(inner) <= n:
        return inner
    lp = np.asarray(loop)
    tri = F[idx]
    touch = np.isin(tri, lp).any(axis=1)
    ring = np.setdiff1d(np.unique(tri[touch]), lp)
    ring = np.intersect1d(ring, inner)
    k1 = min(len(ring), n // 2)
    a = ring[_fps_points(V[ring], k1)] if k1 else np.zeros(0, int)
    rest = np.setdiff1d(inner, a)
    b = rest[_fps_points(V[rest], n - len(a), first=int(rng.integers(len(rest))))] if len(rest) else rest
    return np.concatenate([a, b])


def _frame(normal):
    nm = np.asarray(normal, float) / np.linalg.norm(normal)
    a = np.eye(3)[int(np.argmin(np.abs(nm)))]
    e1 = np.cross(nm, a)
    e1 /= np.linalg.norm(e1)
    return e1, np.cross(nm, e1), nm


def _simple_polygon(Q) -> bool:
    """True if the closed 2D polyline Q (last point not repeated) does not cross itself."""
    A, B = Q, np.roll(Q, -1, axis=0)
    m = len(Q)

    def orient(p, q, r):
        return (q[:, 0] - p[:, 0]) * (r[:, 1] - p[:, 1]) - (q[:, 1] - p[:, 1]) * (r[:, 0] - p[:, 0])

    i, j = np.triu_indices(m, k=2)
    keep = ~((i == 0) & (j == m - 1))
    i, j = i[keep], j[keep]
    o1, o2 = orient(A[i], B[i], A[j]), orient(A[i], B[i], B[j])
    o3, o4 = orient(A[j], B[j], A[i]), orient(A[j], B[j], B[i])
    return not np.any((o1 * o2 < 0) & (o3 * o4 < 0))


def fit_height_surface(uvP, wP, uvQ, wQ, h, w_curve=100.0, bend=0.1):
    """Bicubic B-spline height field w(u, v) over the bounding box of the parameters, about one
    span per ``h``: least squares to the data (uvP, wP) and, with weight ``w_curve``, to the
    boundary-curve samples (uvQ, wQ), with a small bending penalty that also fixes the
    control points away from the data. Returns (heights of the control net in u-fastest
    order (mv, mu), Greville points gu, gv, knots tu, tv)."""
    uv = np.vstack([uvP, uvQ])
    lo, hi = uv.min(axis=0), uv.max(axis=0)
    pad = 0.02 * float((hi - lo).max()) + 1e-3 * h
    lo, hi = lo - pad, hi + pad
    su, sv = (int(np.clip(np.ceil((hi[i] - lo[i]) / h), 1, 60)) for i in (0, 1))
    tu, tv = _clamped_knots(lo[0], hi[0], su, 3), _clamped_knots(lo[1], hi[1], sv, 3)
    from scipy import sparse
    from scipy.interpolate import BSpline
    from scipy.sparse.linalg import spsolve
    Bu = BSpline.design_matrix(np.clip(uv[:, 0], tu[3], tu[-4]), tu, 3).tocsr()
    Bv = BSpline.design_matrix(np.clip(uv[:, 1], tv[3], tv[-4]), tv, 3).tocsr()
    mu, mv = Bu.shape[1], Bv.shape[1]
    # row-wise tensor product: A[p, j * mu + i] = Bv[p, j] Bu[p, i] (sparse: 16 entries a row)
    A = sparse.csr_matrix((sparse.kron(Bv, np.ones((1, mu))).multiply(sparse.kron(np.ones((1, mv)), Bu))))
    wt = np.r_[np.ones(len(uvP)), np.full(len(uvQ), w_curve)]
    Du, Dv = sparse.csr_matrix(_second_diff(mu)), sparse.csr_matrix(_second_diff(mv))
    R = sparse.vstack([sparse.kron(sparse.eye(mv), Du), sparse.kron(Dv, sparse.eye(mu))]) * bend
    M = sparse.vstack([sparse.diags(wt) @ A, R]).tocsr()
    rhs = np.r_[np.r_[wP, wQ] * wt, np.zeros(R.shape[0])]
    # normal equations (the bending rows make them positive definite)
    W = np.asarray(spsolve((M.T @ M).tocsc(), M.T @ rhs)).reshape(mv, mu)
    gu = np.array([tu[i + 1:i + 4].mean() for i in range(mu)])
    gv = np.array([tv[j + 1:j + 4].mean() for j in range(mv)])
    return W, gu, gv, tu, tv


def snap_to_curves(V, F, chains, cfit, planar_tri, rings: int = 3):
    """Move the chain vertices onto their fitted curves (closest curve point) and the vertices
    up to ``rings`` edges away by a harmonic blend of those moves, so that the triangle
    surface next to a patch boundary meets the smooth boundary curve. Vertices of planar
    triangles move only within their plane."""
    import scipy.sparse as sp
    from scipy.sparse.linalg import spsolve
    from scipy.spatial import cKDTree
    V = np.asarray(V, float)
    nv = len(V)
    disp = np.zeros_like(V)
    fixed = np.zeros(nv, bool)
    for ch, (C, t, k) in zip(chains, cfit):
        fixed[ch] = True
        if len(ch) < 3:
            continue
        q = eval_curve(C, t, k, np.linspace(0.0, 1.0, 40 * len(ch)))
        j = cKDTree(q).query(V[ch[1:-1]])[1]
        disp[ch[1:-1]] = q[j] - V[ch[1:-1]]
    E = np.unique(np.sort(np.vstack([F[:, [0, 1]], F[:, [1, 2]], F[:, [2, 0]]]), axis=1), axis=0)
    A = sp.csr_matrix((np.ones(2 * len(E)), (np.r_[E[:, 0], E[:, 1]], np.r_[E[:, 1], E[:, 0]])), shape=(nv, nv))
    near = fixed.copy()
    for _ in range(rings):
        near |= (A @ near.astype(float)) > 0
    free = np.flatnonzero(near & ~fixed)
    if len(free):
        # Dirichlet: chain vertices (their move) and the vertices beyond the band (no move)
        L = sp.diags(np.asarray(A.sum(axis=1)).ravel()) - A
        Lff = L[free][:, free].tocsc()
        rhs = -(L[free][:, fixed] @ disp[fixed])
        disp[free] = np.column_stack([spsolve(Lff, rhs[:, c]) for c in range(3)])
    if planar_tri is not None and np.any(planar_tri):
        n = np.cross(V[F[:, 1]] - V[F[:, 0]], V[F[:, 2]] - V[F[:, 0]])
        n /= np.maximum(np.linalg.norm(n, axis=1), 1e-300)[:, None]
        for k in range(3):
            vk = F[planar_tri, k]
            nk = n[planar_tri]
            disp[vk] -= np.einsum("ij,ij->i", disp[vk], nk)[:, None] * nk
    return V + disp


def _fit_face(V, F, idx, seq, chains, cfit, h, normals, areas, rings=1, bend=0.1, w_curve=100.0):
    """Fitted B-spline face of the patch ``idx`` (triangles) bounded by the chains ``seq``
    [(chain, forward?)] with their fitted curves ``cfit``: a height field over the mean plane
    of the patch, the parameters being the projection on that plane (so curve samples and
    vertices get consistent parameters). Returns (control points in u-fastest order, number
    in u, knots u, knots v, boundary samples of each chain in the parameter plane, in loop
    direction), or None when the patch does not project one-to-one on its mean plane."""
    nm = (normals[idx] * areas[idx, None]).sum(axis=0)
    nm /= max(np.linalg.norm(nm), 1e-300)
    steep = float(np.min(normals[idx] @ nm))
    if steep < 0.15:
        return None
    e1, e2, nm = _frame(nm)
    c = V[np.unique(F[idx])].mean(axis=0)
    proj = np.array([e1, e2]).T

    Q, quv = [], []
    for ch_i, fwd in seq:
        C, t, k = cfit[ch_i]
        length = float(np.linalg.norm(np.diff(V[chains[ch_i]], axis=0), axis=1).sum())
        q = eval_curve(C, t, k, np.linspace(0.0, 1.0, max(2 if k == 1 else 3, int(np.ceil(4 * length / h)) + 1)))
        q = q if fwd else q[::-1]
        Q.append(q)
        quv.append((q - c) @ proj)
    loopQ = np.vstack([q[:-1] for q in Q])
    if not _simple_polygon((loopQ - c) @ proj):
        return None
    loop = [v for ch_i, fwd in seq for v in (chains[ch_i] if fwd else chains[ch_i][::-1])[:-1]]
    T = F[idx]
    near = np.asarray(loop)
    for _ in range(rings):
        near = np.unique(T[np.isin(T, near).any(axis=1)])
    inner = np.setdiff1d(np.unique(T), near)
    P = V[inner]
    W, gu, gv, tu, tv = fit_height_surface((P - c) @ proj, (P - c) @ nm, (loopQ - c) @ proj, (loopQ - c) @ nm,
                                           h * max(steep, 0.25), w_curve=w_curve, bend=bend)
    GU, GV = np.meshgrid(gu, gv)
    ctrl = c + GU.ravel()[:, None] * e1 + GV.ravel()[:, None] * e2 + W.ravel()[:, None] * nm
    return ctrl, len(gu), tu, tv, quv


class _Rebuild(Exception):
    """Build the faces again: with fillings for the patches ``fill``, and (``careful``) with every
    fitted face checked as soon as it is made."""

    def __init__(self, fill=(), careful=False):
        super().__init__("rebuild")
        self.fill, self.careful = set(fill), careful


def build_solid(V, F, labels, opts: SmoothOptions | None = None, assemble: bool = True, normals=None,
                flip: bool = False) -> dict:
    """Build the smooth solid in the active Gmsh session (OCC kernel); see :func:`_build_solid`.
    The fitted faces are checked once all faces are made (binding a face to the model takes
    time that grows with the model); when one fails, the model is built again with a filling
    for that patch, or with each fitted face checked at once."""
    from ._gmsh import gmsh
    fill, careful = set(), False
    for _ in range(4):
        try:
            return _build_solid(V, F, labels, opts, assemble, normals, flip, fill, careful)
        except _Rebuild as e:
            gmsh.clear()
            fill |= e.fill
            careful = careful or e.careful
    return _build_solid(V, F, labels, opts, assemble, normals, flip, fill, True)



def _uv_wire(occ, seq, quv, chains):
    """The boundary of a fitted patch as a wire in its (u, v) parameter plane (z = 0)."""
    cpt = {}

    def p2(v, q):
        if v not in cpt:
            cpt[v] = occ.addPoint(q[0], q[1], 0.0)
        return cpt[v]

    c2 = []
    for (ci, fwd), q in zip(seq, quv):
        ch = chains[ci] if fwd else chains[ci][::-1]
        ends = (p2(ch[0], q[0]), p2(ch[-1], q[-1]))
        mid = [occ.addPoint(x, y, 0.0) for x, y in q[1:-1]]
        c2.append(occ.addLine(*ends) if not mid else occ.addSpline([ends[0], *mid, ends[1]]))
    return occ.addWire(c2)

def _build_solid(V, F, labels, opts: SmoothOptions | None = None, assemble: bool = True, normals=None,
                 flip: bool = False, fill=frozenset(), careful: bool = True) -> dict:
    """Build the smooth solid in the active Gmsh session (OCC kernel). Returns the volume tag,
    the number of faces and the patch statistics. ``flip``: build every face with the opposite
    orientation (sewing orients the shell after one of the faces; when the solid comes out
    inside out, building again flipped turns it round)."""
    from ._gmsh import gmsh
    opts = opts or SmoothOptions()
    occ = gmsh.model.occ
    V = np.asarray(V, float)
    corners, chains, patch_chains, loops = boundary_graph(V, F, labels)
    L = np.linalg.norm(V[F[:, 1]] - V[F[:, 0]], axis=1)
    h_mesh = float(np.mean(L))
    h = opts.scale or h_mesh
    stride = opts.stride or 3
    fit = opts.faces == "fit"
    # fitted mode: every chain becomes one smooth B-spline (least squares, through its corners)
    cfit = [fit_curve(V[ch], h) for ch in chains] if fit else None

    def curve(c, point):
        ch = chains[c]
        if fit:
            C, t, k = cfit[c]
            if k == 1:
                return occ.addLine(point(ch[0]), point(ch[-1]))
            pts = [point(ch[0])] + [occ.addPoint(*q) for q in C[1:-1]] + [point(ch[-1])]
            kn, mu = _occ_knots(t)
            return occ.addBSpline(pts, degree=k, knots=kn, multiplicities=mu)
        n = len(ch) - 1
        if n <= 1:
            return occ.addLine(point(ch[0]), point(ch[-1]))
        k = max(1, min(stride, n // 2))
        sel = list(range(0, n, k))
        if n - sel[-1] < max(1, k // 2) and len(sel) > 1:
            sel = sel[:-1]
        pts = [point(ch[0])] + [occ.addPoint(*V[ch[i]]) for i in sel[1:]] + [point(ch[-1])]
        return occ.addLine(*pts) if len(pts) == 2 else occ.addSpline(pts)

    faces = []
    deferred = []                   # (patch, fitted face, patch area): checked after the loop
    nplane = nfit = 0
    tn, ta, _ = _geometry(V, F)
    if normals is not None:                 # normals of the surface before snapping to the curves
        tn = normals
    rng = np.random.default_rng(0)
    for p, seqs in enumerate(patch_chains):
        seq = seqs[0]
        # every face gets its own copy of its boundary curves: a filling surface adjusts the
        # tolerance of the edges it is built on, and OCC can crash when a later filling reuses
        # them. The copies coincide, and sewing joins the faces afterwards.
        ptag = {}

        def point(v):
            if v not in ptag:
                ptag[v] = occ.addPoint(*V[v])
            return ptag[v]

        if flip:
            seqs = [[(c, not fwd) for c, fwd in reversed(sq)] for sq in seqs]
        wires = [occ.addCurveLoop([curve(c, point) * (1 if fwd else -1) for c, fwd in sq]) for sq in seqs]
        loop = wires[0]
        idx = np.flatnonzero(labels == p)
        verts = np.unique(F[idx])
        inner = np.setdiff1d(verts, loops[p][0])
        flat, _, _ = _planar(V[verts], 1e-3 * h_mesh)
        if len(seqs) > 1 and not flat:
            raise FillError(p, f"patch {p} has holes but is not flat")
        if flat:
            try:
                faces.append(occ.addPlaneSurface(wires))      # outer loop first, then the holes
                nplane += 1
                continue
            except Exception as e:                     # noqa: BLE001 - fall back to a filling
                if len(seqs) > 1:
                    raise FillError(p, f"could not build the plane face of patch {p} ({e})") from e
        if fit and p not in fill:
            r = _fit_face(V, F, idx, seq, chains, cfit, h, tn, ta, rings=opts.fit_rings, bend=opts.fit_bend,
                          w_curve=opts.fit_weight)
            if r is not None:
                ctrl, mu, tu, tv, quv = r
                try:
                    if flip:                   # swap u and v: the opposite normal
                        nv = len(ctrl) // mu
                        ctrl = ctrl.reshape(nv, mu, 3).transpose(1, 0, 2).reshape(-1, 3)
                        mu, tu, tv = nv, tv, tu
                        quv = [q[:, ::-1] for q in quv]
                    ku, mlu = _occ_knots(tu)
                    kv, mlv = _occ_knots(tv)
                    pts = [occ.addPoint(*q) for q in ctrl]
                    tag = None
                    # trimmed by the 3D curves, or by their (u, v) images: Gmsh 5 rejects every
                    # 3D wire, so a face that cannot be trimmed in 3D is trimmed in (u, v)
                    for trim in dict.fromkeys((opts.trim, "2d")):
                        try:
                            tag = occ.addBSplineSurface(pts, mu, degreeU=3, degreeV=3, knotsU=ku, knotsV=kv,
                                                        multiplicitiesU=mlu, multiplicitiesV=mlv,
                                                        wireTags=[_uv_wire(occ, seq, quv, chains) if trim == "2d"
                                                                  else loop], wire3D=trim == "3d")
                            break
                        except Exception:              # noqa: BLE001 - try the next trimming
                            if trim == "2d":
                                raise
                    if careful:
                        try:
                            # OCC trims the surface by the curves only when the face is bound to
                            # the model: if it cannot, or if the trimmed face does not have the
                            # area of the patch (trimmed on the wrong side), use a filling
                            occ.synchronize()
                            ratio = abs(occ.getMass(2, tag)) / max(float(ta[idx].sum()), 1e-300)
                            if not 0.5 < ratio < 2.0:
                                raise RuntimeError(f"trimmed face area {ratio:.2f} x the patch area")
                        except Exception:              # noqa: BLE001
                            occ.remove([(2, tag)])
                            occ.synchronize()
                            raise
                    else:
                        deferred.append((p, tag, float(ta[idx].sum())))
                    faces.append(tag)
                    nfit += 1
                    continue
                except Exception:                      # noqa: BLE001 - fall back to a filling
                    pass
        inner = _constraint_points(V, F, idx, loops[p][0], inner, opts.interior_points, rng)
        pts = [occ.addPoint(*V[v]) for v in inner]
        try:
            faces.append(occ.addSurfaceFilling(loop, pointTags=pts, degree=opts.degree,
                                               numPointsOnCurves=opts.curve_points, maxDegree=opts.max_degree,
                                               maxSegments=opts.max_segments, tol3d=opts.tol3d_rel * h,
                                               numIter=opts.num_iter, anisotropic=opts.anisotropic))
        except Exception as e:                       # noqa: BLE001 - the caller merges the patch
            raise FillError(p, f"could not build the face of patch {p} ({e})") from e
    try:
        occ.synchronize()
    except Exception:                                # noqa: BLE001 - a fitted face could not be trimmed
        if careful or not deferred:
            raise
        raise _Rebuild(careful=True) from None
    bad = [p for p, tag, area in deferred if not 0.5 < abs(occ.getMass(2, tag)) / max(area, 1e-300) < 2.0]
    if bad:
        raise _Rebuild(fill=bad)
    if not assemble:
        return {"volume_tag": [], "faces": faces, "n_faces": len(faces), "n_planar": nplane, "n_fitted": nfit,
                "n_curves": len(chains), "n_corners": len(corners)}
    # one closed shell and one solid per connected piece of the surface (a design can have
    # several separate parts)
    from .export import _components
    occ.synchronize()
    comp = _components(F, len(V))[F[:, 0]]
    patch_comp = np.array([comp[np.flatnonzero(labels == p)[0]] for p in range(len(faces))])
    parts = solid_parts(V, F, comp)
    vols = []
    # the filling faces match their boundary curves only to within tol3d: sew them with a
    # tolerance of that order (Gmsh's sewing uses Geometry.Tolerance)
    tol0 = gmsh.option.getNumber("Geometry.Tolerance")
    gmsh.option.setNumber("Geometry.Tolerance", opts.sew_rel * h)
    try:
        if fit:
            # fitted faces: sew the whole model (OCC's sewing of the surface loops leaves the
            # fitted faces apart), then find each face again (sewing renumbers them) by its
            # centre of mass
            from scipy.spatial import cKDTree
            def centre_of(f):           # bounding-box centre: also for faces of reversed orientation
                b = occ.getBoundingBox(2, f)
                return 0.5 * (np.array(b[:3]) + np.array(b[3:]))
            centre = np.array([centre_of(f) for f in faces])
            occ.healShapes([], tolerance=opts.sew_rel * h, fixDegenerated=False, fixSmallEdges=False,
                           fixSmallFaces=False, sewFaces=True, makeSolids=False)
            occ.synchronize()
            new = [t for _, t in gmsh.model.getEntities(2)]
            if len(new) != len(faces):
                raise RuntimeError(f"sewing the fitted faces changed their number ({len(faces)} -> {len(new)})")
            cn = np.array([centre_of(f) for f in new])
            d, j = cKDTree(cn).query(centre)
            if len(set(j.tolist())) != len(faces) or d.max() > opts.sew_rel * h * 10:
                raise RuntimeError(f"could not match the sewn faces ({len(set(j.tolist()))} of {len(faces)}, "
                                   f"distance {d.max():.3g})")
            faces = [new[k] for k in j]
        for outer, voids in parts:
            loops = [occ.addSurfaceLoop([faces[p] for p in np.flatnonzero(patch_comp == c)], sewing=not fit)
                     for c in [outer] + voids]
            vols.append(occ.addVolume(loops))
        occ.synchronize()
    finally:
        gmsh.option.setNumber("Geometry.Tolerance", tol0)
    vol = vols
    return {"volume_tag": vol, "faces": faces, "n_faces": len(faces), "n_planar": nplane, "n_fitted": nfit,
            "n_curves": len(chains), "n_corners": len(corners)}


def _deviation(V, F, labels, faces, n_sample: int = 400, h: float | None = None) -> dict:
    """Distance of sampled surface vertices to the smooth face of their patch, in units of the
    mean edge length."""
    from ._gmsh import gmsh
    h = h or float(np.mean(np.linalg.norm(V[F[:, 1]] - V[F[:, 0]], axis=1)))
    vt = {}
    for t, f in enumerate(F):
        for v in f:
            vt.setdefault(int(v), set()).add(int(labels[t]))
    sample = np.random.default_rng(1).choice(len(V), min(len(V), n_sample), replace=False)
    dev = []
    for v in sample:
        best = np.inf
        for p in vt[int(v)]:
            q = gmsh.model.getClosestPoint(2, faces[p], V[v])[0]
            best = min(best, float(np.linalg.norm(np.asarray(q) - V[v])))
        dev.append(best)
    return {"deviation_max": float(np.max(dev) / h), "deviation_mean": float(np.mean(dev) / h)}


def _remove_free(vols):
    """Remove the entities that bound no volume: the unsewn copies of the faces and the
    constraint points of the filling surfaces."""
    from ._gmsh import gmsh
    occ = gmsh.model.occ
    used = set()
    front = [(d, abs(t)) for d, t in gmsh.model.getBoundary(vols, combined=False, oriented=False)]
    while front:
        used |= set(front)
        nxt = [(d, abs(t)) for d, t in gmsh.model.getBoundary(front, combined=False, oriented=False)]
        front = [e for e in set(nxt) if e not in used and e[0] >= 0]
    for dim in (2, 1, 0):
        free = [e for e in gmsh.model.getEntities(dim) if e not in used]
        if free:
            occ.remove(free)
    occ.synchronize()


def smooth_step(path: str, V, F, opts: SmoothOptions | None = None, check: bool = True,
                boundary=None, planar=None) -> dict:
    """Write the closed triangle surface (V, F) as a STEP solid with smooth faces (in this
    process). ``boundary`` flags the vertices on the design-domain boundary. Raises
    RuntimeError if the solid fails a check (the caller writes a faceted STEP instead)."""
    from ._gmsh import gmsh

    from .export import _components, _quiet, mesh_volume
    from .mesh import gmsh_session
    opts = opts or SmoothOptions()
    V, F = np.asarray(V, float), np.asarray(F, int)
    seg = _Segmenter(V, F, opts, boundary, planar)
    labels = seg.run()
    Vb, normals = V, None
    if opts.faces == "fit":
        # the faces are fitted to the surface after its patch boundaries are moved onto the
        # smooth boundary curves (the checks below still compare with the original surface)
        _, chains, _, _ = boundary_graph(V, F, labels)
        h = opts.scale or float(np.mean(np.linalg.norm(V[F[:, 1]] - V[F[:, 0]], axis=1)))
        Vb = snap_to_curves(V, F, chains, [fit_curve(V[ch], h) for ch in chains], seg.tb)
        normals = _geometry(V, F)[0]
    ref = abs(mesh_volume(V, F))
    n_parts = len(solid_parts(V, F, _components(F, len(V))[F[:, 0]]))
    merged = 0
    with gmsh_session(), _quiet():
        while True:            # a face OpenCASCADE cannot fill: merge its patch into a neighbour
            try:
                info = build_solid(Vb, F, labels, opts, normals=normals)
                break
            except FillError as e:
                new = seg.merge(labels, e.patch) if merged < opts.max_merges else None
                if new is None and merged < opts.max_merges:
                    new = seg.merge(labels, e.patch, turn=False)
                if new is None:
                    raise
                labels = np.unique(new, return_inverse=True)[1].ravel()
                merged += 1
                gmsh.clear()
        info["n_merged"] = merged
        vols = gmsh.model.getEntities(3)
        if len(vols) != n_parts:
            raise RuntimeError(f"the smooth faces do not form closed solids ({len(vols)} volumes for "
                               f"{n_parts} parts)")
        if any(gmsh.model.occ.getMass(3, t) < 0 for _, t in vols):
            # the shell was sewn inside out (negative volume): build it again with every face
            # turned round
            gmsh.clear()
            n_merged = info["n_merged"]
            info = build_solid(Vb, F, labels, opts, normals=normals, flip=True)
            info["n_merged"], info["reoriented"] = n_merged, True
            vols = gmsh.model.getEntities(3)
        vol = sum(gmsh.model.occ.getMass(3, t) for _, t in vols)
        info["volume"] = float(vol)
        info["volume_error"] = float(abs(vol - ref) / ref)
        if check and info["volume_error"] > opts.tol_volume:
            raise RuntimeError(f"smooth solid volume differs by {100 * info['volume_error']:.1f}% from the surface")
        if check:
            info.update(_deviation(V, F, labels, info["faces"], h=opts.scale))
            if info["deviation_max"] > opts.tol_deviation:
                raise RuntimeError(f"smooth faces deviate by up to {info['deviation_max']:.2f} edge lengths "
                                   "from the surface")
        _remove_free(vols)
        gmsh.write(path)
    if check:                       # the file as a CAD program reads it: closed solids, same volume
        with gmsh_session(), _quiet():
            gmsh.model.occ.importShapes(path)
            gmsh.model.occ.synchronize()
            vols = gmsh.model.getEntities(3)
            vol = sum(gmsh.model.occ.getMass(3, t) for _, t in vols)
        if len(vols) != n_parts or abs(vol - ref) > opts.tol_volume * ref:
            raise RuntimeError(f"the written STEP file reads back as {len(vols)} solids of volume {vol:.4g} "
                               f"({n_parts} parts of volume {ref:.4g} expected)")
    info["n_patches"] = int(labels.max() + 1)
    info["n_parts"] = n_parts
    for k in ("faces", "volume_tag"):
        info.pop(k, None)
    return info


def smooth_step_isolated(path: str, V, F, opts: SmoothOptions | None = None, boundary=None,
                         timeout: float = 300.0, sizes=(8.0, 6.0, 11.0), planar=None,
                         mesh_check=None) -> dict:
    """:func:`smooth_step` in a child process, with a time limit: a crash or stall of
    OpenCASCADE cannot take the caller down. A failed attempt is repeated with another patch
    size (``sizes`` x the length scale, unless ``opts.patch_size`` is set), which changes every
    patch boundary. ``mesh_check(path) -> dict`` (with "ok" and "error"), if given, is run on
    each written file; a file that fails it counts as a failed attempt. Raises RuntimeError
    when all attempts fail."""
    import json
    import os
    import subprocess
    import sys
    import tempfile
    import time
    from dataclasses import asdict, replace
    opts = opts or SmoothOptions()
    V, F = np.asarray(V, float), np.asarray(F, int)
    h = opts.scale or float(np.mean(np.linalg.norm(V[F[:, 1]] - V[F[:, 0]], axis=1)))
    tries = [opts] if opts.patch_size else [replace(opts, patch_size=k * h) for k in sizes]
    t_end = time.monotonic() + timeout
    errors = []
    with tempfile.TemporaryDirectory(prefix="adaptosop_step_") as tmp:
        data, out = os.path.join(tmp, "surface.npz"), os.path.join(tmp, "info.json")
        np.savez(data, V=V, F=F,
                 boundary=np.zeros(len(V), bool) if boundary is None else np.asarray(boundary, bool),
                 planar=np.zeros(0, bool) if planar is None else np.asarray(planar, bool))
        for i, o in enumerate(tries):
            left = t_end - time.monotonic()
            if left <= 1:
                errors.append("time limit reached")
                break
            with open(os.path.join(tmp, "opts.json"), "w") as f:
                json.dump(asdict(o), f)
            if os.path.exists(out):
                os.remove(out)
            cmd = [sys.executable, "-m", "adaptosop.export_smooth", data, os.path.abspath(path), tmp]
            try:
                r = subprocess.run(cmd, capture_output=True, text=True, timeout=left)
            except subprocess.TimeoutExpired:
                errors.append(f"did not finish within {timeout:.0f} s")
                break
            if not os.path.exists(out):
                tail = (r.stderr or "").strip().splitlines()[-1:] or [f"exit code {r.returncode}"]
                errors.append(f"OpenCASCADE stopped ({tail[0]})")
                continue
            with open(out) as f:
                info = json.load(f)
            if "error" in info:
                errors.append(info["error"].strip() or "OpenCASCADE exception")
                continue
            info["attempts"] = i + 1
            if mesh_check is not None:
                chk = mesh_check(path)
                info["mesh_check"] = chk
                if not chk.get("ok"):
                    errors.append(f"the smooth STEP could not be meshed again ({chk.get('error')})")
                    continue
            return info
    raise RuntimeError("smooth STEP export failed: " + "; ".join(dict.fromkeys(errors)))


def _main(argv) -> int:
    import json
    import os
    data, path, tmp = argv
    d = np.load(data)
    with open(os.path.join(tmp, "opts.json")) as f:
        opts = SmoothOptions(**json.load(f))
    try:
        planar = d["planar"] if len(d["planar"]) else None
        info = smooth_step(path, d["V"], d["F"], opts, boundary=d["boundary"], planar=planar)
    except Exception as e:                           # noqa: BLE001 - reported to the parent
        info = {"error": str(e)}
    with open(os.path.join(tmp, "info.json"), "w") as f:
        json.dump(info, f)
    return 0


if __name__ == "__main__":
    import sys
    raise SystemExit(_main(sys.argv[1:]))
