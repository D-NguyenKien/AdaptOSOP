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
    def __init__(self, V, F, opts: SmoothOptions, boundary=None):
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
        if boundary is not None:            # domain-boundary triangles are planar: exact normals
            tb = np.asarray(boundary, bool)[F].all(axis=1)
            sn[tb] = n[tb]
        else:
            tb = np.zeros(len(F), bool)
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
        self.h = float(np.mean(L))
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
            k = max(1, int(round(self.a[idx].sum() / self.size ** 2)))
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
        return np.unique(labels, return_inverse=True)[1].ravel()

    def merge(self, labels, p, turn: bool = True):
        """Labels with patch ``p`` merged into the neighbour (across a non-feature edge) with the
        longest common boundary for which the merged patch is valid; None if there is none."""
        la, lb = labels[self.et[:, 0]], labels[self.et[:, 1]]
        on = ((la == p) != (lb == p)) & ~self.feature
        if not on.any():
            return None
        nb = np.where(la[on] == p, lb[on], la[on])
        cand, cnt = np.unique(nb, return_counts=True)
        for q in cand[np.argsort(-cnt)]:
            new = labels.copy()
            new[labels == p] = q
            if self._ok(new, q, turn):
                return new
        return None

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
        if nv - len(ue) + len(idx) != 1:           # Euler characteristic of a disk
            return False
        bv = self.E[bnd].ravel()
        _, vc = np.unique(bv, return_counts=True)
        if np.any(vc != 2):                         # the boundary touches itself
            return False
        # one boundary loop: |boundary edges| == |boundary vertices| and connected
        if len(bnd) != len(np.unique(bv)):
            return False
        loops = _count_loops(self.E[bnd])
        return loops == 1 and len(inner) >= 0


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


def segment(V, F, opts: SmoothOptions | None = None, boundary=None) -> np.ndarray:
    """Patch label of every triangle (disk-shaped patches, see the module docstring).
    ``boundary``: vertices on the design-domain boundary (their triangles are planar faces)."""
    return _Segmenter(np.asarray(V, float), np.asarray(F, int), opts or SmoothOptions(), boundary).run()


# ----------------------------------------------------------------------------- boundaries
def _patch_loop(F, idx):
    """Ordered boundary vertex cycle of the disk patch ``idx`` (triangle orientation)."""
    half = {}
    for t in idx:
        f = F[t]
        for k in range(3):
            half[(int(f[k]), int(f[(k + 1) % 3]))] = True
    nxt = {}
    for (a, b) in half:
        if (b, a) not in half:
            nxt[a] = b
    start = min(nxt)
    loop, v = [start], nxt[start]
    while v != start:
        loop.append(v)
        v = nxt[v]
        if len(loop) > len(nxt):
            raise RuntimeError("boundary loop is not simple")
    return loop


def boundary_graph(V, F, labels):
    """Corners, chains (vertex lists between corners, shared by two patches) and, per patch, its
    boundary as a list of (chain index, forward?)."""
    npatch = labels.max() + 1
    loops = [_patch_loop(F, np.flatnonzero(labels == p)) for p in range(npatch)]
    vp = {}
    for p, lp in enumerate(loops):
        for v in lp:
            vp.setdefault(v, set()).add(p)
    corner = {v for v, ps in vp.items() if len(ps) >= 3}
    # the patch on the other side of each directed boundary edge
    other = {}
    for p, lp in enumerate(loops):
        for i, v in enumerate(lp):
            other[(v, lp[(i + 1) % len(lp)])] = p
    # a vertex where the neighbouring patch changes along a loop is also a corner
    for p, lp in enumerate(loops):
        m = len(lp)
        nb = [other.get((lp[(i + 1) % m], lp[i])) for i in range(m)]
        for i in range(m):
            if nb[i] != nb[i - 1]:
                corner.add(lp[i])
    # closed boundaries without corners: three evenly spaced corners
    for p, lp in enumerate(loops):
        if not any(v in corner for v in lp):
            m = len(lp)
            corner.update(lp[(k * m) // 3] for k in range(3))
    chains, key2chain = [], {}
    patch_chains = []
    for p, lp in enumerate(loops):
        m = len(lp)
        s = next(i for i in range(m) if lp[i] in corner)
        lp = lp[s:] + lp[:s]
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
        patch_chains.append(seq)
    return sorted(corner), chains, patch_chains, loops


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


def build_solid(V, F, labels, opts: SmoothOptions | None = None, assemble: bool = True) -> dict:
    """Build the smooth solid in the active Gmsh session (OCC kernel). Returns the volume tag,
    the number of faces and the patch statistics."""
    from ._gmsh import gmsh
    opts = opts or SmoothOptions()
    occ = gmsh.model.occ
    V = np.asarray(V, float)
    corners, chains, patch_chains, loops = boundary_graph(V, F, labels)
    L = np.linalg.norm(V[F[:, 1]] - V[F[:, 0]], axis=1)
    h = float(np.mean(L))
    stride = opts.stride or 3

    def curve(ch, point):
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
    nplane = 0
    rng = np.random.default_rng(0)
    for p, seq in enumerate(patch_chains):
        # every face gets its own copy of its boundary curves: a filling surface adjusts the
        # tolerance of the edges it is built on, and OCC can crash when a later filling reuses
        # them. The copies coincide, and sewing joins the faces afterwards.
        ptag = {}

        def point(v):
            if v not in ptag:
                ptag[v] = occ.addPoint(*V[v])
            return ptag[v]

        curves = [curve(chains[c], point) * (1 if fwd else -1) for c, fwd in seq]
        loop = occ.addCurveLoop(curves)
        idx = np.flatnonzero(labels == p)
        verts = np.unique(F[idx])
        inner = np.setdiff1d(verts, loops[p])
        flat, _, _ = _planar(V[verts], 1e-3 * h)
        if flat:
            try:
                faces.append(occ.addPlaneSurface([loop]))
                nplane += 1
                continue
            except Exception:                          # noqa: BLE001 - fall back to a filling
                pass
        if len(inner) > opts.interior_points:
            inner = rng.choice(inner, opts.interior_points, replace=False)
        pts = [occ.addPoint(*V[v]) for v in inner]
        try:
            faces.append(occ.addSurfaceFilling(loop, pointTags=pts, degree=opts.degree,
                                               numPointsOnCurves=opts.curve_points, maxDegree=opts.max_degree,
                                               maxSegments=opts.max_segments, tol3d=opts.tol3d_rel * h))
        except Exception as e:                       # noqa: BLE001 - the caller merges the patch
            raise FillError(p, f"could not build the face of patch {p} ({e})") from e
    occ.synchronize()
    if not assemble:
        return {"volume_tag": [], "faces": faces, "n_faces": len(faces), "n_planar": nplane,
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
        for outer, voids in parts:
            loops = [occ.addSurfaceLoop([faces[p] for p in np.flatnonzero(patch_comp == c)], sewing=True)
                     for c in [outer] + voids]
            vols.append(occ.addVolume(loops))
        occ.synchronize()
    finally:
        gmsh.option.setNumber("Geometry.Tolerance", tol0)
    vol = vols
    return {"volume_tag": vol, "faces": faces, "n_faces": len(faces), "n_planar": nplane,
            "n_curves": len(chains), "n_corners": len(corners)}


def _deviation(V, F, labels, faces, n_sample: int = 400) -> dict:
    """Distance of sampled surface vertices to the smooth face of their patch, in units of the
    mean edge length."""
    from ._gmsh import gmsh
    h = float(np.mean(np.linalg.norm(V[F[:, 1]] - V[F[:, 0]], axis=1)))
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
                boundary=None) -> dict:
    """Write the closed triangle surface (V, F) as a STEP solid with smooth faces (in this
    process). ``boundary`` flags the vertices on the design-domain boundary. Raises
    RuntimeError if the solid fails a check (the caller writes a faceted STEP instead)."""
    from ._gmsh import gmsh

    from .export import _components, _quiet, mesh_volume
    from .mesh import gmsh_session
    opts = opts or SmoothOptions()
    V, F = np.asarray(V, float), np.asarray(F, int)
    seg = _Segmenter(V, F, opts, boundary)
    labels = seg.run()
    ref = abs(mesh_volume(V, F))
    n_parts = len(solid_parts(V, F, _components(F, len(V))[F[:, 0]]))
    merged = 0
    with gmsh_session(), _quiet():
        while True:            # a face OpenCASCADE cannot fill: merge its patch into a neighbour
            try:
                info = build_solid(V, F, labels, opts)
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
        vol = sum(gmsh.model.occ.getMass(3, t) for _, t in vols)
        info["volume"] = float(vol)
        info["volume_error"] = float(abs(vol - ref) / ref)
        if check and info["volume_error"] > opts.tol_volume:
            raise RuntimeError(f"smooth solid volume differs by {100 * info['volume_error']:.1f}% from the surface")
        if check:
            info.update(_deviation(V, F, labels, info["faces"]))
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
                         timeout: float = 300.0, sizes=(8.0, 6.0, 11.0)) -> dict:
    """:func:`smooth_step` in a child process, with a time limit: a crash or stall of
    OpenCASCADE cannot take the caller down. A failed attempt is repeated with another patch
    size (``sizes`` x the mean edge length, unless ``opts.patch_size`` is set), which changes
    every patch boundary. Raises RuntimeError when all attempts fail."""
    import json
    import os
    import subprocess
    import sys
    import tempfile
    import time
    from dataclasses import asdict, replace
    opts = opts or SmoothOptions()
    V, F = np.asarray(V, float), np.asarray(F, int)
    h = float(np.mean(np.linalg.norm(V[F[:, 1]] - V[F[:, 0]], axis=1)))
    tries = [opts] if opts.patch_size else [replace(opts, patch_size=k * h) for k in sizes]
    t_end = time.monotonic() + timeout
    errors = []
    with tempfile.TemporaryDirectory(prefix="adaptosop_step_") as tmp:
        data, out = os.path.join(tmp, "surface.npz"), os.path.join(tmp, "info.json")
        np.savez(data, V=V, F=F, boundary=np.zeros(len(V), bool) if boundary is None else np.asarray(boundary, bool))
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
            if "error" not in info:
                info["attempts"] = i + 1
                return info
            errors.append(info["error"].strip() or "OpenCASCADE exception")
    raise RuntimeError("smooth STEP export failed: " + "; ".join(dict.fromkeys(errors)))


def _main(argv) -> int:
    import json
    import os
    data, path, tmp = argv
    d = np.load(data)
    with open(os.path.join(tmp, "opts.json")) as f:
        opts = SmoothOptions(**json.load(f))
    try:
        info = smooth_step(path, d["V"], d["F"], opts, boundary=d["boundary"])
    except Exception as e:                           # noqa: BLE001 - reported to the parent
        info = {"error": str(e)}
    with open(os.path.join(tmp, "info.json"), "w") as f:
        json.dump(info, f)
    return 0


if __name__ == "__main__":
    import sys
    raise SystemExit(_main(sys.argv[1:]))
