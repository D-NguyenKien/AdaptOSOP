# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Smoother 3D design surfaces: crease smoothing and Loop subdivision of the exported triangle
surface (#20).

The iso-surface of a density field on a coarse mesh has facets of about one element; even
after Taubin smoothing it shows them, and the curves where it meets a face of the design domain
(the creases) zigzag across that face. :func:`refine_surface`

1. smooths the crease curves within the planes of their domain faces (Taubin, each vertex at
   most ``cap`` x its shortest edge from where it started, moves that flip a facet undone);
2. applies Loop subdivision with sharp creases (Hoppe et al. 1994): smooth edge points
   3/8 (a + b) + 1/8 (c + d), crease edge points at the midpoint, smooth vertices by Loop's
   rule, crease vertices 3/4 v + 1/8 (two crease neighbours), corners fixed. A planar domain
   face stays planar and every level halves the edge length;
3. restores the enclosed volume (subdivision shrinks convex parts slightly) by moving the
   vertices that are not on a domain face along their normals.
"""
from __future__ import annotations

import numpy as np


def _topology(F):
    """Unique edges, the edge of each triangle side (k: v[k] -> v[k+1]), the two triangles of
    each edge and the two vertices opposite each edge."""
    E = np.vstack([F[:, [0, 1]], F[:, [1, 2]], F[:, [2, 0]]])
    uniq, inv = np.unique(np.sort(E, axis=1), axis=0, return_inverse=True)
    inv = inv.ravel()
    if np.any(np.bincount(inv, minlength=len(uniq)) != 2):
        raise ValueError("the surface is not a closed 2-manifold")
    te = inv.reshape(3, -1).T
    nf = len(F)
    order = np.argsort(inv, kind="stable")
    et = np.tile(np.arange(nf), 3)[order].reshape(-1, 2)
    es = np.repeat(np.arange(3), nf)[order].reshape(-1, 2)
    opp = np.stack([F[et[:, 0], (es[:, 0] + 2) % 3], F[et[:, 1], (es[:, 1] + 2) % 3]], axis=1)
    return uniq, te, et, opp


def _normals(V, F):
    n = np.cross(V[F[:, 1]] - V[F[:, 0]], V[F[:, 2]] - V[F[:, 0]])
    return n / np.maximum(np.linalg.norm(n, axis=1), 1e-300)[:, None]


def classify(V, F, planar, angle: float = 30.0):
    """Crease edges (between a triangle on a domain face and one that is not, or between two
    domain faces at an angle) and vertex kinds: 0 smooth, 1 crease (two crease edges), 2 corner.
    ``planar``: per triangle, True if it lies on a face of the design domain."""
    E, te, et, opp = _topology(F)
    n = _normals(V, F)
    pa, pb = planar[et[:, 0]], planar[et[:, 1]]
    cosang = np.einsum("ij,ij->i", n[et[:, 0]], n[et[:, 1]])
    crease = (pa != pb) | (pa & pb & (cosang < np.cos(np.radians(angle))))
    cnt = np.bincount(E[crease].ravel(), minlength=len(V))
    kind = np.where(cnt == 0, 0, np.where(cnt == 2, 1, 2))
    return E, te, et, opp, crease, kind


def loop_subdivide(V, F, planar):
    """One level of Loop subdivision with sharp creases. Returns (V, F, planar) of the finer
    surface (four triangles per triangle, same orientation)."""
    E, te, et, opp, crease, kind = classify(V, F, planar)
    nv = len(V)
    a, b = E[:, 0], E[:, 1]
    ep = np.where(crease[:, None], 0.5 * (V[a] + V[b]),
                  0.375 * (V[a] + V[b]) + 0.125 * (V[opp[:, 0]] + V[opp[:, 1]]))
    deg = np.bincount(E.ravel(), minlength=nv).astype(float)
    s = np.zeros_like(V)
    np.add.at(s, a, V[b])
    np.add.at(s, b, V[a])
    beta = (0.625 - (0.375 + 0.25 * np.cos(2 * np.pi / np.maximum(deg, 3))) ** 2) / np.maximum(deg, 1)
    vs = (1 - deg * beta)[:, None] * V + beta[:, None] * s
    cs = np.zeros_like(V)
    ce = E[crease]
    np.add.at(cs, ce[:, 0], V[ce[:, 1]])
    np.add.at(cs, ce[:, 1], V[ce[:, 0]])
    vc = 0.75 * V + 0.125 * cs
    Vn = np.where((kind == 0)[:, None], vs, np.where((kind == 1)[:, None], vc, V))
    m = nv + te
    f0, f1, f2 = F[:, 0], F[:, 1], F[:, 2]
    m01, m12, m20 = m[:, 0], m[:, 1], m[:, 2]
    Fn = np.vstack([np.c_[f0, m01, m20], np.c_[f1, m12, m01], np.c_[f2, m20, m12], np.c_[m01, m12, m20]])
    return np.vstack([Vn, ep]), Fn, np.tile(planar, 4)


def smooth_creases(V, F, planar, passes: int = 40, cap: float = 1.5, angle: float = 30.0):
    """Taubin smoothing (lambda 0.5, mu -0.53) of the crease curves where the iso-surface meets
    a face of the design domain: each crease vertex moves within the plane of its domain face,
    at most ``cap`` x its shortest edge from where it started; moves that flip a facet are
    undone."""
    E, te, et, opp, crease, kind = classify(V, F, planar, angle)
    idx = np.flatnonzero(kind == 1)
    if len(idx) == 0 or passes <= 0:
        return V
    nb = [[] for _ in range(len(V))]
    for x, y in E[crease]:
        nb[x].append(y)
        nb[y].append(x)
    n = _normals(V, F)
    pn = np.zeros_like(V)                   # normal of the domain face of each crease vertex
    for k in range(3):
        np.add.at(pn, F[planar, k], n[planar])
    pn /= np.maximum(np.linalg.norm(pn, axis=1), 1e-300)[:, None]
    L = np.linalg.norm(V[E[:, 0]] - V[E[:, 1]], axis=1)
    emin = np.full(len(V), np.inf)
    np.minimum.at(emin, E[:, 0], L)
    np.minimum.at(emin, E[:, 1], L)
    A = np.array([nb[i] for i in idx])
    P = pn[idx]
    V0, V = V, V.copy()
    for _ in range(passes):
        for lam in (0.5, -0.53):
            d = lam * (0.5 * (V[A[:, 0]] + V[A[:, 1]]) - V[idx])
            d -= np.einsum("ij,ij->i", d, P)[:, None] * P
            tot = V[idx] + d - V0[idx]
            sc = np.minimum(1.0, cap * emin[idx] / np.maximum(np.linalg.norm(tot, axis=1), 1e-300))
            V[idx] = V0[idx] + tot * sc[:, None]
    n0 = np.cross(V0[F[:, 1]] - V0[F[:, 0]], V0[F[:, 2]] - V0[F[:, 0]])
    for _ in range(10):
        n1 = np.cross(V[F[:, 1]] - V[F[:, 0]], V[F[:, 2]] - V[F[:, 0]])
        bad = np.einsum("ij,ij->i", n0, n1) <= 0.05 * np.einsum("ij,ij->i", n0, n0)
        if not bad.any():
            break
        r = np.unique(F[bad])
        V[r] = V0[r]
    return V


def _volume(V, F):
    return float(np.einsum("ij,ij->i", V[F[:, 0]], np.cross(V[F[:, 1]], V[F[:, 2]])).sum() / 6.0)


def restore_volume(V, F, planar, target, iterations: int = 3):
    """Move the vertices that are not on a domain face along their (area weighted) normals by a
    common distance so that the enclosed volume is ``target``."""
    on_face = np.zeros(len(V), bool)
    on_face[F[planar].ravel()] = True
    V = V.copy()
    for _ in range(iterations):
        n = np.cross(V[F[:, 1]] - V[F[:, 0]], V[F[:, 2]] - V[F[:, 0]])
        vn = np.zeros_like(V)
        for k in range(3):
            np.add.at(vn, F[:, k], n)
        vn /= np.maximum(np.linalg.norm(vn, axis=1), 1e-300)[:, None]
        free = ~on_face
        area = 0.5 * np.linalg.norm(n[~planar], axis=1).sum()
        dv = target - _volume(V, F)
        if area <= 0 or abs(dv) <= 1e-6 * abs(target):
            break
        V[free] += (dv / area) * vn[free]
    return V


def refine_surface(V, F, planar, levels: int = 1, crease_passes: int = 40, crease_cap: float = 1.5):
    """Crease smoothing, ``levels`` x Loop subdivision and volume restoration of a closed,
    outward oriented triangle surface (see the module docstring). ``planar``: per triangle,
    True on a face of the design domain. Returns (V, F, planar)."""
    V, F, planar = np.asarray(V, float), np.asarray(F, int), np.asarray(planar, bool)
    target = _volume(V, F)
    V = smooth_creases(V, F, planar, passes=crease_passes, cap=crease_cap)
    for _ in range(levels):
        V, F, planar = loop_subdivide(V, F, planar)
    if levels > 0 or crease_passes > 0:
        V = restore_volume(V, F, planar, target)
    return V, F, planar
