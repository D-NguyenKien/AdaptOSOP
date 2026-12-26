# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""A smooth density field for the export of very smooth 3D designs (``export.smooth_radius``).

The element densities rho_e (at the centroids c_e, with the volumes v_e) are blended by moving
least squares with a linear basis and the compactly supported Wendland C2 weight w (radius R):
at each point x, phi(x) = a, where (a, b) minimize

    sum_e w(|x - c_e| / R) v_e (a + b . (c_e - x) / R - rho_e)^2 .

phi is twice continuously differentiable and reproduces linear fields exactly, also at the
boundary of the design domain, where the kernel sees elements on one side only: a plain kernel
average (Shepard) lowers the density there, and a design that touches a support or a loaded face
would pull away from it. The design surface is the level set phi = iso: the iso-surface
extracted on the mesh is moved onto it by Newton steps along the gradient, so the exported
surface follows a smooth implicit surface instead of the piecewise-linear interpolation of the
nodal densities. Details smaller than about R are blended away; R is given in element sizes.
"""
from __future__ import annotations

import numpy as np


def _wendland(q):
    """Wendland C2 kernel and its derivative, for 0 <= q <= 1."""
    w = (1 - q) ** 4 * (4 * q + 1)
    dw = -20 * q * (1 - q) ** 3
    return w, dw


class SmoothDensity:
    """phi(x) of the module docstring for the element densities ``x`` of ``mesh``."""

    def __init__(self, mesh, x, radius: float, chunk: int = 10000):
        from scipy.spatial import cKDTree
        C = np.asarray(mesh.centroids(), float)
        f = np.asarray(x, float)
        v = np.asarray(mesh.measures(), float)
        self.R = float(radius)
        self.dim = C.shape[1]
        self.c0 = C.mean(axis=0)
        c = (C - self.c0) / self.R                     # centred, in units of R
        d = self.dim
        iu = np.triu_indices(d)
        self.iu = iu
        # per element: v (1, c, c c^T (upper), f, f c): the moments of the weighted least squares
        # problem are sparse kernel sums of these columns
        self.D = np.c_[np.ones(len(c)), c, (c[:, :, None] * c[:, None, :])[:, iu[0], iu[1]],
                       f, f[:, None] * c] * v[:, None]
        self.vmean = float(v.mean())
        self.tree = cKDTree(C)
        self.chunk = chunk

    def __call__(self, Q, grad: bool = False):
        """phi at the points Q (n, dim), and if ``grad`` its gradient (n, dim): the slope of the
        local linear fit (the diffuse derivative, exact for linear fields; it differs from the
        derivative of phi by terms of the order of R times the curvature). Points with no element
        within the radius get phi = 0 and a zero gradient."""
        from scipy import sparse
        from scipy.spatial import cKDTree
        d, R = self.dim, self.R
        Q = np.atleast_2d(np.asarray(Q, float))[:, :d]
        phi = np.zeros(len(Q))
        g = np.zeros_like(Q) if grad else None
        n2 = len(self.iu[0])
        for s in range(0, len(Q), self.chunk):
            q = Q[s:s + self.chunk]
            n = len(q)
            pr = cKDTree(q).sparse_distance_matrix(self.tree, R, output_type="ndarray")
            if len(pr) == 0:
                continue
            w, _ = _wendland(np.minimum(pr["v"] / R, 1.0))
            Wm = sparse.csr_matrix((w, (pr["i"].astype(np.int64), pr["j"].astype(np.int64))),
                                   shape=(n, len(self.D)))
            S = Wm @ self.D
            S0, S1 = S[:, 0], S[:, 1:1 + d]
            S2 = np.zeros((n, d, d))
            S2[:, self.iu[0], self.iu[1]] = S[:, 1 + d:1 + d + n2]
            S2[:, self.iu[1], self.iu[0]] = S[:, 1 + d:1 + d + n2]
            F0, F1 = S[:, 1 + d + n2], S[:, 2 + d + n2:]
            qt = (q - self.c0) / R
            # moments about the point itself (basis 1, (c - q) / R)
            M = np.empty((n, d + 1, d + 1))
            M[:, 0, 0] = S0
            M[:, 0, 1:] = M[:, 1:, 0] = S1 - qt * S0[:, None]
            M[:, 1:, 1:] = (S2 - qt[:, :, None] * S1[:, None, :] - S1[:, :, None] * qt[:, None, :]
                            + S0[:, None, None] * qt[:, :, None] * qt[:, None, :])
            rhs = np.c_[F0, F1 - qt * F0[:, None]]
            ok = S0 > 1e-12 * self.vmean
            if not ok.any():
                continue
            # a tiny ridge on the slope terms: points whose neighbours lie in a plane or a line
            M[ok, 1:, 1:] += 1e-12 * S0[ok, None, None] * np.eye(d)
            alpha = np.zeros((n, d + 1))
            alpha[ok] = np.linalg.solve(M[ok], rhs[ok][..., None])[..., 0]
            phi[s:s + n] = alpha[:, 0]
            if grad:
                g[s:s + n] = alpha[:, 1:] / R
        return (phi, g) if grad else phi


def boundary_constraints(V, F, planar, tol: float = 0.98):
    """For the vertices of the planar (domain-face) triangles: the directions they may move in.
    Returns (kind, A, level): kind 0 free, 1 in a plane (A = its normal), 2 along a line (A = its
    direction), 3 fixed (a corner of the domain); ``level``: vertices of the level set (those
    with a curved triangle; the others lie inside a domain face)."""
    n = np.cross(V[F[:, 1]] - V[F[:, 0]], V[F[:, 2]] - V[F[:, 0]])
    n /= np.maximum(np.linalg.norm(n, axis=1), 1e-300)[:, None]
    normals = [[] for _ in range(len(V))]
    for t in np.flatnonzero(planar):
        for v in F[t]:
            lst = normals[v]
            if not any(abs(float(np.dot(m, n[t]))) > tol for m in lst):
                lst.append(n[t])
    kind = np.zeros(len(V), int)
    A = np.zeros_like(V)
    for v, lst in enumerate(normals):
        if len(lst) == 1:
            kind[v], A[v] = 1, lst[0]
        elif len(lst) == 2:
            d = np.cross(lst[0], lst[1])
            kind[v], A[v] = 2, d / max(np.linalg.norm(d), 1e-300)
        elif len(lst) > 2:
            kind[v] = 3
    level = np.zeros(len(V), bool)
    level[np.unique(F[~np.asarray(planar, bool)])] = True
    return kind, A, level


def project(V, field, iso, kind, A, max_step, iters: int = 6, level=None):
    """Move the vertices ``level`` (all if None) onto phi = iso by Newton steps along the
    gradient, restricted to their plane or line on the domain boundary
    (``boundary_constraints``); each step is at most ``max_step`` long. Returns the moved
    vertices and the largest remaining |phi - iso|/|grad|."""
    V = V.copy()
    res = 0.0
    sel = np.arange(len(V)) if level is None else np.flatnonzero(level)
    Vall = V
    V, kind, A = V[sel], kind[sel], A[sel]
    for _ in range(iters):
        f, g0 = field(V, grad=True)
        g = g0.copy()
        m1 = kind == 1
        g[m1] -= np.einsum("ij,ij->i", g[m1], A[m1])[:, None] * A[m1]
        m2 = kind == 2
        g[m2] = np.einsum("ij,ij->i", g[m2], A[m2])[:, None] * A[m2]
        g[kind == 3] = 0.0
        gg = np.einsum("ij,ij->i", g, g)
        # a vertex whose allowed direction is nearly normal to the gradient stays where it is
        ok = (gg > 1e-24) & (gg > 0.09 * np.einsum("ij,ij->i", g0, g0))
        step = np.zeros_like(V)
        step[ok] = -((f[ok] - iso) / gg[ok])[:, None] * g[ok]
        L = np.linalg.norm(step, axis=1)
        big = L > max_step
        step[big] *= (max_step / L[big])[:, None]
        V += step
        res = float(np.max(np.abs(f[ok] - iso) / np.sqrt(gg[ok]))) if ok.any() else 0.0
    Vall[sel] = V
    return Vall, res


def relax(V, F, kind, A, passes: int = 1, lam: float = 0.5):
    """Tangential relaxation: every vertex moves towards the mean of its neighbours, without its
    component along the vertex normal (and within its plane or line on the domain boundary).
    Evens out the triangles without changing the shape; ``project`` puts them back on the
    surface."""
    n = len(V)
    E = np.concatenate([F[:, [0, 1]], F[:, [1, 2]], F[:, [2, 0]]])
    E = np.unique(np.sort(E, 1), axis=0)
    deg = np.bincount(E.ravel(), minlength=n).astype(float)
    for _ in range(passes):
        S = np.zeros_like(V)
        np.add.at(S, E[:, 0], V[E[:, 1]])
        np.add.at(S, E[:, 1], V[E[:, 0]])
        d = S / np.maximum(deg, 1)[:, None] - V
        fn = np.cross(V[F[:, 1]] - V[F[:, 0]], V[F[:, 2]] - V[F[:, 0]])
        vn = np.zeros_like(V)
        for k in range(3):
            np.add.at(vn, F[:, k], fn)
        vn /= np.maximum(np.linalg.norm(vn, axis=1), 1e-300)[:, None]
        free = kind == 0
        d[free] -= np.einsum("ij,ij->i", d[free], vn[free])[:, None] * vn[free]
        m1 = kind == 1
        d[m1] -= np.einsum("ij,ij->i", d[m1], A[m1])[:, None] * A[m1]
        m2 = kind == 2
        d[m2] = np.einsum("ij,ij->i", d[m2], A[m2])[:, None] * A[m2]
        d[kind == 3] = 0.0
        V = V + lam * d
    return V


class DomainFaces:
    """The planar faces of the design domain met by the surface (from its planar triangles; the
    triangles on curved domain faces are left out):
    keeps vertices from leaving the domain through them and finds the triangles that lie in
    them."""

    def __init__(self, V, F, planar, h, tol: float = 0.999):
        from scipy.spatial import cKDTree
        n = np.cross(V[F[:, 1]] - V[F[:, 0]], V[F[:, 2]] - V[F[:, 0]])
        n /= np.maximum(np.linalg.norm(n, axis=1), 1e-300)[:, None]
        c = V[F].mean(axis=1)
        area = 0.5 * np.linalg.norm(np.cross(V[F[:, 1]] - V[F[:, 0]], V[F[:, 2]] - V[F[:, 0]]), axis=1)
        self.h = h
        self.planes = []                    # (normal, offset, kd-tree of the face's triangle centres)
        left = list(np.flatnonzero(planar))
        while left:
            t = left[0]
            nt, dt = n[t], float(n[t] @ c[t])
            same = [s for s in left if n[s] @ nt > tol and abs(float(nt @ c[s]) - dt) < 1e-3 * h]
            if not same:
                same = [t]
            if self._flat_face(c[same], area[same], nt, h):
                self.planes.append((nt, dt, cKDTree(c[same])))
            sset = set(same)
            left = [s for s in left if s not in sset]

    @staticmethod
    def _flat_face(c, area, normal, h) -> bool:
        """A genuine plane of the domain: at least 3 edge lengths wide in both directions. On a
        curved domain face (a hole, a rounded edge) the triangles with one normal form strips
        one or two triangles wide: they are not planes, and the plane of a strip cuts through the
        domain beside it."""
        if area.sum() < 8.0 * h * h or len(c) < 4:
            return False
        q = c - c.mean(axis=0)
        q -= np.outer(q @ normal, normal)
        s = np.linalg.svd(q, compute_uv=False)
        if len(s) < 2:
            return False
        # extent across the plane in its narrower direction (uniform strip: 2 sqrt(3) sigma)
        return 2.0 * np.sqrt(3.0) * s[1] / np.sqrt(len(c)) >= 3.0 * h

    def clamp(self, V, movable):
        """Vertices ``movable`` that are outside a domain face (and near it) back onto it."""
        V = V.copy()
        idx = np.flatnonzero(movable)
        for nt, dt, tree in self.planes:
            out = V[idx] @ nt - dt > 0
            if not out.any():
                continue
            j = idx[out]
            near = tree.query(V[j], distance_upper_bound=2 * self.h)[0] < np.inf
            j = j[near]
            V[j] -= (V[j] @ nt - dt)[:, None] * nt
        return V

    def lying_in(self, V, F, planar):
        """Planar flags with the triangles that lie in a domain face added."""
        planar = np.asarray(planar, bool).copy()
        n = np.cross(V[F[:, 1]] - V[F[:, 0]], V[F[:, 2]] - V[F[:, 0]])
        n /= np.maximum(np.linalg.norm(n, axis=1), 1e-300)[:, None]
        for nt, dt, tree in self.planes:
            cand = ~planar & (n @ nt > 0.999)
            if not cand.any():
                continue
            on = (np.abs(V[F[cand]] @ nt - dt) < 1e-4 * self.h).all(axis=1)
            k = np.flatnonzero(cand)[on]
            near = tree.query(V[F[k]].mean(axis=1), distance_upper_bound=2 * self.h)[0] < np.inf
            planar[k[near]] = True
        return planar

