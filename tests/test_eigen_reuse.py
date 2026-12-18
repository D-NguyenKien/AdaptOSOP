# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Eigenvalue solves that reuse the factorization of a LinearSolver and start from the previous
modes give the same eigenpairs as the stand-alone solves."""
import numpy as np

from adaptosop import mesh as M
from adaptosop.fem.buckling import GeometricStiffness, buckling_eigen
from adaptosop.fem.linsolve import LinearSolver, pardiso_available
from adaptosop.fem.modal import MassAssembler, solve_eigen
from adaptosop.fem.solver import Assembler
from adaptosop.model import Material


def _column(h=2.5):
    m = M.generate({"type": "box", "L": 40.0, "H": 10.0, "W": 10.0}, h=h)     # column along x
    mat = Material(E=1000.0, nu=0.3, rho=1.0)
    asm = Assembler(m, mat)
    base = np.flatnonzero(np.isclose(m.nodes[:, 0], 0))
    fixed = (base[:, None] * 3 + np.arange(3)).ravel()
    top = np.flatnonzero(np.isclose(m.nodes[:, 0], 40))
    F = np.zeros(m.n_dofs)
    F[3 * top] = -1.0 / len(top)
    x = np.random.default_rng(0).uniform(0.5, 1.0, m.n_elements)
    return m, mat, asm, fixed, F, x


def test_buckling_eigen_with_solver_and_warm_start():
    m, mat, asm, fixed, F, x = _column()
    K = asm.K(x)
    s = LinearSolver("direct", nodes=m.nodes)
    u = s.solve(K, F, fixed)
    Kg = GeometricStiffness(m, mat, asm).K(u, x)
    lam0, modes0 = buckling_eigen(K, Kg, fixed, 3)
    lam1, modes1 = buckling_eigen(K, Kg, fixed, 3, solver=s, v0=modes0.sum(axis=1))
    assert np.allclose(lam1, lam0, rtol=1e-8)
    assert s.stats["setups"] == 1                       # no second factorization of K


def test_buckling_eigen_shift_invert():
    """The shift-invert buckling mode gives the plain iteration's load factors and modes, with
    SuperLU and (when installed) PARDISO factorizations of the shifted matrix."""
    m, mat, asm, fixed, F, x = _column()
    K = asm.K(x)
    u = LinearSolver("direct", nodes=m.nodes).solve(K, F, fixed)
    Kg = GeometricStiffness(m, mat, asm).K(u, x)
    lam0, modes0 = buckling_eigen(K, Kg, fixed, 3)
    for method in ("superlu", "pardiso") if pardiso_available() else ("superlu",):
        s = LinearSolver(method, nodes=m.nodes)
        s.solve(K, F, fixed)
        cache = {}
        for shift in (0.8 * lam0[0], 0.3 * lam0[0]):
            lam, modes = buckling_eigen(K, Kg, fixed, 3, solver=s, v0=modes0.sum(axis=1), shift=shift, cache=cache)
            assert np.allclose(lam, lam0, rtol=1e-10)
            for k in range(3):                          # same modes up to sign, phi^T K phi = 1
                c = abs(modes[:, k] @ K @ modes0[:, k])
                assert abs(c - 1) < 1e-8


def test_modal_eigen_with_solver_and_warm_start():
    m, mat, asm, fixed, F, x = _column()
    K, Mm = asm.K(x), MassAssembler(m, mat, asm).M(x)
    r0 = solve_eigen(K, Mm, fixed, 4)
    s = LinearSolver("direct", nodes=m.nodes)
    r1 = solve_eigen(K, Mm, fixed, 4, solver=s, v0=r0.modes.sum(axis=1))
    assert np.allclose(r1.eigenvalues, r0.eigenvalues, rtol=1e-8)
