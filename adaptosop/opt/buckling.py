# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Buckling load factors of a density design and their adjoint sensitivities.

Interpolation (Ferrari, Sigmund & Guest 2021): stiffness E_K = Emin + (1 - Emin) x^p, stress
(geometric stiffness) E_G = x^p. See adaptosop.fem.buckling for the eigenproblem and the
sensitivity formula. Used by the gradient-based topology optimizer (adaptosop.opt.gradient) as the
``buckling`` objective and constraint.
"""
from __future__ import annotations

import numpy as np

from ..fem.buckling import GeometricStiffness, buckling_eigen
from ..fem.linsolve import LinearSolver
from ..fem.post import element_quad
from ..fem.solver import Assembler, assemble_loads, dirichlet_dofs
from .topology import TopologyProblem


SHIFT = 0.8         # shift of the eigensolver: this factor times the lowest load factor of the last design


class BucklingModel:
    """Buckling load factors of the first load case of ``problem`` for physical densities xp."""

    def __init__(self, problem: TopologyProblem, penal: float = 3.0, Emin: float = 1e-9):
        mesh, mat = problem.mesh, problem.material
        self.penal, self.Emin = penal, Emin
        self.asm = Assembler(mesh, mat)
        self.geo = GeometricStiffness(mesh, mat, self.asm)
        lc = problem.loadcases[0]
        self.F = assemble_loads(mesh, lc, mat.thickness)
        self.fixed, self.values = dirichlet_dofs(mesh, lc.bcs)
        if np.any(self.values != 0):
            raise ValueError("buckling responses need homogeneous supports")
        self.nodes = mesh.nodes
        self.solver = LinearSolver(nodes=mesh.nodes)
        self._modes, self._lam1, self._cache = None, None, {}
        self.shift = True
        self.tol = 1e-10    # ARPACK tolerance (0: machine precision, for finite-difference checks)

    def evaluate(self, xp: np.ndarray, n_modes: int = 4, gradient: bool = True, K=None, u=None,
                 solver=None) -> dict:
        """Load factors (and gradients) at the physical densities xp. ``K``, ``u`` and ``solver``:
        the stiffness matrix of xp, the displacements of the first load case and the
        LinearSolver that has just factorized K (from the compliance analysis), so that K is
        not assembled and factorized a second time."""
        p, Emin = self.penal, self.Emin
        EK = Emin + (1 - Emin) * xp ** p
        dEK = p * (1 - Emin) * xp ** (p - 1)
        EG, dEG = xp ** p, p * xp ** (p - 1)
        a = self.asm
        if K is None or u is None:
            K = a.K(EK)
            solver = self.solver
            u = solver.solve(K, self.F, self.fixed, self.values, slot=0)
        solver = solver or self.solver
        Ks0 = self.geo.element_matrices(u)                          # unit-scale prestress of u
        Kg = self._assemble(Ks0 * EG[:, None, None])
        warm = self._modes is not None and len(self._modes) == len(u)
        # shift-invert from the second design on: the load factors change little per iteration
        shift = SHIFT * self._lam1 if (warm and self.shift and self._lam1) else None
        lam, modes = buckling_eigen(K, Kg, self.fixed, n_modes, solver=solver,
                                    v0=self._modes.sum(axis=1) if warm else None, shift=shift, cache=self._cache,
                                    tol=self.tol)
        self._modes = modes                                         # warm start of the next design
        self._lam1 = float(lam[0])
        out = {"load_factors": lam, "modes": modes, "u": u}
        if not gradient:
            return out
        ue = u[a.edofs]
        grads = []
        for k in range(len(lam)):
            phi = modes[:, k]
            pe = phi[a.edofs]
            mu = 1.0 / lam[k]
            b = self.geo.mode_work(phi) * EG[:, None]               # d(phi^T Kg phi)/du_e
            rhs = np.bincount(a.edofs.ravel(), weights=b.ravel(), minlength=len(u))
            w = solver.solve(K, rhs, self.fixed)
            we = w[a.edofs]
            dmu = (-dEG * element_quad(pe, Ks0, pe)
                   + dEK * element_quad(we, a.Ke0, ue)
                   - mu * dEK * element_quad(pe, a.Ke0, pe))
            grads.append(-lam[k] ** 2 * dmu)
        out["grads"] = grads
        return out

    def _assemble(self, Ke):
        return self.asm.assemble(Ke)


def buckling_and_gradient(problem: TopologyProblem, xp: np.ndarray, mode: int = 0, penal: float = 3.0,
                          Emin: float = 1e-9):
    """Load factor lambda_mode and its gradient w.r.t. the physical densities (verification)."""
    r = BucklingModel(problem, penal, Emin).evaluate(np.asarray(xp, float), mode + 2)
    return float(r["load_factors"][mode]), r["grads"][mode]
