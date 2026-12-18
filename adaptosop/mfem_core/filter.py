# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Helmholtz PDE density filter (Lazarov and Sigmund 2011) on a partitioned MFEM mesh.

The element densities rho (piecewise constant) are smoothed by solving

    -r^2 laplace(rho_f) + rho_f = rho     (natural boundary conditions)

with linear H1 elements, and the filtered element density is the element mean of rho_f. With
r = rmin / (2 sqrt 3) the filter has about the reach of the density filter of radius rmin. In
matrix form x = V^-1 B A^-1 B^T rho, where A is the H1 matrix of the equation, B the mixed
(element mean x H1) mass matrix and V the element volumes; the chain rule is the transpose,
B A^-1 B^T V^-1. Every product is a distributed matrix operation, so the filter needs no search
for neighbours across the ranks."""
from __future__ import annotations

import math

import numpy as np


class PDEFilter:
    def __init__(self, comm, pmesh, l2_space, volume: np.ndarray, rmin: float, rtol: float = 1e-10):
        import mfem.par as mfem
        self.mfem, self.comm = mfem, comm
        dim = pmesh.Dimension()
        self.r = rmin / (2.0 * math.sqrt(3.0))
        self.fec = mfem.H1_FECollection(1, dim)
        self.h1 = mfem.ParFiniteElementSpace(pmesh, self.fec)
        self.l2 = l2_space
        a = mfem.ParBilinearForm(self.h1)
        self._d = mfem.ConstantCoefficient(self.r ** 2)
        a.AddDomainIntegrator(mfem.DiffusionIntegrator(self._d))
        a.AddDomainIntegrator(mfem.MassIntegrator())
        a.Assemble()
        a.Finalize()
        self.A = a.ParallelAssemble()
        b = mfem.ParMixedBilinearForm(self.h1, self.l2)
        b.AddDomainIntegrator(mfem.MixedScalarMassIntegrator())
        b.Assemble()
        b.Finalize()
        self.B = b.ParallelAssemble()           # rows: element means (L2), columns: H1 true DOF
        self._forms = (a, b)
        self.prec = mfem.HypreBoomerAMG(self.A)
        self.prec.SetPrintLevel(0)
        self.pcg = mfem.HyprePCG(self.A)
        self.pcg.SetTol(rtol)
        self.pcg.SetMaxIter(500)
        self.pcg.SetPrintLevel(0)
        self.pcg.SetPreconditioner(self.prec)
        self.vol = np.asarray(volume, float)
        n_h1 = self.h1.GetTrueVSize()
        self._e = mfem.Vector(len(self.vol))
        self._h = mfem.Vector(n_h1)
        self._w = mfem.Vector(n_h1)
        self._w.Assign(0.0)

    def _solve(self, rhs):
        self._w.Assign(0.0)
        self.pcg.Mult(rhs, self._w)
        return self._w

    def apply(self, rho: np.ndarray) -> np.ndarray:
        """Filtered element densities of this rank's elements."""
        self._e.GetDataArray()[:] = rho
        self.B.MultTranspose(self._e, self._h)
        w = self._solve(self._h)
        self.B.Mult(w, self._e)
        return self._e.GetDataArray() / self.vol     # a new array

    def chain(self, dfdx: np.ndarray) -> np.ndarray:
        """Gradient with respect to rho from the gradient with respect to the filtered densities."""
        self._e.GetDataArray()[:] = dfdx / self.vol
        self.B.MultTranspose(self._e, self._h)
        w = self._solve(self._h)
        self.B.Mult(w, self._e)
        return self._e.GetDataArray().copy()
