# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Linear elasticity with MFEM on a partitioned mesh, with one stiffness factor per element.

H1 elements of order 1 or 2 (on the linear geometry), supports on boundary attributes (all or
some components), loads as a total force spread as a uniform traction over a boundary attribute.
The system is solved with hypre's PCG preconditioned by BoomerAMG with the options for systems
(one unknown per displacement component). The element matrices of the unit-stiffness material
are computed once; the element energies u_e^T K_e u_e of the sensitivities are then NumPy
contractions over the rank's own elements."""
from __future__ import annotations

import numpy as np


def lame(E: float, nu: float, dim: int, plane: str = "stress"):
    lam, mu = E * nu / ((1 + nu) * (1 - 2 * nu)), E / (2 * (1 + nu))
    if dim == 2 and plane == "stress":
        lam = 2 * lam * mu / (lam + 2 * mu)
    return lam, mu


class Elasticity:
    def __init__(self, comm, pmesh, E: float, nu: float, supports: list, loads: list, order: int = 1,
                 thickness: float = 1.0, plane: str = "stress", rtol: float = 1e-8, maxiter: int = 2000):
        """supports: [(boundary attribute, components)]; loads: [(boundary attribute, total force)] or
        [(boundary attribute, traction vector, "traction")] (force per area; in 2D the area of an edge is its
        length times the thickness, as in AdaptOSOP)."""
        import mfem.par as mfem
        self.mfem, self.comm, self.pmesh = mfem, comm, pmesh
        dim = self.dim = pmesh.Dimension()
        self.order = int(order)
        self.fec = mfem.H1_FECollection(int(order), dim)
        # DOF ordered by vector dimension: BoomerAMG gets the rigid-body modes (elasticity options)
        self.fes = mfem.ParFiniteElementSpace(pmesh, self.fec, dim, mfem.Ordering.byVDIM)
        self.l2c = mfem.L2_FECollection(0, dim)
        self.l2 = mfem.ParFiniteElementSpace(pmesh, self.l2c)
        self.ne = pmesh.GetNE()
        nattr = pmesh.bdr_attributes.Max() if pmesh.bdr_attributes.Size() else 0
        self.nattr = nattr
        lam, mu = lame(E, nu, dim, plane)
        t = thickness if dim == 2 else 1.0
        self.lam0, self.mu0 = lam * t, mu * t
        # supports: essential true DOF per component
        tdofs = []
        for attr, comps in supports:
            m = self._marker([attr])
            for c in comps:
                if c >= dim:
                    continue
                arr = mfem.intArray()
                self.fes.GetEssentialTrueDofs(m, arr, int(c))
                tdofs.append(np.array([arr[i] for i in range(arr.Size())], dtype=np.int32))
        allt = np.unique(np.concatenate(tdofs)) if tdofs else np.zeros(0, np.int32)
        self.ess = mfem.intArray(list(map(int, allt)))
        n_fixed = comm.allreduce(len(allt))
        if n_fixed == 0:
            raise ValueError("the supports fix no degree of freedom")
        # loads: total force / area of the attribute as a constant traction
        self.b = mfem.ParLinearForm(self.fes)
        self._keep = []
        for ld in loads:
            attr, vec = ld[0], np.asarray(ld[1], float)[:dim]
            if len(ld) >= 3 and ld[2] == "traction":
                vec = vec * (thickness if dim == 2 else 1.0)    # per area of the edge face, as in AdaptOSOP
            else:
                area = self.boundary_measure(attr)
                if area <= 0:
                    raise ValueError(f"load on boundary attribute {attr}: zero area")
                vec = vec / area
            v = mfem.Vector(list(vec))
            cf = mfem.VectorConstantCoefficient(v)
            mk = self._marker([attr])
            self._keep += [v, cf, mk]
            self.b.AddBoundaryIntegrator(mfem.VectorBoundaryLFIntegrator(cf), mk)
        self.b.Assemble()
        # element stiffness factors as an L2 grid function
        self.scale = mfem.ParGridFunction(self.l2)
        self.scale.Assign(1.0)
        self.u = mfem.ParGridFunction(self.fes)
        self.u.Assign(0.0)
        self.X = None
        self.rtol, self.maxiter, self.warm = rtol, maxiter, True
        self.solves = self.iterations = self.last_iterations = self.not_converged = 0
        self._element_data()

    def _marker(self, attrs):
        mk = self.mfem.intArray(max(1, self.nattr))
        mk.Assign(0)
        for a in attrs:
            mk[int(a) - 1] = 1
        return mk

    def boundary_measure(self, attr: int) -> float:
        """Length (2D) or area (3D) of a boundary attribute, over all ranks."""
        mfem = self.mfem
        fec = mfem.H1_FECollection(1, self.dim)
        fes = mfem.ParFiniteElementSpace(self.pmesh, fec)
        lf = mfem.ParLinearForm(fes)
        one = mfem.ConstantCoefficient(1.0)
        mk = self._marker([attr])
        lf.AddBoundaryIntegrator(mfem.BoundaryLFIntegrator(one), mk)
        lf.Assemble()
        tv = lf.ParallelAssemble()
        local = float(np.sum(tv.GetDataArray()))
        return self.comm.allreduce(local)

    def _element_data(self):
        """Unit-stiffness element matrices, element DOF indices (local) and element volumes."""
        mfem = self.mfem
        a0 = mfem.ParBilinearForm(self.fes)
        lc, mc = mfem.ConstantCoefficient(self.lam0), mfem.ConstantCoefficient(self.mu0)
        a0.AddDomainIntegrator(mfem.ElasticityIntegrator(lc, mc))
        elmat = mfem.DenseMatrix()
        vd0 = self.fes.GetElementVDofs(0) if self.ne else []
        n = len(vd0)
        Ke = np.empty((self.ne, n, n))
        dofs = np.empty((self.ne, n), dtype=np.int64)
        vol = np.empty(self.ne)
        for i in range(self.ne):
            a0.ComputeElementMatrix(i, elmat)
            Ke[i] = elmat.GetDataArray().reshape(n, n)
            dofs[i] = self.fes.GetElementVDofs(i)
            vol[i] = self.pmesh.GetElementVolume(i)
        self.Ke, self.edofs, self.volume = Ke, dofs, vol
        self._lc, self._mc = lc, mc

    def solve(self, scale: np.ndarray) -> float:
        """Solve with element stiffness factors ``scale`` (this rank's elements); returns the
        compliance f^T u (global)."""
        mfem = self.mfem
        self.scale.GetDataArray()[:] = scale
        sc = mfem.GridFunctionCoefficient(self.scale)
        lam = mfem.ProductCoefficient(self.lam0, sc)
        mu = mfem.ProductCoefficient(self.mu0, sc)
        a = mfem.ParBilinearForm(self.fes)
        a.AddDomainIntegrator(mfem.ElasticityIntegrator(lam, mu))
        a.Assemble()
        A, B, X = mfem.HypreParMatrix(), mfem.Vector(), mfem.Vector()
        a.FormLinearSystem(self.ess, self.u, self.b, A, X, B)
        amg = mfem.HypreBoomerAMG(A)
        if self.order > 1 and self.dim == 2:
            amg.SetElasticityOptions(self.fes)        # rigid-body modes: ~20 instead of ~500 CG iterations
        else:
            amg.SetSystemsOptions(self.dim, False)    # cheaper; in 3D also faster for quadratic elements
        amg.SetPrintLevel(0)
        pcg = mfem.CGSolver(self.comm)
        # stop at rtol times the preconditioned norm of the right-hand side, as a CG from zero
        # would: with a warm start the initial residual is small, and a relative test would over-solve
        z = mfem.Vector(B.Size())
        amg.Mult(B, z)
        bnorm = np.sqrt(max(mfem.InnerProduct(self.comm, B, z), 0.0))
        pcg.SetRelTol(0.0)
        pcg.SetAbsTol(self.rtol * bnorm)
        pcg.SetMaxIter(self.maxiter)
        pcg.SetPrintLevel(0)
        pcg.SetPreconditioner(amg)
        pcg.SetOperator(A)
        pcg.iterative_mode = self.warm and self.solves > 0     # start from the last displacements
        pcg.Mult(B, X)
        self.solves += 1
        self.last_iterations = int(pcg.GetNumIterations())
        self.iterations += self.last_iterations
        if not pcg.GetConverged():
            self.not_converged += 1
        a.RecoverFEMSolution(X, self.b, self.u)
        c = mfem.InnerProduct(self.comm, B, X)
        self._keep_solve = (a, A, amg, pcg, sc, lam, mu)
        return float(c)

    def element_energy(self) -> np.ndarray:
        """u_e^T K_e u_e of the unit-stiffness elements of this rank."""
        u = self.u.GetDataArray()
        ue = u[self.edofs]
        return np.einsum("ei,eij,ej->e", ue, self.Ke, ue)
