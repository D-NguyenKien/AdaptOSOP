# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Distributed stiffness matrix and linear solver on a :class:`~.grid.Grid`.

Each rank adds the matrices of its own elements, scaled by their stiffness factors, into the
DMDA matrix (``MatSetValuesBlockedLocal`` in chunks, so no rank stores more than a chunk of
element matrices). Supports are imposed by zeroing their rows and columns (diagonal 1).

The solver is CG preconditioned by geometric multigrid on the DMDA hierarchy (Galerkin coarse
operators, symmetric SOR smoothing, a redundant direct solve on the coarsest grid), as in
TopOpt_in_PETSc. With a single grid level, or ``pc="gamg"``, PETSc's algebraic multigrid GAMG is
used with the rigid body modes as near-null space.
"""
from __future__ import annotations

import numpy as np

from .grid import Grid, Selection


class Solver:
    def __init__(self, grid: Grid, Ke: np.ndarray, fixed: list[tuple[Selection, tuple]],
                 pc: str = "mg", rtol: float = 1e-8, maxiter: int = 2000, prefix: str = "adaptosop_dist_",
                 chunk: int = 4096, smooth_its: int = 1, smoother: str = "sor",
                 low_memory: bool = False):
        PETSc = grid.PETSc
        self.g, self.PETSc = grid, PETSc
        self.Ke = np.ascontiguousarray(Ke, dtype=PETSc.ScalarType)
        self.chunk = int(chunk)
        da = grid.da
        self.K = da.createMat()
        self.K.setOption(PETSc.Mat.Option.NEW_NONZERO_ALLOCATION_ERR, True)
        # fixed DOF, global PETSc numbering
        d = grid.dim
        lg = da.getLGMap()
        rows = []
        for sel, comps in fixed:
            for c in comps:
                rows.append(sel.local * d + int(c))
        loc = np.unique(np.concatenate(rows)) if rows else np.zeros(0, np.int64)
        self.fixed = np.asarray(lg.apply(loc.astype(PETSc.IntType)), dtype=PETSc.IntType)
        self.n_fixed = int(grid.comm.tompi4py().allreduce(len(self.fixed)))
        self.pc_type = pc if grid.n_levels > 1 else "gamg"
        self.rtol, self.maxiter, self.prefix = rtol, maxiter, prefix
        self.smooth_its, self.smoother, self.low_memory = smooth_its, smoother, low_memory
        self.ksp = None
        self._global_opt = False
        self.iterations: list[int] = []
        self.fallbacks = 0

    # ---- assembly -----------------------------------------------------------------------
    def assemble(self, scale: np.ndarray):
        """K = sum_e scale_e K_e (owned elements), supports imposed."""
        PETSc, g = self.PETSc, self.g
        K = self.K
        K.zeroEntries()
        nen = g.enodes.shape[1]
        n = len(scale)
        # blocked insertion: rows and columns are node indices (block size dim) and the values
        # are the element matrix in AdaptOSOP's interlaced DOF order (node-major), row-major
        for a in range(0, n, self.chunk):
            b = min(n, a + self.chunk)
            R = g.enodes[a:b].astype(PETSc.IntType)
            V = (scale[a:b, None, None] * self.Ke[None, :, :]).astype(PETSc.ScalarType)
            K.setValuesBlockedLocalRCV(R, R, V.reshape(b - a, -1), addv=PETSc.InsertMode.ADD_VALUES)
        K.assemblyBegin()
        K.assemblyEnd()
        K.zeroRowsColumns(self.fixed, diag=1.0)
        if self.ksp is None:
            self._setup()

    def _setup(self):
        PETSc, g = self.PETSc, self.g
        ksp = PETSc.KSP().create(comm=g.comm)
        ksp.setOptionsPrefix(self.prefix)
        ksp.setType("cg")
        ksp.setOperators(self.K)
        ksp.setTolerances(rtol=self.rtol, atol=1e-50, max_it=self.maxiter)
        ksp.setInitialGuessNonzero(True)
        pc = ksp.getPC()
        opts = PETSc.Options(self.prefix)
        if self.pc_type == "mg":
            L = g.n_levels
            pc.setType("mg")
            pc.setMGLevels(L)
            pc.setMGType(PETSc.PC.MGType.MULTIPLICATIVE)
            pc.setMGCycleType(PETSc.PC.MGCycleType.V)
            for lev in range(1, L):
                P, _ = g.levels[lev - 1].createInterpolation(g.levels[lev])
                pc.setMGInterpolation(lev, P)
            opts.setValue("pc_mg_galerkin", "both")
            if self.low_memory and g.comm.getSize() > 1:
                # the all-at-once parallel triple product for the coarse operators: about 30 % less
                # memory per rank, but about 35 % slower solves (0.7M DOF on 2 and 4 ranks)
                PETSc.Options().setValue("mat_product_algorithm", "allatonce")
                self._global_opt = True
            if self.smoother == "chebyshev":
                opts.setValue("mg_levels_ksp_type", "chebyshev")
                opts.setValue("mg_levels_pc_type", "jacobi")
                opts.setValue("mg_levels_ksp_chebyshev_esteig", "0,0.2,0,1.2")
                opts.setValue("mg_levels_esteig_ksp_max_it", 20)
            else:
                opts.setValue("mg_levels_ksp_type", "richardson")
                opts.setValue("mg_levels_pc_type", "sor")      # symmetric (local) SOR sweeps
            opts.setValue("mg_levels_ksp_max_it", self.smooth_its)
            opts.setValue("mg_coarse_ksp_type", "preonly")
            opts.setValue("mg_coarse_pc_type", "redundant")
            opts.setValue("mg_coarse_redundant_pc_type", "lu")
        else:
            pc.setType("gamg")
            coords = g.da.getCoordinates()
            ns = PETSc.NullSpace().createRigidBody(coords)
            self.K.setNearNullSpace(ns)
            opts.setValue("pc_gamg_type", "agg")
            opts.setValue("pc_gamg_reuse_interpolation", "true")
        ksp.setFromOptions()
        self.ksp = ksp

    def solve(self, f, u):
        """Solve K u = f in place (u is the initial guess); returns the CG iteration count."""
        f.setValues(self.fixed, np.zeros(len(self.fixed)))
        f.assemble()
        u.setValues(self.fixed, np.zeros(len(self.fixed)))
        u.assemble()
        self.ksp.solve(f, u)
        its = self.ksp.getIterationNumber()
        reason = self.ksp.getConvergedReason()
        if reason < 0 and self.ksp.getType() == "cg":
            # round-off with a stiffness contrast of 1e9 can make the multigrid preconditioner
            # look indefinite to CG: continue with GMRES, which does not need a symmetric
            # positive definite preconditioner (as TopOpt_in_PETSc does throughout)
            self.ksp.setType("gmres")
            self.ksp.setGMRESRestart(100)
            self.fallbacks += 1
            self.ksp.solve(f, u)
            its += self.ksp.getIterationNumber()
            reason = self.ksp.getConvergedReason()
        if reason < 0:
            raise RuntimeError(f"the distributed CG solve did not converge (reason {reason}, {its} iterations)")
        self.iterations.append(its)
        return its

    def destroy(self):
        if self._global_opt:
            self.PETSc.Options().delValue("mat_product_algorithm")
        if self.ksp is not None:
            self.ksp.destroy()
        self.K.destroy()
