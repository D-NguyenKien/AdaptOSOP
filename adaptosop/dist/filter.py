# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Density filter as a distributed matrix on the cell DMDA of a :class:`~.grid.Grid`.

Row e of H holds the weights max(0, rmin - |c_e - c_f|) of the elements f around e; the
filtered density is (H x)_e / sum_f H_ef. Each rank builds the rows of its own elements from
its ghost cells (the cell DMDA's stencil width is ceil(rmin / h)), so the filter is applied
with one distributed matrix-vector product."""
from __future__ import annotations

import itertools

import numpy as np

from .grid import Grid


class DensityFilter:
    def __init__(self, grid: Grid, rmin: float):
        PETSc = grid.PETSc
        self.g = grid
        d, h = grid.dim, grid.h
        w = int(np.max(np.ceil(rmin / h - 1e-9)))
        offs = np.array(list(itertools.product(*[range(-w, w + 1)] * d)))
        dist = np.sqrt((((offs * h[None, :]) ** 2).sum(axis=1)))
        keep = rmin - dist > 0
        offs, wts = offs[keep], (rmin - dist)[keep]
        cda = grid.cda
        gr = cda.getGhostRanges()
        gshape = [b - a for a, b in gr]
        e = grid.e_ijk
        rows, cols, vals = [], [], []
        lg = cda.getLGMap()
        nel = np.array(grid.nel)
        def local(ijk):  # local index in the ghosted cell DMDA (x fastest)
            idx = np.zeros(len(ijk), dtype=np.int64)
            stride = 1
            for ax in range(d):
                idx += (ijk[:, ax] - gr[ax][0]) * stride
                stride *= gshape[ax]
            return idx
        row_g = np.asarray(lg.apply(local(e).astype(PETSc.IntType)), dtype=np.int64)
        for o, wt in zip(offs, wts):
            n = e + o[None, :]
            ok = np.all((n >= 0) & (n < nel[None, :]), axis=1)
            rows.append(row_g[ok])
            cols.append(np.asarray(lg.apply(local(n[ok]).astype(PETSc.IntType)), dtype=np.int64))
            vals.append(np.full(int(ok.sum()), wt))
        rows, cols, vals = (np.concatenate(a) for a in (rows, cols, vals))
        nloc = grid.ne_local
        H = PETSc.Mat().create(comm=grid.comm)
        H.setSizes(((nloc, grid.ne), (nloc, grid.ne)))
        H.setType("aij")
        H.setPreallocationCOO(rows.astype(PETSc.IntType), cols.astype(PETSc.IntType))
        H.setValuesCOO(vals.astype(PETSc.ScalarType), addv=PETSc.InsertMode.ADD_VALUES)
        H.assemble()
        self.H = H
        ones = H.createVecRight()
        ones.set(1.0)
        self.Hs = H.createVecLeft()
        H.mult(ones, self.Hs)
        self._a, self._b = H.createVecRight(), H.createVecLeft()
        self.stencil = len(offs)

    def apply(self, x: np.ndarray) -> np.ndarray:
        """Filtered densities of the owned elements."""
        self._a.array[:] = x
        self.H.mult(self._a, self._b)
        return self._b.array / self.Hs.array

    def chain(self, dfdy: np.ndarray) -> np.ndarray:
        """Gradient with respect to x from the gradient with respect to the filtered densities."""
        self._b.array[:] = dfdy / self.Hs.array
        self.H.multTranspose(self._b, self._a)
        return self._a.array.copy()

    def destroy(self):
        for o in (self.H, self.Hs, self._a, self._b):
            o.destroy()
