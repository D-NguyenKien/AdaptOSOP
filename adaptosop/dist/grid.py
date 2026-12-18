# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Structured grid of quad4 (2D) or hex8 (3D) elements, distributed with a PETSc DMDA.

The nodes form a DMDA with ``dim`` degrees of freedom per node (stencil width 1). A rank owns
the elements whose first corner (lowest i, j, k) is one of its nodes; the corners of these
elements are owned or ghost nodes of the rank. The element densities live on a second,
cell-centred DMDA with the same process grid, so that a rank owns the densities of its own
elements. Axes: x along ``L``, y along ``W`` (3D) or ``H`` (2D), z along ``H`` (3D).
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from ..mesh import Mesh
from ..model import Material

# element corners as (di, dj[, dk]) offsets, in AdaptOSOP's quad4 / hex8 node order
CORNERS = {2: np.array([(0, 0), (1, 0), (1, 1), (0, 1)]),
           3: np.array([(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)])}


def element_matrix(h, material: Material) -> np.ndarray:
    """Stiffness matrix of one grid element with edge lengths h (unit Young's modulus scale)."""
    from ..fem.elements import element_stiffness
    dim = len(h)
    nodes = CORNERS[dim] * np.asarray(h, float)[None, :]
    etype = "quad4" if dim == 2 else "hex8"
    m = Mesh(nodes.astype(float), np.arange(len(nodes))[None, :], etype)
    return element_stiffness(m, material.D(dim), material.thickness if dim == 2 else 1.0)[0]


def mg_levels(nel, n_ranks: int, max_levels: int = 6) -> int:
    """Number of multigrid levels: halve the grid while every direction stays divisible by 2,
    keeps at least 2 elements, and keeps at least 2 nodes per rank along the split directions."""
    nel = np.asarray(nel, int)
    levels = 1
    while levels < max_levels:
        f = 2 ** levels
        if np.any(nel % f) or np.any(nel // f < 2):
            break
        if (np.prod(nel // f + 1)) < 4 * n_ranks:
            break
        levels += 1
    return levels


@dataclass
class Selection:
    """Owned nodes selected by a support or load, with tributary weights."""
    local: np.ndarray       # local (ghosted) node indices
    weight: np.ndarray      # tributary weight per node


class Grid:
    """Distributed structured grid on [0, L] x [0, W] (x [0, H])."""

    def __init__(self, comm, nel, size, n_levels: int | None = None, filter_width: int = 1):
        from petsc4py import PETSc
        self.PETSc, self.comm = PETSc, comm
        self.nel = tuple(int(n) for n in nel)
        self.dim = len(self.nel)
        self.size = tuple(float(s) for s in size)
        self.h = np.array(self.size) / np.array(self.nel)
        d = self.dim
        nranks = comm.getSize()
        self.n_levels = mg_levels(self.nel, nranks) if n_levels is None else int(n_levels)
        # nodes of the coarsest level, refined to the finest: the partition then nests
        nc = [n // 2 ** (self.n_levels - 1) for n in self.nel]
        da = PETSc.DMDA().create(dim=d, dof=d, sizes=[n + 1 for n in nc], stencil_width=1,
                                 stencil_type=PETSc.DMDA.StencilType.BOX, comm=comm)
        da.setRefinementFactor(*([2] * d))
        self.levels = [da]
        for _ in range(self.n_levels - 1):
            da = da.refine()
            self.levels.append(da)
        self.da = da
        self.da.setUniformCoordinates(*sum(([0.0, s] for s in self.size), []))
        # owned and ghost node ranges, per direction (PETSc's order: x, y, z)
        self.own = [(a, b) for a, b in da.getRanges()]                  # owned node index range per axis
        gr = da.getGhostRanges()
        self.ghost = [(a, b) for a, b in gr]
        self.gshape = tuple(b - a for a, b in self.ghost)          # (gx, gy[, gz])
        # owned elements: first corner owned, below the last node
        self.erange = [(a, min(b, n)) for (a, b), n in zip(self.own, self.nel)]
        self.ne_local = int(np.prod([b - a for a, b in self.erange]))
        self.ne = int(np.prod(self.nel))
        # cell DMDA for densities: same process grid, ownership = owned elements
        procs = da.getProcSizes()
        own_ranges = da.getOwnershipRanges()
        lx = []
        for ax in range(d):
            r = list(np.asarray(own_ranges[ax], int))
            r[-1] -= 1
            lx.append(r)
        self.cda = PETSc.DMDA().create(dim=d, dof=1, sizes=list(self.nel), proc_sizes=procs,
                                       ownership_ranges=lx, stencil_width=max(1, int(filter_width)),
                                       stencil_type=PETSc.DMDA.StencilType.BOX, comm=comm)
        cr = self.cda.getRanges()
        assert all(tuple(c) == tuple(e) for c, e in zip(cr, self.erange)), (cr, self.erange)
        self._element_nodes()

    # ---- indices -------------------------------------------------------------------------
    def element_ijk(self) -> np.ndarray:
        """(ne_local, dim) global grid indices of the owned elements, in the cell DMDA's
        storage order (x fastest)."""
        axes = [np.arange(a, b) for a, b in self.erange]
        g = np.meshgrid(*axes[::-1], indexing="ij")          # z, y, x  (x fastest when raveled)
        return np.column_stack([a.ravel() for a in g[::-1]])

    def local_node(self, ijk: np.ndarray) -> np.ndarray:
        """Local (ghosted) node index of global grid indices (x fastest)."""
        idx = np.zeros(len(ijk), dtype=np.int64)
        stride = 1
        for ax in range(self.dim):
            idx += (ijk[:, ax] - self.ghost[ax][0]) * stride
            stride *= self.gshape[ax]
        return idx

    def _element_nodes(self):
        e = self.element_ijk()
        self.e_ijk = e
        self.enodes = np.column_stack([self.local_node(e + c[None, :]) for c in CORNERS[self.dim]]).astype(np.int32)
        self.edofs = (self.enodes[:, :, None] * self.dim + np.arange(self.dim)[None, None, :]).reshape(len(e), -1)

    def owned_nodes(self):
        """(local indices, global grid indices, coordinates) of the owned nodes."""
        axes = [np.arange(a, b) for a, b in self.own]
        g = np.meshgrid(*axes[::-1], indexing="ij")
        ijk = np.column_stack([a.ravel() for a in g[::-1]])
        return self.local_node(ijk), ijk, ijk * self.h[None, :]

    def element_centres(self) -> np.ndarray:
        return (self.e_ijk + 0.5) * self.h[None, :]

    # ---- supports and loads ----------------------------------------------------------------
    def select(self, box, tol: float | None = None) -> Selection:
        """Owned nodes inside the box [xmin, ymin(, zmin), xmax, ymax(, zmax)] (inclusive, with a
        tolerance of 1e-6 of the model size). Weights: the tributary length / area of each node
        on the selected patch (half at the patch edges), so that a total force is spread like a
        uniform traction."""
        d = self.dim
        box = np.asarray(box, float).reshape(2, d)
        tol = 1e-6 * max(self.size) if tol is None else tol
        loc, ijk, X = self.owned_nodes()
        inside = np.all((X >= box[0] - tol) & (X <= box[1] + tol), axis=1)
        loc, ijk = loc[inside], ijk[inside]
        # the patch in grid indices, over all ranks
        lo = np.full(d, np.iinfo(np.int64).max, dtype=np.int64) if len(ijk) == 0 else ijk.min(axis=0)
        hi = np.full(d, -1, dtype=np.int64) if len(ijk) == 0 else ijk.max(axis=0)
        lo, hi = _allreduce(self.comm, lo, "min"), _allreduce(self.comm, hi, "max")
        w = np.ones(len(ijk))
        for ax in range(d):
            if hi[ax] > lo[ax]:
                w *= np.where((ijk[:, ax] == lo[ax]) | (ijk[:, ax] == hi[ax]), 0.5, 1.0)
        return Selection(loc, w)

    def face_box(self, name: str):
        """Bounding box of a named face: xmin, xmax, ymin, ymax, zmin, zmax (2D: xmin ... ymax;
        also left, right, bottom, top)."""
        alias = {"left": "xmin", "right": "xmax", "bottom": "ymin", "top": "ymax"}
        if self.dim == 3:
            alias.update({"bottom": "zmin", "top": "zmax", "front": "ymin", "back": "ymax"})
        name = alias.get(name, name)
        if len(name) != 4 or name[0] not in "xyz"[: self.dim] or name[1:] not in ("min", "max"):
            raise KeyError(name)
        ax = "xyz".index(name[0])
        lo, hi = [0.0] * self.dim, list(self.size)
        if name.endswith("min"):
            hi[ax] = 0.0
        else:
            lo[ax] = self.size[ax]
        return lo + hi


def _mpi():
    from mpi4py import MPI
    return MPI


def _allreduce(comm, a, op: str):
    MPI = _mpi()
    c = comm.tompi4py()
    a = np.asarray(a)
    out = np.empty_like(a)
    c.Allreduce(np.ascontiguousarray(a), out, op={"min": MPI.MIN, "max": MPI.MAX, "sum": MPI.SUM}[op])
    return out


def choose_grid(size, h: float | None = None, n: int | None = None, grid=None, divisor: int = 8):
    """Element counts per direction: from an explicit ``grid``, or from the element size h, or a
    target total element count n. Counts are rounded to multiples of ``divisor`` (for the
    multigrid levels) when they exceed 4 * divisor."""
    if grid is not None:
        return tuple(int(g) for g in grid)
    size = np.asarray(size, float)
    if h is None:
        h = (np.prod(size) / float(n)) ** (1.0 / len(size))
    out = []
    for s in size:
        k = max(1, int(round(s / h)))
        if k > 4 * divisor:
            k = int(divisor * round(k / divisor))
        out.append(k)
    return tuple(out)


def ceil_width(rmin: float, h) -> int:
    return max(1, int(math.ceil(rmin / float(np.min(h)) - 1e-9)))
