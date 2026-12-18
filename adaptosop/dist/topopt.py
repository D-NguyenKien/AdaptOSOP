# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Distributed SIMP topology optimization: minimum compliance with a volume constraint.

Every rank runs this loop on its own elements:

1. filtered densities y = H x / Hs (distributed matrix product), optional Heaviside projection;
2. assembly of K(y) with E(y) = Emin + (E0 - Emin) y^p and the distributed CG solve;
3. element sensitivities -p y^(p-1) (E0 - Emin) u_e^T K_e u_e from the local displacements;
4. chain rule through the projection and the filter (transpose product);
5. the MMA update of the rank's own densities. The MMA dual problem has one multiplier; its
   sums over the elements are global sums (reduced on rank 0 and broadcast, so every rank
   follows exactly the same dual iterations).

Only scalars (compliance, volume, the largest density change) and the m-sized MMA sums cross
the ranks besides PETSc's own communication in the matrix products and the solve.
"""
from __future__ import annotations

import resource
import time
from dataclasses import dataclass, field

import numpy as np

from ..model import Material
from ..opt.mma import MMA, MMAOptions
from .filter import DensityFilter
from .grid import Grid, Selection, ceil_width, element_matrix
from .solver import Solver


@dataclass
class DistOptions:
    volfrac: float = 0.3
    rmin: float | None = None          # filter radius; default 1.5 element sizes
    penal: float = 3.0
    Emin: float = 1e-9                 # fraction of E
    max_iter: int = 100
    tol: float = 0.01                  # largest density change to stop
    ftol: float = 1e-4                 # or: mean relative compliance change over the last 5 iterations
    move: float = 0.2                  # MMA move limit
    projection: bool = False
    beta_max: float = 8.0
    beta_every: int = 25               # iterations between doublings of beta
    eta: float = 0.5
    pc: str = "mg"                     # "mg" (geometric multigrid) or "gamg"
    rtol: float = 1e-6
    smoother: str = "sor"              # multigrid smoother: "sor" or "chebyshev"
    smooth_its: int = 1
    low_memory: bool = False           # all-at-once coarse operators (less memory, slower)
    n_levels: int | None = None
    verbose: bool = True


@dataclass
class Support:
    box: list
    components: tuple = (0, 1, 2)


@dataclass
class Load:
    box: list
    vector: tuple


@dataclass
class Passive:
    box: list
    value: float           # 1 solid, 0 void


@dataclass
class DistResult:
    compliance: float
    volume: float
    iterations: int
    converged: bool
    history: list = field(default_factory=list)
    stats: dict = field(default_factory=dict)


class _Comm:
    """Global reductions with identical results on every rank (reduce on 0, then broadcast)."""

    def __init__(self, comm):
        from mpi4py import MPI
        self.MPI, self.c = MPI, comm.tompi4py()
        self.rank, self.size = self.c.Get_rank(), self.c.Get_size()

    def sum(self, a):
        a = np.ascontiguousarray(np.atleast_1d(np.asarray(a, float)))
        out = np.empty_like(a)
        self.c.Reduce(a, out, op=self.MPI.SUM, root=0)
        self.c.Bcast(out, root=0)
        return out

    def max(self, v: float) -> float:
        return float(self.c.allreduce(float(v), op=self.MPI.MAX))


def _project(y, beta, eta):
    if beta is None:
        return y, np.ones_like(y)
    den = np.tanh(beta * eta) + np.tanh(beta * (1.0 - eta))
    th = np.tanh(beta * (y - eta))
    return (np.tanh(beta * eta) + th) / den, beta * (1.0 - th ** 2) / den


def optimize(comm, nel, size, material: Material, supports: list[Support], loads: list[Load],
             opts: DistOptions | None = None, passive: list[Passive] | None = None, log=print) -> tuple[DistResult, Grid, np.ndarray, object]:
    """Run the distributed optimization. Returns (result, grid, owned physical densities,
    displacement vector). ``log`` is called on rank 0 only."""
    o = opts or DistOptions()
    cm = _Comm(comm)
    say = log if (cm.rank == 0 and o.verbose) else (lambda *a, **k: None)
    t_start = time.perf_counter()
    h_est = np.asarray(size, float) / np.asarray(nel, float)
    rmin = float(o.rmin) if o.rmin else 1.5 * float(np.min(h_est))
    grid = Grid(comm, nel, size, n_levels=o.n_levels, filter_width=ceil_width(rmin, h_est))
    d = grid.dim
    Ke = element_matrix(grid.h, Material(E=1.0, nu=material.nu, thickness=material.thickness, plane=material.plane))
    E0, Emin = float(material.E), float(material.E) * o.Emin
    fixed = [(grid.select(s.box), tuple(c for c in s.components if c < d)) for s in supports]
    nfix = cm.sum([sum(len(sel.local) for sel, _ in fixed)])[0]
    if nfix == 0:
        raise ValueError("the supports select no grid node")
    solver = Solver(grid, Ke, fixed, pc=o.pc, rtol=o.rtol, smoother=o.smoother, smooth_its=o.smooth_its,
                    low_memory=o.low_memory)
    filt = DensityFilter(grid, rmin)
    PETSc = grid.PETSc
    da = grid.da
    F, U = da.createGlobalVec(), da.createGlobalVec()
    F.set(0.0)
    U.set(0.0)
    lg = da.getLGMap()
    for ld in loads:
        sel = grid.select(ld.box)
        W = cm.sum([sel.weight.sum()])[0]
        if W == 0:
            raise ValueError(f"a load selects no grid node: {ld.box}")
        vec = np.asarray(ld.vector, float)[:d]
        for c in range(d):
            if vec[c] != 0.0 and len(sel.local):
                rows = lg.apply((sel.local * d + c).astype(PETSc.IntType))
                F.setValues(rows, vec[c] * sel.weight / W, addv=PETSc.InsertMode.ADD_VALUES)
    F.assemble()
    Uloc = da.createLocalVec()
    # passive elements
    ne = grid.ne_local
    lo, hi = np.zeros(ne), np.ones(ne)
    if passive:
        c = grid.element_centres()
        tol = 1e-9 * max(size)
        for p in passive:
            b = np.asarray(p.box, float).reshape(2, d)
            inside = np.all((c >= b[0] - tol) & (c <= b[1] + tol), axis=1)
            lo[inside] = hi[inside] = float(p.value)
    free = lo < hi
    n_free = int(cm.sum([free.sum()])[0])
    x = np.where(free, o.volfrac, lo)
    # MMA on the free densities of this rank, with global sums
    mma = MMA(lo[free], hi[free], 1, opts=MMAOptions(move=o.move), allsum=cm.sum, n_global=n_free)
    beta = 1.0 if o.projection else None
    say(f"distributed grid {'x'.join(map(str, grid.nel))} ({grid.ne:,} elements, "
        f"{int(np.prod(np.array(grid.nel) + 1)) * d:,} DOF) on {cm.size} rank(s); "
        f"{grid.n_levels} multigrid level(s), preconditioner {solver.pc_type}; filter stencil {filt.stencil}")
    hist, c0 = [], None
    times = {"assemble": 0.0, "solve": 0.0, "sensitivity": 0.0, "filter": 0.0, "mma": 0.0}
    converged = False
    vol_target = o.volfrac * grid.ne
    it = 0
    last_beta_change = 0
    for it in range(1, o.max_iter + 1):
        t0 = time.perf_counter()
        y = filt.apply(x)
        xp, dproj = _project(y, beta, o.eta)
        xp = np.where(free, xp, lo)
        t1 = time.perf_counter()
        solver.assemble(Emin + (E0 - Emin) * xp ** o.penal)
        t2 = time.perf_counter()
        its = solver.solve(F, U)
        t3 = time.perf_counter()
        c = F.dot(U)
        da.globalToLocal(U, Uloc)
        ua = Uloc.getArray(readonly=True)
        ue = ua[grid.edofs]
        ce = np.einsum("ij,jk,ik->i", ue, Ke, ue)
        dc = -o.penal * (E0 - Emin) * xp ** (o.penal - 1) * ce
        dc = np.where(free, dc, 0.0)
        dv = np.where(free, 1.0, 0.0)
        dc_x = filt.chain(dc * dproj)
        dv_x = filt.chain(dv * dproj)
        vol = cm.sum([xp.sum()])[0]
        t4 = time.perf_counter()
        if c0 is None:
            c0 = c
        f0, df0 = c / c0, dc_x / c0
        g, dg = vol / vol_target - 1.0, dv_x / vol_target
        xn = x.copy()
        xn[free] = mma.step(x[free], f0, df0[free], np.array([g]), dg[free][None, :])
        change = cm.max(np.max(np.abs(xn - x)) if len(x) else 0.0)
        x = xn
        t5 = time.perf_counter()
        times["filter"] += t1 - t0
        times["assemble"] += t2 - t1
        times["solve"] += t3 - t2
        times["sensitivity"] += t4 - t3
        times["mma"] += t5 - t4
        hist.append({"iter": it, "compliance": float(c), "volume": float(vol / grid.ne), "change": change,
                     "cg_iterations": int(its), **({"beta": beta} if beta else {})})
        say(f"  it {it:4d}  compliance {c:.6g}  volume {vol / grid.ne:.4f}  change {change:.3f}  "
            f"CG {its}  {t5 - t0:.2f} s")
        final_beta = beta is None or beta >= o.beta_max
        settled = (len(hist) > 5 and abs(hist[-1]["volume"] / o.volfrac - 1.0) < 1e-3
                   and abs(hist[-6]["compliance"] - c) / (5.0 * abs(c)) < o.ftol
                   and hist[-6].get("beta") == hist[-1].get("beta"))
        if (change < o.tol or settled) and final_beta and it > 1:
            converged = True
            break
        if beta is not None and not final_beta and (change < o.tol or settled or it - last_beta_change >= o.beta_every):
            beta = min(2.0 * beta, o.beta_max)
            last_beta_change = it
    # final physical densities and a final analysis of them
    y = filt.apply(x)
    xp = np.where(free, _project(y, beta, o.eta)[0], lo)
    solver.assemble(Emin + (E0 - Emin) * xp ** o.penal)
    solver.solve(F, U)
    c = F.dot(U)
    vol = cm.sum([xp.sum()])[0] / grid.ne
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0    # MB (Linux: kB)
    rss_all = cm.c.gather(rss, root=0)
    ne_all = cm.c.gather(grid.ne_local, root=0)
    t_total = time.perf_counter() - t_start
    tmax = {k: cm.max(v) for k, v in times.items()}
    stats = {"ranks": cm.size, "grid": list(grid.nel), "size": list(grid.size), "elements": grid.ne,
             "dofs": int(np.prod(np.array(grid.nel) + 1)) * d, "free_elements": n_free,
             "mg_levels": grid.n_levels, "preconditioner": solver.pc_type,
             "krylov": solver.ksp.getType(), "krylov_fallbacks": solver.fallbacks, "filter_radius": rmin,
             "cg_iterations": [h["cg_iterations"] for h in hist],
             "time": cm.max(t_total), "time_parts": tmax,
             "memory_mb_per_rank": rss_all, "elements_per_rank": ne_all}
    res = DistResult(float(c), float(vol), it, converged, hist, stats)
    filt.destroy()
    return res, grid, xp, (solver, U, F)
