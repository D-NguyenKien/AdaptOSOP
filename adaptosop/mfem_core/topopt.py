# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Distributed SIMP topology optimization on an unstructured, partitioned MFEM mesh: minimum
compliance with a volume constraint, PDE filter, optional Heaviside projection, MMA with global
sums (the same loop as :mod:`adaptosop.dist.topopt`, with MFEM as the FEM core)."""
from __future__ import annotations

import resource
import time

import numpy as np

from ..dist.topopt import DistOptions, DistResult, _project
from ..opt.mma import MMA, MMAOptions
from .elasticity import Elasticity
from .filter import PDEFilter


class _Sums:
    """Global sums equal on every rank: reduce on rank 0, then broadcast."""

    def __init__(self, comm):
        from mpi4py import MPI
        self.MPI, self.c = MPI, comm
        self.rank, self.size = comm.Get_rank(), comm.Get_size()

    def sum(self, a):
        a = np.ascontiguousarray(np.atleast_1d(np.asarray(a, float)))
        out = np.empty_like(a)
        self.c.Reduce(a, out, op=self.MPI.SUM, root=0)
        self.c.Bcast(out, root=0)
        return out

    def max(self, v: float) -> float:
        return float(self.c.allreduce(float(v), op=self.MPI.MAX))


def optimize(comm, pmesh, E: float, nu: float, supports: list, loads: list, opts: DistOptions,
             order: int = 1, thickness: float = 1.0, plane: str = "stress", passive: dict | None = None,
             log=print):
    """supports: [(boundary attribute, components)]; loads: [(boundary attribute, total force)];
    passive: {element attribute: 0 or 1}. Returns (result, elasticity, physical densities)."""
    o = opts
    cm = _Sums(comm)
    say = log if (cm.rank == 0 and o.verbose) else (lambda *a, **k: None)
    t_start = time.perf_counter()
    el = Elasticity(comm, pmesh, 1.0, nu, supports, loads, order=order, thickness=thickness, plane=plane,
                    rtol=o.rtol)
    # unit E: displacements scale with 1/E, so compliance and energies are divided by E below
    ne = el.ne
    vol = el.volume
    vtot = cm.sum([vol.sum()])[0]
    attr = np.array([pmesh.GetAttribute(i) for i in range(ne)], dtype=np.int64)
    lo, hi = np.zeros(ne), np.ones(ne)
    for a, val in (passive or {}).items():
        m = attr == int(a)
        lo[m] = hi[m] = float(val)
    free = lo < hi
    n_free = int(cm.sum([free.sum()])[0])
    h_est = (vtot / cm.sum([ne])[0]) ** (1.0 / pmesh.Dimension())
    rmin = float(o.rmin) if o.rmin else 1.5 * h_est
    filt = PDEFilter(comm, pmesh, el.l2, vol, rmin)
    Emin = o.Emin
    x = np.where(free, o.volfrac, lo)
    mma = MMA(lo[free], hi[free], 1, opts=MMAOptions(move=o.move), allsum=cm.sum, n_global=n_free)
    beta = 1.0 if o.projection else None
    ndof = el.fes.GlobalTrueVSize()
    say(f"MFEM core: {int(cm.sum([ne])[0]):,} elements, {ndof:,} DOF (order {order}) on {cm.size} rank(s); "
        f"PDE filter radius {filt.r:.4g} (rmin {rmin:.4g})")
    hist, c0, converged, it, last_beta = [], None, False, 0, 0
    times = {"filter": 0.0, "solve": 0.0, "sensitivity": 0.0, "mma": 0.0}
    for it in range(1, o.max_iter + 1):
        t0 = time.perf_counter()
        y = filt.apply(x)
        xp, dproj = _project(y, beta, o.eta)
        xp = np.where(free, xp, lo)
        t1 = time.perf_counter()
        c = el.solve(Emin + (1.0 - Emin) * xp ** o.penal) / E
        t2 = time.perf_counter()
        ce = el.element_energy() / E
        dc = np.where(free, -o.penal * (1.0 - Emin) * xp ** (o.penal - 1) * ce, 0.0)
        dv = np.where(free, vol, 0.0)
        dc_x = filt.chain(dc * dproj)
        dv_x = filt.chain(dv * dproj)
        v = cm.sum([(xp * vol).sum()])[0] / vtot
        t3 = time.perf_counter()
        if c0 is None:
            c0 = c
        g, dg = v / o.volfrac - 1.0, dv_x / (o.volfrac * vtot)
        xn = x.copy()
        xn[free] = mma.step(x[free], c / c0, dc_x[free] / c0, np.array([g]), dg[free][None, :])
        change = cm.max(np.max(np.abs(xn - x)) if ne else 0.0)
        x = xn
        t4 = time.perf_counter()
        times["filter"] += t1 - t0
        times["solve"] += t2 - t1
        times["sensitivity"] += t3 - t2
        times["mma"] += t4 - t3
        hist.append({"iter": it, "compliance": c, "volume": v, "change": change, **({"beta": beta} if beta else {})})
        say(f"  it {it:4d}  compliance {c:.6g}  volume {v:.4f}  change {change:.3f}  "
            f"CG {el.last_iterations}  {t4 - t0:.2f} s")
        final_beta = beta is None or beta >= o.beta_max
        settled = (len(hist) > 5 and abs(v / o.volfrac - 1.0) < 1e-3
                   and abs(hist[-6]["compliance"] - c) / (5.0 * abs(c)) < o.ftol
                   and hist[-6].get("beta") == hist[-1].get("beta"))
        if (change < o.tol or settled) and final_beta and it > 1:
            converged = True
            break
        if beta is not None and not final_beta and (change < o.tol or settled or it - last_beta >= o.beta_every):
            beta = min(2.0 * beta, o.beta_max)
            last_beta = it
    y = filt.apply(x)
    xp = np.where(free, _project(y, beta, o.eta)[0], lo)
    c = el.solve(Emin + (1.0 - Emin) * xp ** o.penal) / E
    v = cm.sum([(xp * vol).sum()])[0] / vtot
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
    stats = {"backend": "mfem", "ranks": cm.size, "elements": int(cm.sum([ne])[0]), "dofs": int(ndof),
             "order": order, "free_elements": n_free, "solves": el.solves,
             "cg_iterations_mean": round(el.iterations / max(el.solves, 1), 1),
             "solves_not_converged": el.not_converged, "filter_radius": rmin, "pde_filter_length": filt.r,
             "time": cm.max(time.perf_counter() - t_start), "time_parts": {k: cm.max(t) for k, t in times.items()},
             "memory_mb_per_rank": comm.gather(rss, root=0), "elements_per_rank": comm.gather(ne, root=0)}
    return DistResult(float(c), float(v), it, converged, hist, stats), el, xp
