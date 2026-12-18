# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Benchmark of the fully distributed optimizer (adaptosop.dist): the half MBB beam on a structured
grid, compared with AdaptOSOP's serial MMA optimizer on the same grid, and on 2 MPI ranks against 1.
Skipped without petsc4py and mpi4py."""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import tempfile

import matplotlib.pyplot as plt
import numpy as np

from .. import mesh as M
from .. import viz
from ..fem.solver import petsc_available, solve
from ..model import DirichletBC, LoadCase, Material, NodalLoad
from ..opt.gradient import NLPOptions, run_nlp_topology
from ..opt.topology import TopologyProblem
from .advanced_benchmarks import _out
from .registry import benchmark

SKIP = {"metrics": {}, "criterion": "petsc4py and mpi4py not installed", "passed": None, "skipped": True}


def _ready() -> bool:
    if not petsc_available():
        return False
    try:
        import mpi4py  # noqa: F401
    except ImportError:
        return False
    return True


def _project(nx, ny, L, H, rmin, **dist):
    return {"name": "mbb_dist", "geometry": {"type": "rectangle", "L": L, "H": H,
                                             "groups": {"roller": {"bbox": [L, 0, L, 0]}, "load": {"bbox": [0, H, 0, H]}}},
            "material": {"E": 1.0, "nu": 0.3},
            "boundary_conditions": [{"set": "left", "components": [0]}, {"set": "roller", "components": [1]}],
            "loads": [{"type": "force", "set": "load", "vector": [0, -1]}],
            "optimization": {"type": "topology", "distributed": {"grid": [nx, ny], **dist}, "volfrac": 0.5,
                             "rmin": rmin, "max_iter": 200}}


@benchmark("opt_distributed", group="OPT", description=(
    "Fully distributed topology optimization (TopOpt_in_PETSc design: structured grid, distributed "
    "filter, multigrid CG and MMA with global sums): half MBB beam, 50% material. The distributed "
    "result is compared with AdaptOSOP's serial MMA optimizer on the same grid, its design is re-analysed with "
    "the serial direct solver, and the same project on 2 MPI ranks is compared with 1 rank."))
def distributed(level: str = "full", outdir=None):
    if not _ready():
        return SKIP
    from ..dist.project import run as drun
    nx, ny = (120, 40) if level == "full" else (60, 20)
    L, H = float(nx), float(ny)
    rmin = 2.0 * L / nx
    tmp = tempfile.mkdtemp(prefix="adaptosop_dist_")
    try:
        p = _project(nx, ny, L, H, rmin, rtol=1e-10)
        one = drun(p, os.path.join(tmp, "one"), verbose=False)["results"]
        from ..dist.output import read
        _, xd = read(os.path.join(tmp, "one", "design.pvtr"))
        # the same design analysed by the serial solver on AdaptOSOP's structured mesh
        m = M.structured_quad(nx, ny, L, H)
        ij = np.floor(m.nodes[m.elements].mean(axis=1) / (L / nx)).astype(int)
        xs = xd[ij[:, 0] + nx * ij[:, 1]]
        X = m.nodes
        roller = np.where((np.abs(X[:, 0] - L) < 1e-9) & (np.abs(X[:, 1]) < 1e-9))[0]
        load = np.where((np.abs(X[:, 0]) < 1e-9) & (np.abs(X[:, 1] - H) < 1e-9))[0]
        lc = LoadCase([DirichletBC(m.node_sets["left"], (0,)), DirichletBC(roller, (1,))],
                      [NodalLoad(load, np.array([0.0, -1.0]))])
        mat = Material(E=1.0, nu=0.3)
        c_check = solve(m, mat, lc, scale=1e-9 + (1 - 1e-9) * xs ** 3).compliance
        # AdaptOSOP's serial MMA optimizer on the same grid
        r = run_nlp_topology(TopologyProblem(m, mat, lc),
                             NLPOptions(solver="mma", constraints=[{"type": "volume", "limit": 0.5}], rmin=rmin))
        c_serial = r.responses["compliance"]
        c_dist = one["compliance"]
        metrics = {"grid": [nx, ny], "compliance_distributed": c_dist, "compliance_serial_mma": c_serial,
                   "difference_to_serial": c_dist / c_serial - 1.0,
                   "reanalysis_difference": abs(c_check / c_dist - 1.0),
                   "volume_fraction": one["volume_fraction"], "iterations": one["iterations"],
                   "serial_iterations": len(r.history), "mg_levels": one["distributed"]["mg_levels"]}
        ok = (metrics["reanalysis_difference"] < 1e-6 and abs(one["volume_fraction"] - 0.5) < 2e-3
              and abs(metrics["difference_to_serial"]) < 0.05)
        crit = ("serial re-analysis of the distributed design within 1e-6; volume 0.5; compliance within 5% of "
                "AdaptOSOP's serial MMA optimizer")
        two = None
        if shutil.which("mpiexec"):
            fp = os.path.join(tmp, "p.json")
            q = _project(nx, ny, L, H, rmin, rtol=1e-10)
            q["optimization"]["max_iter"] = 30
            json.dump(q, open(fp, "w"))
            cmd = ["mpiexec", "-n", "2"]
            if hasattr(os, "geteuid") and os.geteuid() == 0:
                cmd += ["--allow-run-as-root", "--oversubscribe"]
            env = {k: v for k, v in os.environ.items() if not k.startswith(("OMPI_", "PMIX_", "PMI_"))}
            runs = {}
            for name, pre in (("par", cmd), ("ser", [])):
                res = subprocess.run(pre + [sys.executable, "-m", "adaptosop.cli", "run", fp, "-o", os.path.join(tmp, name), "-q"],
                                     capture_output=True, text=True, timeout=1200, env=env)
                if res.returncode != 0:
                    runs = None
                    metrics["mpi_error"] = res.stderr[-500:]
                    break
                runs[name] = json.load(open(os.path.join(tmp, name, "results.json")))["results"]
            if runs:
                two = abs(runs["par"]["compliance"] / runs["ser"]["compliance"] - 1.0)
                metrics["two_ranks_difference"] = two
                ok = ok and two < 1e-6
                crit += "; 2 MPI ranks give the compliance of 1 rank within 1e-6 (30 iterations)"
            else:
                ok = False
        path = _out(outdir, "opt_distributed.png")
        if path:
            fig, ax = plt.subplots(1, 2, figsize=(11, 2.6))
            viz.plot_density(m, xs, ax=ax[0], title=f"distributed (adaptosop.dist): c = {c_dist:.4g}")
            viz.plot_density(m, r.xphys, ax=ax[1], title=f"serial MMA (adaptosop.opt.gradient): c = {c_serial:.4g}")
            fig.tight_layout()
            fig.savefig(path, dpi=150)
            plt.close(fig)
        return {"metrics": metrics, "figures": [path] if path else [], "passed": bool(ok), "criterion": crit}
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
