# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Benchmark of MFEM as the FEM core (adaptosop.mfem_core): the 2D bracket optimized on its
unstructured triangle mesh, re-analysed with AdaptOSOP's serial solver, compared with AdaptOSOP's serial MMA
optimizer on the same mesh, and on 2 MPI ranks against 1. Skipped without PyMFEM."""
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
from ..fem.solver import assemble_loads, solve
from ..model import DirichletBC, LoadCase, Material, TractionLoad
from ..opt.gradient import NLPOptions, run_nlp_topology
from ..opt.topology import TopologyProblem
from .advanced_benchmarks import _out
from .registry import benchmark

SKIP = {"metrics": {}, "criterion": "PyMFEM (pip install mfem mfem-mpich) not installed", "passed": None,
        "skipped": True}


def _project(h, max_iter, **dist):
    return {"name": "bracket_mfem", "geometry": {"type": "bracket"}, "mesh": {"h": h},
            "material": {"E": 70000, "nu": 0.33, "thickness": 8.0},
            "boundary_conditions": [{"set": ["bolt1", "bolt2"], "components": [0, 1]}],
            "loads": [{"type": "force", "set": "load", "vector": [0, -1000]}],
            "optimization": {"type": "topology", "distributed": {"backend": "mfem", **dist}, "volfrac": 0.4,
                             "rmin": 3.0, "max_iter": max_iter, "tol": 0.001, "ftol": 1e-6,
                             "passive_solid": ["rings"]}}


@benchmark("opt_mfem", group="OPT", description=(
    "MFEM as the FEM core (adaptosop.mfem_core): the 2D bracket optimized on its unstructured triangle mesh "
    "(PDE filter, BoomerAMG-preconditioned CG, MMA with global sums). The MFEM design is re-analysed with "
    "AdaptOSOP's serial direct solver, compared with AdaptOSOP's serial MMA optimizer (density filter) on the same "
    "mesh, and the same project on 2 MPI ranks is compared with 1 rank."))
def mfem_bracket(level: str = "full", outdir=None):
    from ..mfem_core import available
    if not available():
        return SKIP
    from mpi4py import MPI

    from ..dist.topopt import DistOptions
    from ..mfem_core.mesh import par_mesh
    from ..mfem_core.topopt import optimize
    h = 1.5 if level == "full" else 2.5
    max_iter = 300 if level == "full" else 120
    tmp = tempfile.mkdtemp(prefix="adaptosop_mfem_")
    try:
        m = M.generate({"type": "bracket"}, h)
        mat = Material(E=70000, nu=0.33, thickness=8.0)
        comm = MPI.COMM_SELF
        pm, batt, ratt, _ = par_mesh(comm, m, ["bolt1", "bolt2", "load"], {"rings": m.element_sets["rings"]}, tmp)
        o = DistOptions(volfrac=0.4, rmin=3.0, max_iter=max_iter, tol=0.001, ftol=1e-6, rtol=1e-10, verbose=False)
        res, el, xp = optimize(comm, pm, 70000.0, 0.33, [(batt["bolt1"], (0, 1)), (batt["bolt2"], (0, 1))],
                               [(batt["load"], (0, -1000.0))], o, thickness=8.0, passive={ratt["rings"]: 1.0})
        # the MFEM design analysed by AdaptOSOP's serial solver (same mesh, same uniform traction)
        fac = m.facet_sets["load"]
        area = -assemble_loads(m, LoadCase([], [TractionLoad(fac, np.array([0, -1.0]))])).reshape(-1, 2)[:, 1].sum()
        lc = LoadCase([DirichletBC(np.union1d(m.node_sets["bolt1"], m.node_sets["bolt2"]), (0, 1))],
                      [TractionLoad(fac, np.array([0, -1000.0 / area / mat.thickness]))])
        c_check = solve(m, mat, lc, scale=1e-9 + (1 - 1e-9) * xp ** 3).compliance
        r = run_nlp_topology(TopologyProblem(m, mat, lc, passive_solid=m.element_sets["rings"]),
                             NLPOptions(solver="mma", constraints=[{"type": "volume", "limit": 0.4}], rmin=3.0))
        c_serial, c_mfem = r.responses["compliance"], res.compliance
        metrics = {"elements": m.n_elements, "compliance_mfem": c_mfem, "compliance_serial_mma": c_serial,
                   "difference_to_serial": c_mfem / c_serial - 1.0, "reanalysis_difference": abs(c_check / c_mfem - 1),
                   "volume_fraction": res.volume, "iterations": res.iterations, "serial_iterations": len(r.history),
                   "cg_iterations_mean": res.stats["cg_iterations_mean"]}
        ok = (metrics["reanalysis_difference"] < 1e-6 and abs(res.volume - 0.4) < 2e-3
              and abs(metrics["difference_to_serial"]) < 0.08)
        crit = ("AdaptOSOP's serial re-analysis of the MFEM design within 1e-6; volume 0.4; compliance within 8% of AdaptOSOP's "
                "serial MMA optimizer (PDE filter against density filter)")
        if shutil.which("mpiexec"):
            fp = os.path.join(tmp, "p.json")
            json.dump(_project(h, 30, rtol=1e-10), open(fp, "w"))
            env = {k: v for k, v in os.environ.items() if not k.startswith(("OMPI_", "PMIX_", "PMI_"))}
            runs = {}
            for n in (1, 2):
                out = os.path.join(tmp, f"r{n}")
                res_ = subprocess.run(["mpiexec", "-n", str(n), sys.executable, "-m", "adaptosop.cli", "run", fp, "-o", out,
                                       "-q"], capture_output=True, text=True, timeout=1200, env=env)
                if res_.returncode != 0:
                    metrics["mpi_error"] = res_.stderr[-500:]
                    runs = None
                    break
                runs[n] = json.load(open(os.path.join(out, "results.json")))["results"]["compliance"]
            if runs:
                metrics["two_ranks_difference"] = abs(runs[2] / runs[1] - 1)
                ok = ok and metrics["two_ranks_difference"] < 1e-6
                crit += "; 2 MPI ranks give the compliance of 1 rank within 1e-6 (30 iterations)"
            else:
                ok = False
        path = _out(outdir, "opt_mfem.png")
        if path:
            fig, ax = plt.subplots(1, 2, figsize=(11, 3.0))
            viz.plot_density(m, xp, ax=ax[0], title=f"MFEM core (adaptosop.mfem_core): c = {c_mfem:.4g}")
            viz.plot_density(m, r.xphys, ax=ax[1], title=f"serial MMA (adaptosop.opt.gradient): c = {c_serial:.4g}")
            fig.tight_layout()
            fig.savefig(path, dpi=150)
            plt.close(fig)
        return {"metrics": metrics, "figures": [path] if path else [], "passed": bool(ok), "criterion": crit}
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
