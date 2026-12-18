# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Fully distributed topology optimization (adaptosop.dist): the distributed solve against the
serial solver, the filter, the MMA reductions, project files, and runs on 2 MPI ranks."""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys

import numpy as np
import pytest

from adaptosop.fem.solver import petsc_available

pytestmark = pytest.mark.skipif(not petsc_available(), reason="petsc4py not installed")


def _mpi4py():
    try:
        import mpi4py  # noqa: F401
    except ImportError:
        return False
    return True


needs_mpi4py = pytest.mark.skipif(not _mpi4py(), reason="mpi4py not installed")


def _comm():
    from petsc4py import PETSc
    return PETSc.COMM_WORLD


@needs_mpi4py
@pytest.mark.parametrize("dim", [2, 3])
@pytest.mark.parametrize("pc", ["mg", "gamg"])
def test_distributed_solve_matches_serial(dim, pc):
    """Same grid, densities and load: the distributed CG/multigrid solve gives the serial
    compliance (AdaptOSOP's direct solver on the structured mesh)."""
    from adaptosop.dist.grid import Grid, element_matrix
    from adaptosop.dist.solver import Solver
    from adaptosop.fem.solver import solve
    from adaptosop.mesh import structured_hex, structured_quad
    from adaptosop.model import DirichletBC, LoadCase, Material, TractionLoad
    mat = Material(E=1.0, nu=0.3)
    nel, size = ((16, 8), (2.0, 1.0)) if dim == 2 else ((8, 4, 4), (2.0, 1.0, 1.0))
    g = Grid(_comm(), nel, size)
    Ke = element_matrix(g.h, mat)

    def dens(ijk):
        return 0.2 + 0.8 * (np.sin(ijk[:, 0] * 0.7) + np.cos(ijk[:, 1] * 1.3) + 1.5) / 3.5

    s = Solver(g, Ke, [(g.select(g.face_box("xmin")), tuple(range(dim)))], pc=pc, rtol=1e-12)
    s.assemble(dens(g.e_ijk) ** 3)
    F, U = g.da.createGlobalVec(), g.da.createGlobalVec()
    F.set(0.0)
    U.set(0.0)
    sel = g.select(g.face_box("xmax"))
    from petsc4py import PETSc
    rows = g.da.getLGMap().apply((sel.local * dim + dim - 1).astype(PETSc.IntType))
    F.setValues(rows, -sel.weight / sel.weight.sum())
    F.assemble()
    s.solve(F, U)
    c = F.dot(U)
    s.destroy()
    if dim == 2:
        m = structured_quad(*nel, *size)
        ijk = np.floor(m.nodes[m.elements].mean(axis=1) / g.h).astype(int)
        tr = np.array([0.0, -1.0])
    else:
        m = structured_hex(*nel, *size)
        ijk = np.floor(m.nodes[m.elements].mean(axis=1) / g.h).astype(int)
        tr = np.array([0.0, 0.0, -1.0])
    lc = LoadCase([DirichletBC(m.node_sets["left"], tuple(range(dim)))], [TractionLoad(m.facet_sets["right"], tr)])
    ref = solve(m, mat, lc, scale=dens(ijk) ** 3).compliance
    assert c == pytest.approx(ref, rel=1e-8)


@needs_mpi4py
def test_filter_is_normalised_and_chain_is_its_transpose():
    from adaptosop.dist.filter import DensityFilter
    from adaptosop.dist.grid import Grid
    g = Grid(_comm(), (12, 6, 6), (2.0, 1.0, 1.0), filter_width=2)
    f = DensityFilter(g, 2.0 * g.h[0])
    assert np.allclose(f.apply(np.ones(g.ne_local)), 1.0)
    rng = np.random.default_rng(0)
    x, y = rng.random(g.ne_local), rng.random(g.ne_local)
    assert np.dot(f.apply(x), y) == pytest.approx(np.dot(x, f.chain(y)), rel=1e-12)
    f.destroy()


def test_mma_with_split_variables_matches_mma():
    """MMA on a vector split into two parts, with the sums added over the parts, takes the same
    step as MMA on the whole vector (what every MPI rank does)."""
    from adaptosop.opt.mma import MMA
    rng = np.random.default_rng(3)
    n = 40
    x = rng.uniform(0.2, 0.8, n)
    df0, dg = rng.normal(size=n), rng.uniform(0.5, 1.5, (1, n)) / n
    ref = MMA(np.zeros(n), np.ones(n), 1).step(x, 1.0, df0, np.array([0.1]), dg)
    # the two "ranks" run in lockstep: each sum is the sum of both parts
    parts = [slice(0, 17), slice(17, n)]
    pending = {}

    import threading
    barrier = threading.Barrier(2)
    out = [None, None]

    def run(k):
        def allsum(a):
            a = np.atleast_1d(np.asarray(a, float))
            pending.setdefault(threading.get_ident(), []).append(a)
            mine = pending[threading.get_ident()]
            barrier.wait()
            other = [v for t, v in pending.items() if t != threading.get_ident()][0]
            res = mine[-1] + other[len(mine) - 1]
            barrier.wait()
            return res
        sl = parts[k]
        m = MMA(np.zeros(sl.stop - sl.start), np.ones(sl.stop - sl.start), 1, allsum=allsum, n_global=n)
        out[k] = m.step(x[sl], 1.0, df0[sl], np.array([0.1]), dg[:, sl])

    th = [threading.Thread(target=run, args=(k,)) for k in range(2)]
    for t in th:
        t.start()
    for t in th:
        t.join()
    assert np.allclose(np.r_[out[0], out[1]], ref, atol=1e-8)


def _mbb(h=2.0, **opt):
    o = {"type": "topology", "distributed": True, "volfrac": 0.5, "rmin": 2.5 * h, "max_iter": 40}
    o.update(opt)
    return {"name": "mbb", "geometry": {"type": "rectangle", "L": 96.0, "H": 32.0,
                                        "groups": {"roller": {"bbox": [96, 0, 96, 0]}, "load": {"bbox": [0, 32, 0, 32]}}},
            "mesh": {"h": h}, "material": {"E": 1.0, "nu": 0.3},
            "boundary_conditions": [{"set": "left", "components": [0]}, {"set": "roller", "components": [1]}],
            "loads": [{"type": "force", "set": "load", "vector": [0, -1]}], "optimization": o}


@needs_mpi4py
def test_distributed_project_single_process(tmp_path):
    from adaptosop.workflow import run_project, validate_project
    p = _mbb()
    v = validate_project(p)
    assert v["valid"] and v["mesh"]["grid"] == [48, 16]
    s = run_project(p, str(tmp_path))
    r = s["results"]
    assert r["volume_fraction"] == pytest.approx(0.5, abs=2e-3)
    c = [h["compliance"] for h in r["history"]]
    assert r["compliance"] < 0.5 * c[0]
    for f in ("results.json", "design.pvtr", "design.png", "design_pieces/design_0.vtr"):
        assert (tmp_path / f).exists(), f
    assert r["distributed"]["ranks"] == 1 and r["distributed"]["mg_levels"] >= 2


def test_distributed_validation_errors():
    from adaptosop.workflow import validate_project
    p = _mbb()
    p["geometry"] = {"type": "l_bracket", "L": 100, "a": 40}
    assert not validate_project(p)["valid"]
    p = _mbb(objective="max_von_mises")
    assert any("compliance" in e for e in validate_project(p)["errors"])
    p = _mbb()
    p["loads"][0]["set"] = "nowhere"
    assert any("nowhere" in e for e in validate_project(p)["errors"])
    p = _mbb()
    p["optimization"]["distributed"] = {"grid": [48, 16], "colour": 1}
    assert any("colour" in e for e in validate_project(p)["errors"])


def _mpi_ready():
    return shutil.which("mpiexec") is not None and _mpi4py()


@pytest.mark.skipif(not _mpi_ready(), reason="needs mpiexec and mpi4py")
def test_two_ranks_match_one(tmp_path):
    """The same project on 2 MPI ranks and on 1 process: same design history (up to the CG
    tolerance) and one VTK piece per rank."""
    p = _mbb(max_iter=15)
    p["optimization"]["distributed"] = {"rtol": 1e-10}
    fp = tmp_path / "p.json"
    fp.write_text(json.dumps(p))
    cmd = ["mpiexec", "-n", "2"]
    if hasattr(os, "geteuid") and os.geteuid() == 0:
        cmd += ["--allow-run-as-root", "--oversubscribe"]
    env = {k: v for k, v in os.environ.items() if not k.startswith(("OMPI_", "PMIX_", "PMI_"))}
    runs = {}
    for name, pre in (("par", cmd), ("ser", [])):
        r = subprocess.run(pre + [sys.executable, "-m", "adaptosop.cli", "run", str(fp), "-o", str(tmp_path / name), "-q"],
                           capture_output=True, text=True, timeout=600, env=env)
        assert r.returncode == 0, r.stderr[-2000:]
        runs[name] = json.loads((tmp_path / name / "results.json").read_text())["results"]
    assert runs["par"]["distributed"]["ranks"] == 2
    assert len(runs["par"]["distributed"]["elements_per_rank"]) == 2
    assert runs["par"]["compliance"] == pytest.approx(runs["ser"]["compliance"], rel=1e-6)
    assert (tmp_path / "par" / "design_pieces" / "design_1.vtr").exists()
