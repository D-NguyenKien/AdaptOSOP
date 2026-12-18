# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""MFEM as the FEM core (adaptosop.mfem_core): mesh transfer, project validation, and, where PyMFEM
is installed (pip install mfem mfem-mpich), the elasticity solve against AdaptOSOP's serial solver,
the PDE filter, the gradient and a short optimization."""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys

import numpy as np
import pytest

from adaptosop.mfem_core import available
from adaptosop.mfem_core.mesh import mfem_text

needs_mfem = pytest.mark.skipif(not available(), reason="PyMFEM (mfem.par) not installed")
LB = {"type": "l_bracket_3d", "L": 100, "a": 40, "pad": 8, "T": 10}


def _project(**opt):
    return {"name": "t", "geometry": LB, "mesh": {"h": 8.0}, "material": {"E": 70000, "nu": 0.3},
            "boundary_conditions": [{"set": "top", "components": [0, 1, 2]}],
            "loads": [{"type": "force", "set": "load", "vector": [0, -100, 0]}],
            "optimization": {"type": "topology", "distributed": {"backend": "mfem", **opt}, "volfrac": 0.3,
                             "rmin": 10.0, "max_iter": 6, "passive_solid": ["pad"]}}


def test_mfem_text_attributes():
    from adaptosop.mesh import generate
    m = generate(LB, 10.0)
    text, batt, ratt = mfem_text(m, ["top", "load"], {"pad": m.element_sets["pad"]})
    assert batt == {"top": 1, "load": 2} and ratt == {"pad": 2}
    lines = text.splitlines()
    ne = int(lines[lines.index("elements") + 1])
    assert ne == m.n_elements
    rows = np.array([list(map(int, s.split())) for s in lines[lines.index("elements") + 2:][:ne]])
    assert set(np.unique(rows[:, 0])) == {1, 2} and (rows[:, 1] == 4).all()    # tetrahedra
    assert (rows[:, 0] == 2).sum() == len(m.element_sets["pad"])
    nb = int(lines[lines.index("boundary") + 1])
    assert nb == len(m.facet_sets["top"]) + len(m.facet_sets["load"])
    with pytest.raises(KeyError):
        mfem_text(m, ["nope"])


def test_mfem_project_validation():
    from adaptosop.dist.project import backend, is_distributed, validate
    from adaptosop.workflow import validate_project
    p = _project(refine=1)
    assert is_distributed(p) and backend(p) == "mfem"
    assert validate(p) == []
    v = validate_project(p)
    assert v["valid"], v["errors"]
    assert v["mesh"]["n_elements"] == 8 * v["mesh"]["n_elements_serial"]
    bad = _project(grid=[10, 10, 10])
    assert any("unknown keys" in e for e in validate(bad))
    bad = _project()
    bad["loads"][0]["set"] = "pad"                       # an element set, not a boundary group
    assert any("boundary (facet) group" in e for e in validate_project(bad)["errors"])
    bad = _project()
    bad["optimization"]["distributed"]["backend"] = "fenics"
    assert any("'petsc' or 'mfem'" in e for e in validate(bad))


def _comm():
    from mpi4py import MPI
    return MPI.COMM_WORLD


@needs_mfem
@pytest.mark.parametrize("order", [1, 2])
def test_mfem_elasticity_matches_adaptosop(order, tmp_path):
    """Same tetrahedral mesh, supports and load: MFEM gives AdaptOSOP's serial compliance."""
    from adaptosop.fem.solver import assemble_loads, solve
    from adaptosop.mesh import generate, quadratic
    from adaptosop.mfem_core.elasticity import Elasticity
    from adaptosop.mfem_core.mesh import par_mesh
    from adaptosop.model import DirichletBC, LoadCase, Material, TractionLoad
    m = generate(LB, 8.0)
    m2 = m if order == 1 else quadratic(m)
    fac = m2.facet_sets["load"]
    area = -assemble_loads(m2, LoadCase([], [TractionLoad(fac, np.array([0, -1.0, 0]))])).reshape(-1, 3)[:, 1].sum()
    lc = LoadCase([DirichletBC(m2.node_sets["top"], (0, 1, 2))], [TractionLoad(fac, np.array([0, -100.0 / area, 0]))])
    ref = solve(m2, Material(E=70000, nu=0.3), lc).compliance
    pm, batt, _, _ = par_mesh(_comm(), m, ["top", "load"], None, str(tmp_path))
    el = Elasticity(_comm(), pm, 70000, 0.3, [(batt["top"], (0, 1, 2))], [(batt["load"], (0, -100.0, 0))],
                    order=order, rtol=1e-12)
    assert el.boundary_measure(batt["load"]) == pytest.approx(area, rel=1e-10)
    c = el.solve(np.ones(el.ne))
    assert c == pytest.approx(ref, rel=1e-8)
    assert el.element_energy().sum() == pytest.approx(c, rel=1e-8)
    # traction given per area: the same load
    el2 = Elasticity(_comm(), pm, 70000, 0.3, [(batt["top"], (0, 1, 2))],
                     [(batt["load"], (0, -100.0 / area, 0), "traction")], order=order, rtol=1e-12)
    assert el2.solve(np.ones(el.ne)) == pytest.approx(ref, rel=1e-8)


@needs_mfem
def test_mfem_filter_and_gradient(tmp_path):
    from adaptosop.mesh import generate
    from adaptosop.mfem_core.elasticity import Elasticity
    from adaptosop.mfem_core.filter import PDEFilter
    from adaptosop.mfem_core.mesh import par_mesh
    pm, batt, _, _ = par_mesh(_comm(), generate(LB, 8.0), ["top", "load"], None, str(tmp_path))
    el = Elasticity(_comm(), pm, 1.0, 0.3, [(batt["top"], (0, 1, 2))], [(batt["load"], (0, -100.0, 0))],
                    rtol=1e-13)
    f = PDEFilter(_comm(), pm, el.l2, el.volume, 12.0, rtol=1e-13)
    assert np.abs(f.apply(np.ones(el.ne)) - 1).max() < 1e-9          # constants are kept
    rng = np.random.default_rng(1)
    a, b = rng.random(el.ne), rng.random(el.ne)
    assert np.dot(f.apply(a), b) == pytest.approx(np.dot(a, f.chain(b)), rel=1e-10)   # chain = transpose
    p, emin = 3.0, 1e-9

    def comp(rho):
        xp = f.apply(rho)
        return el.solve(emin + (1 - emin) * xp ** p), xp
    rho = 0.2 + 0.7 * rng.random(el.ne)
    _, xp = comp(rho)
    dc = f.chain(-p * (1 - emin) * xp ** (p - 1) * el.element_energy())
    d = rng.standard_normal(el.ne)
    h = 1e-5
    fd = (comp(rho + h * d)[0] - comp(rho - h * d)[0]) / (2 * h)
    assert np.dot(dc, d) == pytest.approx(fd, rel=1e-5)


@needs_mfem
def test_mfem_project_run(tmp_path):
    """A short run through the workflow on one process: results, ParaView output, passive pad."""
    from adaptosop.workflow import run_project
    p = _project()
    p["optimization"]["export"] = True
    s = run_project(p, str(tmp_path), verbose=False)
    r = s["results"]
    assert r["distributed"]["backend"] == "mfem" and r["iterations"] == 6
    assert r["volume_fraction"] == pytest.approx(0.3, abs=0.01)
    hist = [h["compliance"] for h in r["history"]]
    assert hist[-1] < hist[0]
    assert os.path.exists(tmp_path / "design" / "design.pvd") and os.path.exists(tmp_path / "results.json")
    assert os.path.exists(tmp_path / "design.stl")
    assert r["distributed"]["cg_iterations_mean"] < 100


@needs_mfem
@pytest.mark.skipif(shutil.which("mpiexec") is None, reason="mpiexec not found")
def test_mfem_two_ranks_match_one(tmp_path):
    """The same project on 2 MPI ranks gives the 1-rank history."""
    p = _project()
    path = tmp_path / "p.json"
    path.write_text(json.dumps(p))
    hist = []
    for n in (1, 2):
        out = tmp_path / f"r{n}"
        cmd = ["mpiexec", "-n", str(n), sys.executable, "-m", "adaptosop", "run", str(path), "-o", str(out), "-q"]
        subprocess.run(cmd, check=True, timeout=600, capture_output=True)
        hist.append([h["compliance"] for h in json.loads((out / "results.json").read_text())["results"]["history"]])
    np.testing.assert_allclose(hist[1], hist[0], rtol=1e-5)
