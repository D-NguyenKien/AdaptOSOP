# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Topology optimization coupled with heat conduction, thermal stress and hyperelasticity."""
import numpy as np
import pytest

from adaptosop import mesh as M
from adaptosop.fem.nonlinear import NonlinearOptions, solve_hyperelastic
from adaptosop.fem.thermal import Convection, FixedTemperature, HeatSource, ThermalCase, solve_heat, solve_thermal_stress
from adaptosop.model import DirichletBC, LoadCase, Material, NodalLoad
from adaptosop.opt.coupled import CoupledPhysics, HyperelasticModel, make_model
from adaptosop.opt.gradient import NLPOptions, nlp_gradient_check, run_nlp_topology
from adaptosop.opt.topology import TopologyProblem
from adaptosop.workflow import run_project, validate_project


def _setup():
    m = M.structured_quad(12, 8, 3.0, 2.0)
    mat = Material(E=1.0, nu=0.3, k=1.0, alpha=1e-2)
    lc = LoadCase([DirichletBC(m.node_sets["left"], (0, 1))],
                  [NodalLoad(m.node_sets["right"][:1], np.array([0.0, -0.02]))])
    x = np.random.default_rng(1).uniform(0.2, 0.9, m.n_elements)
    return m, mat, lc, x


def _vol(obj, *extra):
    return NLPOptions(objective=obj, constraints=[{"type": "volume", "limit": 0.4}, *extra], rmin=0.4)


def test_heat_gradient_and_solid_value():
    m, mat, lc, x = _setup()
    sink = m.node_sets["left"][3:6]
    for th in (ThermalCase([FixedTemperature(sink, 0.0)], [HeatSource(1.0)]),
               ThermalCase([FixedTemperature(sink, 3.0)], [HeatSource(1.0), Convection(m.facet_sets["top"], 0.5, 1.0)])):
        p = TopologyProblem(m, mat, lc, physics=CoupledPhysics("heat", thermal=th))
        assert nlp_gradient_check(p, _vol("thermal_compliance"), x, 6) < 1e-6
        # the solid design is the plain conduction problem
        r = make_model(p, _vol("thermal_compliance")).evaluate(np.ones(m.n_elements))
        T = solve_heat(m, mat, th).T
        assert np.allclose(r["T"], T, atol=1e-10)


def test_thermoelastic_gradients_and_solid_value():
    m, mat, lc, x = _setup()
    p = TopologyProblem(m, mat, lc, physics=CoupledPhysics("thermal_stress", temperature=2.0, T_ref=0.5))
    assert nlp_gradient_check(p, _vol("compliance"), x, 6) < 1e-6
    r = make_model(p, _vol("compliance")).evaluate(np.ones(m.n_elements))
    rs = solve_thermal_stress(m, mat, lc, np.full(m.n_nodes, 2.0), 0.5)
    assert r["compliance"] == pytest.approx(rs.compliance, rel=1e-10)
    # temperature solved on the design: also the coupling term and a thermal compliance constraint
    th = ThermalCase([FixedTemperature(m.node_sets["left"][3:6], 3.0)],
                     [HeatSource(1.0), Convection(m.facet_sets["top"], 0.5, 1.0)])
    p = TopologyProblem(m, mat, lc, physics=CoupledPhysics("thermal_stress", thermal=th, T_ref=0.5))
    o = NLPOptions(objective="compliance", constraints=[{"type": "volume", "limit": 0.4},
                                                        {"type": "thermal_compliance", "limit": 5.0}],
                   rmin=0.4, penal_th=2.0)
    assert nlp_gradient_check(p, o, x, 6) < 1e-6


def test_hyperelastic_gradient_and_solid_value():
    m, mat, lc, x = _setup()
    ph = CoupledPhysics("hyperelastic", nonlinear=NonlinearOptions(n_steps=4, tol=1e-12))
    p = TopologyProblem(m, mat, lc, physics=ph)
    assert nlp_gradient_check(p, _vol("compliance"), x, 6) < 1e-6
    x2 = x.copy()                                           # soft island below the threshold
    x2[[i * 8 + j for i in range(4, 9) for j in range(5, 8)]] = 0.003
    assert nlp_gradient_check(p, _vol("compliance"), x2, 6, h=1e-7) < 1e-5
    # solid design: the plain hyperelastic analysis
    r = HyperelasticModel(p, ph, 3.0, 1e-9).evaluate(np.ones(m.n_elements))
    ref = solve_hyperelastic(m, mat, lc, NonlinearOptions(n_steps=4, tol=1e-12))
    F = HyperelasticModel(p, ph, 3.0, 1e-9).loads.cases[0][1]
    assert r["compliance"] == pytest.approx(float(F @ ref.u[-1]), rel=1e-8)


def test_nonlinear_design_differs_from_linear():
    """Clamped-clamped beam with a large mid-span load (Buhl et al. 2000): the linear design is
    an arch that cannot carry the load in the nonlinear analysis; the nonlinear design can."""
    m = M.structured_quad(40, 10, 4.0, 1.0)
    top = m.node_sets["top"]
    tip = top[np.argsort(np.abs(m.nodes[top, 0] - 2.0))[:3]]
    mat = Material(E=1.0, nu=0.3, plane="strain")

    def lc(P):
        return LoadCase([DirichletBC(m.node_sets["left"], (0, 1)), DirichletBC(m.node_sets["right"], (0, 1))],
                        [NodalLoad(tip, np.array([0.0, -P]))])
    o = NLPOptions(objective="compliance", constraints=[{"type": "volume", "limit": 0.3}], rmin=0.16, solver="mma")
    lin = run_nlp_topology(TopologyProblem(m, mat, lc(1e-6), physics=CoupledPhysics("hyperelastic")), o)
    nl = run_nlp_topology(TopologyProblem(m, mat, lc(0.01), physics=CoupledPhysics("hyperelastic")), o)
    assert nl.responses["load_factor"] == 1.0 and nl.feasible
    pN = TopologyProblem(m, mat, lc(0.01), physics=CoupledPhysics("hyperelastic"))
    lin_cap = HyperelasticModel(pN, pN.physics, 3.0, 1e-9).max_load_factor(lin.xphys)
    assert lin_cap < 0.95
    assert any("load_factor" in h.get("outer_summary", {}) for h in nl.history)


def _heat_project():
    return {
        "name": "heat",
        "geometry": {"type": "rectangle", "L": 1.0, "H": 1.0, "split": [[0, 0.4, 0, 0.6]],
                     "groups": {"sink": {"bbox": [0, 0.4, 0, 0, 0.6, 0]}}},
        "mesh": {"h": 0.05, "quad": True},
        "material": {"E": 1.0, "nu": 0.3, "k": 1.0},
        "thermal": {"temperatures": [{"set": "sink", "value": 0.0}], "loads": [{"type": "source", "Q": 1.0}]},
        "analysis": {"type": "heat"},
        "optimization": {"type": "topology", "volfrac": 0.3, "rmin": 0.08, "adaptive": False, "outer": 2},
    }


def test_heat_project_runs(tmp_path):
    p = _heat_project()
    v = validate_project(p)
    assert v["valid"], v["errors"]
    assert v["mesh"]["node_sets"]["sink"] > 2
    s = run_project(p, str(tmp_path), verbose=False)
    r = s["results"]
    assert r["objective"] == "thermal_compliance" and r["feasible"]
    # far better than the uniform design of the same volume
    from adaptosop.physics_workflow import build_physics
    from adaptosop.workflow import build_material, build_mesh
    mesh = build_mesh(p)
    prob = TopologyProblem(mesh, build_material(p), LoadCase(), physics=build_physics(p, mesh))
    uniform = make_model(prob, _vol("thermal_compliance")).evaluate(np.full(mesh.n_elements, 0.3))
    assert r["thermal_compliance"] < 0.2 * uniform["thermal_compliance"]


def test_coupled_validation_messages():
    p = _heat_project()
    p["optimization"]["method"] = "simp"
    assert any("gradient-based method" in e for e in validate_project(p)["errors"])
    p = _heat_project()
    p["optimization"]["objective"] = "compliance"
    assert any("not available" in e for e in validate_project(p)["errors"])
    p = _heat_project()
    p["analysis"] = {"type": "nonlinear", "model": "plastic"}
    p["material"]["sigma_y"] = 1.0
    assert any("cannot be combined" in e for e in validate_project(p)["errors"])
    p = _heat_project()
    p["analysis"] = {"type": "static"}
    p["optimization"]["objective"] = "thermal_compliance"
    p["boundary_conditions"] = [{"set": "left"}]
    p["loads"] = [{"type": "force", "set": "right", "vector": [0, -1]}]
    assert any("thermal_compliance needs" in e for e in validate_project(p)["errors"])


def test_adaptive_thermal_stress_project(tmp_path):
    """Adaptive mesh with a coupled analysis; the final temperature and displacement are written."""
    p = {
        "name": "thermo",
        "geometry": {"type": "rectangle", "L": 2.0, "H": 1.0, "split": [[0.9, 0, 1.1, 0]],
                     "groups": {"load": {"bbox": [0.9, 0, 0, 1.1, 0, 0]}}},
        "mesh": {"h": 0.1},
        "material": {"E": 1.0, "nu": 0.3, "alpha": 1e-3, "k": 1.0},
        "boundary_conditions": [{"set": ["left", "right"], "components": [0, 1]}],
        "loads": [{"type": "force", "set": "load", "vector": [0, -1e-3]}],
        "thermal": {"temperatures": [{"set": "left", "value": 1.0}], "loads": [{"type": "source", "Q": 1.0}]},
        "analysis": {"type": "thermal_stress"},
        "optimization": {"type": "topology", "volfrac": 0.4, "rmin": 0.15, "outer": 2,
                         "constraints": [{"type": "thermal_compliance", "limit": 100.0}],
                         "adaptive": {"cycles": 1, "iters_per_cycle": 2}},
    }
    v = validate_project(p)
    assert v["valid"], v["errors"]
    r = run_project(p, str(tmp_path), verbose=False)["results"]
    assert r["adaptive_mesh"]["used"] and len(r["cycles"]) == 2
    assert r["max_temperature"] > 1.0 and r["max_displacement"] > 0
    assert {c["type"] for c in r["constraints"]} == {"volume", "thermal_compliance"}
    text = open(tmp_path / "results.vtu").read()
    assert "temperature" in text and "displacement" in text
