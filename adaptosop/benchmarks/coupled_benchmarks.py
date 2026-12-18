# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Benchmarks of topology optimization coupled with heat conduction, thermal stress and
geometrically nonlinear (hyperelastic) analysis (adaptosop.opt.coupled).

Each benchmark checks the adjoint sensitivities against finite differences and a physical
property of the optimized design that the linear (uncoupled) optimization does not have."""
from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np

from .. import mesh as M
from .. import viz
from ..fem.nonlinear import NonlinearOptions
from ..fem.thermal import FixedTemperature, HeatSource, ThermalCase
from ..model import DirichletBC, LoadCase, Material, NodalLoad
from ..opt.coupled import CoupledPhysics, HyperelasticModel, make_model
from ..opt.gradient import NLPOptions, nlp_gradient_check, run_nlp_topology
from ..opt.topology import TopologyProblem
from .advanced_benchmarks import _out
from .registry import benchmark


def _opts(obj, vol, rmin, **kw):
    return NLPOptions(objective=obj, constraints=[{"type": "volume", "limit": vol}], rmin=rmin, solver="mma", **kw)


def _density(ax, mesh, x, title):
    viz.plot_density(mesh, x, ax=ax, title=title)


@benchmark("opt_heat_conduction", group="OPT", description=(
    "Volume-to-point heat conduction (Gersborg-Hansen et al. 2006): a square with uniform heat "
    "generation and a sink in the middle of one edge; 30% of a conductor (void conductivity 0.001) "
    "minimizes the thermal compliance. Adjoint sensitivities checked by finite differences; the "
    "design is compared with the uniform distribution of the same material."))
def heat_conduction(level: str = "full", outdir=None):
    n = 60 if level == "full" else 30
    m = M.structured_quad(n, n, 1.0, 1.0)
    left = m.node_sets["left"]
    sink = left[np.abs(m.nodes[left, 1] - 0.5) <= 0.05 + 1e-9]
    mat = Material(E=1.0, nu=0.3, k=1.0)
    th = ThermalCase([FixedTemperature(sink, 0.0)], [HeatSource(1.0)])
    prob = TopologyProblem(m, mat, LoadCase(), physics=CoupledPhysics("heat", thermal=th))
    o = _opts("thermal_compliance", 0.3, 1.8 / n)
    x_chk = np.random.default_rng(0).uniform(0.2, 0.9, m.n_elements)
    grad_err = nlp_gradient_check(prob, o, x_chk, 6)
    r = run_nlp_topology(prob, o)
    model = make_model(prob, o)
    uni = model.evaluate(np.full(m.n_elements, 0.3))["thermal_compliance"]
    ev = model.evaluate(r.xphys)
    ratio = r.objective_value / uni
    path = _out(outdir, "opt_heat_conduction.png")
    if path:
        fig, ax = plt.subplots(1, 2, figsize=(10, 4.6))
        _density(ax[0], m, r.xphys, f"design: thermal compliance {r.objective_value:.3g}\n"
                                    f"({ratio:.3f} x uniform material)")
        viz.plot_field(m, ev["T"], ax=ax[1], cmap="inferno", title="temperature (sink at the left edge)")
        fig.tight_layout()
        fig.savefig(path, dpi=150)
        plt.close(fig)
    ok = grad_err < 1e-6 and r.feasible and ratio < 0.1
    return {"metrics": {"gradient_error": grad_err, "thermal_compliance": r.objective_value,
                        "uniform_thermal_compliance": uni, "ratio_to_uniform": ratio,
                        "volume_fraction": r.responses["volume_fraction"], "max_temperature": float(ev["T"].max()),
                        "grayness": r.grayness, "outer_loops": sum(1 for h in r.history if "outer_summary" in h)},
            "figures": [path] if path else [], "passed": bool(ok),
            "criterion": "adjoint gradient within 1e-6 of central differences; volume constraint met; thermal "
                         "compliance below 0.1 x that of the uniform 30% material"}


@benchmark("opt_thermoelastic", group="OPT", description=(
    "Thermoelastic compliance (Gao & Zhang 2010): a beam clamped at both ends with a mid-span load and a "
    "uniform temperature rise, 40% material. The design optimized with the thermal load is compared with "
    "the design optimized for the mechanical load alone, both analysed with the thermal load; adjoint "
    "sensitivities (uniform and conduction-coupled temperature) checked by finite differences."))
def thermoelastic(level: str = "full", outdir=None):
    nx, ny = (80, 40) if level == "full" else (40, 20)
    m = M.structured_quad(nx, ny, 2.0, 1.0)
    bot = m.node_sets["bottom"]
    mid = bot[np.argmin(np.abs(m.nodes[bot, 0] - 1.0))]
    mat = Material(E=1.0, nu=0.3, alpha=1e-3, k=1.0)
    lc = LoadCase([DirichletBC(np.r_[m.node_sets["left"], m.node_sets["right"]], (0, 1))],
                  [NodalLoad(np.array([mid]), np.array([0.0, -1e-3]))])
    o = _opts("compliance", 0.4, 2.0 / ny)
    x_chk = np.random.default_rng(0).uniform(0.2, 0.9, m.n_elements)
    hot = TopologyProblem(m, mat, lc, physics=CoupledPhysics("thermal_stress", temperature=1.0))
    th = ThermalCase([FixedTemperature(m.node_sets["left"], 1.0), FixedTemperature(m.node_sets["right"], 0.0)],
                     [HeatSource(1.0)])
    cond = TopologyProblem(m, mat, lc, physics=CoupledPhysics("thermal_stress", thermal=th))
    grad_err = max(nlp_gradient_check(hot, o, x_chk, 6), nlp_gradient_check(cond, o, x_chk, 6))
    cold = TopologyProblem(m, mat, lc, physics=CoupledPhysics("thermal_stress", temperature=0.0))
    r_cold = run_nlp_topology(cold, o)
    r_hot = run_nlp_topology(hot, o)
    model = make_model(hot, o)
    c_cold_hot = model.evaluate(r_cold.xphys)["compliance"]     # mechanical design under the thermal load
    c_hot = model.evaluate(r_hot.xphys)["compliance"]
    path = _out(outdir, "opt_thermoelastic.png")
    if path:
        fig, ax = plt.subplots(2, 1, figsize=(7, 7.2))
        _density(ax[0], m, r_cold.xphys, f"optimized without heating: compliance when heated {c_cold_hot:.3g}")
        _density(ax[1], m, r_hot.xphys, f"optimized with the uniform temperature rise: {c_hot:.3g}")
        fig.tight_layout()
        fig.savefig(path, dpi=150)
        plt.close(fig)
    gain = 1.0 - c_hot / c_cold_hot
    ok = grad_err < 1e-6 and r_hot.feasible and gain > (0.15 if level == "full" else 0.05)
    return {"metrics": {"gradient_error": grad_err, "compliance_hot_design": c_hot,
                        "compliance_mechanical_design_heated": c_cold_hot, "reduction": gain,
                        "compliance_mechanical_design_cold": r_cold.objective_value,
                        "volume_fraction": r_hot.responses["volume_fraction"], "grayness": r_hot.grayness},
            "figures": [path] if path else [], "passed": bool(ok),
            "criterion": "adjoint gradients within 1e-6 of central differences (uniform and conduction-coupled "
                         "temperature); under the thermal load the thermoelastic design is at least 15% (quick: 5%) stiffer "
                         "than the design optimized for the mechanical load alone"}


@benchmark("opt_hyperelastic_snap", group="OPT", description=(
    "Geometrically nonlinear topology optimization (Buhl, Pedersen & Sigmund 2000): a beam clamped at "
    "both ends with a large mid-span load (deflection about a quarter of the height), 30% material, "
    "neo-Hookean, end compliance with the energy interpolation of Wang et al. (2014) and load "
    "continuation. The linear design is an arch that snaps through before the full load; the "
    "nonlinear design hangs from the supports and carries it."))
def hyperelastic_snap(level: str = "full", outdir=None):
    nx, ny = (80, 20) if level == "full" else (40, 10)
    m = M.structured_quad(nx, ny, 4.0, 1.0)
    top = m.node_sets["top"]
    tip = top[np.argsort(np.abs(m.nodes[top, 0] - 2.0))[:3]]
    mat = Material(E=1.0, nu=0.3, plane="strain")

    def lc(P):
        return LoadCase([DirichletBC(np.r_[m.node_sets["left"], m.node_sets["right"]], (0, 1))],
                        [NodalLoad(tip, np.array([0.0, -P]))])
    o = _opts("compliance", 0.3, 2.5 / ny, projection=True)
    chk = TopologyProblem(m, mat, lc(0.002), physics=CoupledPhysics(
        "hyperelastic", nonlinear=NonlinearOptions(n_steps=4, tol=1e-12)))
    grad_err = nlp_gradient_check(chk, o, np.random.default_rng(0).uniform(0.3, 0.9, m.n_elements), 6)
    r_lin = run_nlp_topology(TopologyProblem(m, mat, lc(1e-6), physics=CoupledPhysics("hyperelastic")), o)
    nl = TopologyProblem(m, mat, lc(0.01), physics=CoupledPhysics("hyperelastic"))
    r_nl = run_nlp_topology(nl, o)
    lam_lin = HyperelasticModel(nl, nl.physics, 3.0, 1e-9).max_load_factor(r_lin.xphys, 40)
    ev = HyperelasticModel(nl, nl.physics, 3.0, 1e-9).evaluate(r_nl.xphys)
    path = _out(outdir, "opt_hyperelastic_snap.png")
    if path:
        fig, ax = plt.subplots(2, 1, figsize=(8, 5.2))
        _density(ax[0], m, r_lin.xphys, f"linear design: snaps through at {lam_lin:.2f} x the load")
        u = ev["u"][0].reshape(-1, 2)
        viz.plot_density(m, r_nl.xphys, ax=ax[1], deformed=u,
                         title=f"nonlinear design, deformed under the full load (end compliance {r_nl.objective_value:.3g})")
        for a in ax:
            a.set_xlim(-0.05, 4.05)
            a.set_ylim(-0.4, 1.05)
        fig.tight_layout()
        fig.savefig(path, dpi=150)
        plt.close(fig)
    ok = grad_err < 1e-6 and r_nl.feasible and r_nl.responses.get("load_factor") == 1.0 and lam_lin < 0.95
    return {"metrics": {"gradient_error": grad_err, "linear_design_load_factor": lam_lin,
                        "nonlinear_end_compliance": r_nl.objective_value,
                        "nonlinear_load_factor": r_nl.responses.get("load_factor"),
                        "max_displacement_over_height": float(np.abs(ev["u"][0]).max()),
                        "volume_fraction": r_nl.responses["volume_fraction"], "grayness": r_nl.grayness,
                        "continuation": [h["outer_summary"].get("load_factor") for h in r_nl.history
                                         if "outer_summary" in h and "load_factor" in h["outer_summary"]]},
            "figures": [path] if path else [], "passed": bool(ok),
            "criterion": "adjoint gradient within 1e-6 of central differences; the nonlinear design carries the "
                         "full load (load continuation ends at 1) and meets the volume limit; the linear design "
                         "cannot (limit load below 0.95)"}
