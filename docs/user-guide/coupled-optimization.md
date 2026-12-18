# Coupled optimization (heat, thermal stress, large deformation)

A topology optimization normally designs for **linear statics**. AdaptOSOP can also run it on three other analyses:

| `analysis.type` | Response optimized | Typical use |
|---|---|---|
| `"heat"` | thermal compliance \(C = \mathbf{q}^T\mathbf{T}\) (mean temperature weighted by the heat load) | heat sinks, conductive inserts, cooling paths |
| `"thermal_stress"` | compliance under the mechanical loads **plus the thermal load of the design** | parts that are loaded and heated or cooled at the same time |
| `"nonlinear"` with `"model": "hyperelastic"` | end compliance \(\mathbf{F}^T\mathbf{u}\) of the large-deformation analysis | soft materials and large loads, where the linear design buckles or snaps through |

In each case the design changes the analysis itself: the conductivity, the thermal load and the temperature field, or the nonlinear equilibrium. The sensitivities are exact adjoint derivatives of the discretized problem; the tests compare them with finite differences in 2D and 3D. The [Benchmark Hub](../benchmarks.md) checks each analysis on a classic problem from the literature.

These problems use the gradient-based optimizers: `"method": "mma"` is the default; `"gcmma"` and `"ipopt"` also work. The adaptive mesh is on by default, as for linear topology optimization. Stress responses are not available with these analyses.

## Heat conduction: heat-sink design

```json
{
  "geometry": {"type": "rectangle", "L": 1.0, "H": 1.0, "split": [[0, 0.45, 0, 0.55]],
               "groups": {"sink": {"bbox": [0, 0.45, 0, 0, 0.55, 0]}}},
  "mesh": {"h": 0.01},
  "material": {"E": 1.0, "nu": 0.3, "k": 1.0},
  "thermal": {"temperatures": [{"set": "sink", "value": 0.0}], "loads": [{"type": "source", "Q": 1.0}]},
  "analysis": {"type": "heat"},
  "optimization": {"type": "topology", "volfrac": 0.3, "rmin": 0.03, "projection": true}
}
```

This is `examples/heat_sink_topology.json`. A square plate generates heat everywhere and is cooled only through a small sink in the middle of its left edge (`split` makes that piece of the edge, see [Geometry](geometry-and-meshing.md#built-in-geometries)). 30% of a good conductor is distributed to minimize the thermal compliance, which is the same as minimizing the mean temperature. The result is the familiar tree of conducting branches. The `thermal` section is the one of [heat conduction](physics.md#heat-conduction): fixed temperatures, heat fluxes, convection and heat sources.

- **Conductivity:** \(k(x) = k\,(k_\text{min} + (1-k_\text{min})\,x^p)\), with `kmin` = 0.001 by default (the void still conducts a little, as in the literature).
- **Objective:** `"thermal_compliance"` is the default objective of a heat analysis. It can also be a constraint, `{"type": "thermal_compliance", "limit": C}`.
- **Sensitivity:** \(\partial C/\partial x_e = -\boldsymbol\lambda_e^T\,\partial\mathbf{K}_{T,e}/\partial x_e\,\mathbf{T}_e\) with \(\mathbf{K}_T\boldsymbol\lambda = \mathbf{q}\). When the fixed temperatures are zero, \(\boldsymbol\lambda = \mathbf{T}\).
- **Boundary terms:** convection on the outer boundary and heat sources do not depend on the design.

![Heat conduction design and temperature](../benchmarks/opt_heat_conduction.png)

## Thermal stress

```json
"analysis": {"type": "thermal_stress", "temperature": 30.0, "T_ref": 0.0},
"optimization": {"type": "topology", "volfrac": 0.4, "rmin": 5.0}
```

The structure carries its mechanical loads and the thermal strain \(\alpha (T - T_\text{ref})\). The thermal load of an element scales with its stiffness, so removing or adding material changes the load as well as the stiffness. The objective is the compliance under the total load, \(c = (\mathbf{F} + \mathbf{F}_\text{th})^T\mathbf{u}\).

The temperature comes from one of two sources:

- **`analysis.temperature`:** a uniform temperature. No `thermal` section is needed. This is the classic benchmark: a part clamped at both ends and heated uniformly.
- **The `thermal` section:** steady conduction is solved on the same design. Hot spots then move with the material, the sensitivities include this coupling, and `thermal_compliance` can be added as a constraint.

How the thermal load is interpolated:

- The thermal stress coefficient \(E\alpha\) is interpolated as \(E\alpha\,(E_\text{min} + (1-E_\text{min})x^{p_{th}})\).
- `penal_th` (default: `penal`) sets \(p_{th}\). A smaller value gives intermediate densities relatively more thermal load per unit stiffness.

The sensitivity is

\[
\frac{\partial c}{\partial x_e} = 2\,\mathbf{u}_e^T\frac{\partial \mathbf{F}_e}{\partial x_e} - \mathbf{u}_e^T\frac{\partial \mathbf{K}_e}{\partial x_e}\mathbf{u}_e - \boldsymbol\mu_e^T\frac{\partial \mathbf{K}_{T,e}}{\partial x_e}\mathbf{T}_e,
\qquad \mathbf{K}_T\boldsymbol\mu = 2\Big(\frac{\partial \mathbf{F}_\text{th}}{\partial \mathbf{T}}\Big)^T\mathbf{u},
\]

where the last term is used only when the temperature is solved.

![Thermoelastic design](../benchmarks/opt_thermoelastic.png)

`examples/beam_thermoelastic_topology.json` is a steel beam clamped at both ends, loaded at mid-span and heated by 30 K. In the benchmark above, the design optimized for the mechanical load alone has 29% more compliance when heated than the thermoelastic design, which is shaped so that its thermal expansion works with the load instead of against the clamps.

!!! note "When the thermal load dominates"
    Compliance is a weak objective when the thermal load is much larger than the mechanical one. Removing material then also removes thermal load, so the optimizer may leave intermediate densities or use less material than allowed. This is a known property of the formulation (Gao & Zhang 2010), not a convergence failure. Heaviside projection (`"projection": true`) gives crisper designs. For a stress-driven design under thermal loads, a stress constraint is the better formulation, but it is not available with thermal stress yet.

## Large deformation (hyperelastic)

```json
"analysis": {"type": "nonlinear", "model": "hyperelastic"},
"optimization": {"type": "topology", "volfrac": 0.3, "rmin": 8.0}
```

The analysis is the [hyperelastic one](physics.md#nonlinear-statics): total Lagrangian, compressible neo-Hookean, dead loads, plane strain in 2D. The objective is the **end compliance** \(\mathbf{F}^T\mathbf{u}\) at the full load. Its sensitivity is \(-\boldsymbol\lambda_e^T\,\partial\mathbf{f}_{\text{int},e}/\partial x_e\), with the tangent stiffness \(\mathbf{K}_t\boldsymbol\lambda = \mathbf{F}\).

![Linear versus nonlinear design](../benchmarks/opt_hyperelastic_snap.png)

The benchmark above shows why this matters. A beam clamped at both ends carries a mid-span load that deflects it by about a quarter of its height:

- **Linear design:** an arch. It is the stiffest design for small loads, but it snaps through at 86% of this load.
- **Nonlinear design:** hangs from the supports and carries the load in tension.

Buhl, Pedersen and Sigmund (2000) report the same result. `examples/beam_nonlinear_topology.json` is this problem for a soft elastomer.

Three measures keep the nonlinear analyses converging while the design is gray and soft:

- **Energy interpolation** (Wang, Lazarov, Sigmund & Jensen 2014). An element with density \(x\) stores \(E(x)\,[W_\text{NL}(\gamma\mathbf{u}) - W_\text{L}(\gamma\mathbf{u}) + W_\text{L}(\mathbf{u})]\), where \(\gamma(x)\) is a smoothed step: 1 in solid material, 0 in the void.
    - Void elements are therefore linear elastic and cannot invert.
    - `analysis.x0` (default 0.1) is the density threshold of \(\gamma\) and `analysis.beta0` (500) its sharpness.
    - Wang et al. use 0.01, but filtered designs keep many very soft elements just above that threshold, and they distorted until Newton's method failed.
- **Load continuation.** A gray initial design is far softer than the final one and may not carry the full load. AdaptOSOP then starts at 80% of the load factor the initial design carries, raises it after every outer loop, and adds outer loops until the full load has been reached. A trial design that cannot carry the current load lowers it for the rest of the loop. The results report `load_factor` (1 at the end of a successful run); `history` and `solver_messages` show the continuation.
- **Robust linear solves.** The tangent matrix can be indefinite (compressed members) and very ill-conditioned (void elements). It is factorized with a general LU (PARDISO with pivoting if installed, otherwise SuperLU), not with a Cholesky-type solver or CG.

Each design evaluation solves the nonlinear equilibrium. Newton's method starts from the equilibrium of the previous design, so a few iterations are usually enough. Load stepping from zero is used only when that fails. Expect about 5–20 times the run time of a linear optimization of the same mesh: about 3 minutes for the 6 500-element example.

J2 plasticity is not coupled with the optimization: its path-dependent sensitivities need a different adjoint (through the load history).

## Python

```python
from adaptosop.opt.coupled import CoupledPhysics
from adaptosop.opt.gradient import NLPOptions, run_nlp_topology
from adaptosop.opt.topology import TopologyProblem

phys = CoupledPhysics("heat", thermal=thermal_case)                  # or
phys = CoupledPhysics("thermal_stress", temperature=30.0, T_ref=0.0)  # or thermal=thermal_case
phys = CoupledPhysics("hyperelastic")                                 # NonlinearOptions in `nonlinear`
prob = TopologyProblem(mesh, material, loadcase, physics=phys)
r = run_nlp_topology(prob, NLPOptions(objective="thermal_compliance",
                                      constraints=[{"type": "volume", "limit": 0.3}], solver="mma"))
```

`adaptosop.opt.coupled.make_model(problem, opts).evaluate(xphys)` returns the responses, sensitivities and fields (temperature `T`, displacements `u`) of a design. `nlp_gradient_check` compares the sensitivities with finite differences.

## References

- A. Gersborg-Hansen, M.P. Bendsøe, O. Sigmund, Topology optimization of heat conduction problems using the finite volume method, *Struct. Multidisc. Optim.* 31 (2006) 251–259.
- T. Gao, W. Zhang, Topology optimization involving thermo-elastic stress loads, *Struct. Multidisc. Optim.* 42 (2010) 725–738.
- T. Buhl, C.B.W. Pedersen, O. Sigmund, Stiffness design of geometrically nonlinear structures using topology optimization, *Struct. Multidisc. Optim.* 19 (2000) 93–104.
- F. Wang, B.S. Lazarov, O. Sigmund, J.S. Jensen, Interpolation scheme for fictitious domain techniques and topology optimization of finite strain elastic problems, *Comput. Methods Appl. Mech. Engrg.* 276 (2014) 453–472.
