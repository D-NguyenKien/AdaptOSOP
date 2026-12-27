# AdaptOSOP – Technical Report: Verification and Benchmark Results

**Software:** AdaptOSOP 0.24.1 – Adaptive Open Structural Optimization Platform
**Author:** D. Nguyen Kien, School of Mechanical and Automotive Engineering, Hanoi University of Industry (HaUI), Hanoi, Vietnam. Email: d.nguyenkien@haui.edu.vn or nkdung@hotmail.com
**Date:** 27 December 2026
**License:** MIT. © 2026 D. Nguyen Kien.

This report describes what AdaptOSOP 0.24.1 implements and how it was verified. All figures and numbers come from `adaptosop bench run -o docs/benchmarks`. The full JSON results are stored in `docs/benchmarks/`, together with library versions, parameters and run times. Running the same command reproduces them.

The **[verification report](verification.md)** (0.24.1, [#21](https://github.com/D-NguyenKien/AdaptOSOP/issues/21)) records the full run of every benchmark on one machine, with the reference, criterion, result, run time, memory and software versions, the NAFEMS benchmarks (section 2.2), the comparisons with top88, top3d and CalculiX (section 2.3) and the regression tests per feature. 0.24.1 fixed an error of the density filter found by the comparison with top88 (the element's own weight was counted twice); numbers quoted in the sections below from earlier versions were produced before that fix, and the stored JSON results and the verification report are those of the 0.24.1 run.

---

## Summary

| Area | Implemented | Verification |
|---|---|---|
| CAD and meshing | Parametric OpenCASCADE geometry, STEP/IGES/BREP import, STEP export, 2D/3D Gmsh meshing | 7 tests; figures `docs/figures/cad_mesh_*.png` |
| Finite element analysis | Linear static elasticity: bar2, tri3, tri6, quad4, quad8, quad9, tet4, tet10, hex8, hex20, plane frames (beam2); modal and linear buckling analysis; heat conduction, thermal stress, dynamics, hyperelasticity, J2 plasticity; SuperLU, PARDISO, pyamg and PETSc solvers, parallel PETSc/MPI assembly and solve | 15 benchmarks against analytical solutions and CalculiX; 4 NAFEMS benchmarks over element types and meshes; 1 CalculiX comparison of modal, buckling and heat analyses |
| Optimization | SIMP topology (OC, Heaviside projection), BESO, several load cases, stress-based and frequency topology (2D and 3D), gradient-based topology with several constraints including buckling (MMA and GCMMA of AdaptOSOP's own; IPOPT with L-BFGS or exact Hessian, falling back to MMA), truss and frame sizing, RBF shape with adjoint gradients; topology optimization coupled with heat conduction, thermal stress and hyperelasticity; fully distributed (MPI) compliance topology optimization on structured grids | 22 benchmarks with literature, closed-form or comparative references, including top88 and top3d repeated iteration by iteration |
| Adaptive mesh refinement | ZZ error estimator (SPR for quadratic elements), adaptive FEM with linear or quadratic elements, adaptive topology optimization in 2D and 3D (compliance, frequency, MMA or IPOPT with stress constraints) | 6 benchmarks against uniform refinement |
| Design export | STEP (2D extruded solid with B-spline edges, 3D solid with smooth B-spline faces or faceted) and STL export of topology designs with a volume-preserving threshold; STL re-meshing | 1 benchmark (re-analysis of the exported files); 14 tests |
| Workflow | JSON project files with validation, pre-flight checks, automatic retries and plain-language diagnosis, adaptive mesh as the default of topology optimization (`--no-adaptive` to switch it off), command-line interface, Python API, MCP server, provenance records | 39 example projects; workflow and MCP tests |
| FreeCAD workbench | Study, supports, loads and material set on a FreeCAD solid; AdaptOSOP run in the background; design imported as a solid, stress and displacement shown in a FEM results pipeline; faces passed as points on them | 7 tests (one runs inside `freecadcmd` when FreeCAD is installed); GUI commands and result views run in FreeCAD 26.3 under Xvfb |

**Test suite:** 374 tests (`pytest -q`): 369 pass with the optional NLopt, IPOPT, pyamg, PETSc, MPI and PARDISO packages installed, FreeCAD for one test (`freecadcmd` on the PATH or `ADAPTOSOP_FREECADCMD`) and a display (or `xvfb-run`) for one test; the five tests that need PyMFEM pass in a separate environment with PyMFEM (its MPICH conflicts with the Open MPI build of petsc4py). Tests that need a missing optional package are skipped. **Benchmark Hub:** 52 benchmarks (`opt_mfem` in the PyMFEM environment; about 45 min at full level on 4 cores; the six IPOPT benchmarks are skipped without IPOPT, and `opt_mma_comparison` then compares with SIMP-OC only; the CalculiX comparisons are skipped without `ccx`). The gradient checks compare each derivative at two finite-difference steps (since 0.24.1, issue #18). Results of the 0.24.1 run: [verification report](verification.md).

---

## 1. CAD and meshing

**Implemented**
- **Parametric geometry on the OpenCASCADE kernel** (the CAD kernel of FreeCAD), accessed through the Gmsh API:
  - rectangle;
  - plate with a hole, full or quarter-symmetric;
  - automotive bracket with two bolt holes and one load hole;
  - box and 3D bracket.
- **CAD import** of STEP, IGES and BREP files. Boundary groups are named with bounding-box selectors, so files from FreeCAD, SolidWorks or CATIA can be used directly.
- **STEP export** with `adaptosop cad`.
- **Meshing** with tri3, quad4 (all-quad) and tet4 elements. Supports local refinement near named boundaries and nodal **background size fields**, which adaptive refinement uses.
- Boundary and region names (`bolt1`, `load`, `rings`, …) carry over from CAD to the mesh. They are the basis of the common data model.

![CAD and 2D meshes](figures/cad_mesh_2d.png)
![3D mesh](figures/cad_mesh_3d.png)

**Verification** (`tests/test_cad_mesh.py`):
- Mesh area matches the geometric area within 0.1%.
- A STEP export followed by re-import preserves the volume within 2%.
- Background size fields produce the requested element density.
- Every element has positive area or volume.

## 2. Finite element analysis

**Implemented:**
- elements: bar2, tri3 (CST), quad4 (2×2 Gauss), tet4, hex8 (2×2×2 Gauss), and the isoparametric quadratic tri6 (3-point rule), tet10 (4-point rule), quad8 and quad9 (3×3 Gauss) and hex20 (3×3×3 Gauss), with mid-nodes on the curved CAD geometry. Hexahedral meshes of general geometry come from Gmsh's tetrahedron subdivision; `quadratic()` converts linear meshes;
- vectorised sparse assembly;
- loads: nodal forces, surface tractions on straight or curved facets (Gauss quadrature, position-dependent tractions allowed) and prescribed displacements;
- loads also include normal pressures;
- solvers: direct (SuperLU), CG with Jacobi or smoothed-aggregation AMG preconditioning (pyamg, rigid body modes as near-null space), PETSc CG + GAMG (optional), and an automatic choice by problem size.

| Benchmark | Reference | Result | Criterion |
|---|---|---|---|
| `fem_patch_test` | Linear field (all solid elements, curved quad8/quad9 and unstructured hex meshes); quadratic pure-bending field (tri6, tet10; quad8, quad9, hex20 on graded affine grids) | Error **1e-15 to 3e-13** for all twelve cases | < 1e-8 ✅ |
| `fem_cantilever_timoshenko` | Exact Timoshenko–Goodier elasticity solution | quad4 tip deflection error **0.18%**. Energy-norm rate **1.00** (quad4), **0.97** (tri3); theory: 1. tri6: tip error **1.2e-6**, rate **1.91** (theory 2). quad8 / quad9: tip error **6.5e-7 / 1.1e-6**, rate **2.00** | ✅ |
| `fem_kirsch_plate` | Plate with a hole, exact Kirsch tractions | Kt: 2.25 → 2.68 → 2.78 → **2.89** (exact 3.0, error 3.7%). Rate **1.00** | ✅ |
| `fem_crosscheck_calculix` | CalculiX 2.21, same mesh, loads and constraints | 3D tet4: difference **3.7e-7**; tet10 (C3D10): **2.2e-7**; hex8 (C3D8): **2.8e-7**; hex20 (C3D20, 56 799 DOF): **2.2e-7**. 2D: tri3 0.29%, quad8 0.15% (CalculiX expands 2D elements into solid elements) | ✅ |
| `fem_3d_cantilever` | Timoshenko beam theory | tet4: 46% → 16% → **5.6%** (17 517 DOF; linear tets are stiff in bending). tet10: **0.92%** with 2 997 DOF. Structured hex8: 36% → 13% → 4.2%; hex20: **2.0%** with one element through the thickness (384 DOF), **1.0%** with two | ✅ |

Reactions balance the applied loads to machine precision (`test_equilibrium_reactions`).

**Modal analysis** (`fem_modal_cantilever`). Consistent mass matrices and the shift-invert Lanczos solver; cantilever 200 × 10 (steel, plane stress) against Euler–Bernoulli theory:

| Element | DOF | f1 error | f2 error |
|---|---|---|---|
| quad4 | 16 842 | −0.08% | −1.2% |
| tri3 | 5 162 | +0.51% | −0.63% |
| tri6 | 3 666 | −0.13% | −1.3% |

The second frequency is slightly below beam theory because the 2D model includes shear deformation and rotary inertia (Timoshenko effects, slenderness 20).

**Plane frames** (`fem_frame_beams`). Euler–Bernoulli beam-column, 3 DOF per node. Cantilever tip deflection and root stress, the centre deflection of a fixed–fixed beam with a central load, and an inclined cantilever (axial and transverse response): all errors below 2e-12 (the element is exact for nodal loads).

**Large models** (`fem_large_model_solvers`). Structured hex8 cantilever, 107 163 DOF, one core:

| Solver | Solve time | Iterations | Difference to direct |
|---|---|---|---|
| SuperLU (direct) | 357 s | – | – |
| CG + smoothed-aggregation AMG (pyamg) | **5.0 s** (setup 2.8 s) | 19 | 7e-12 |
| PETSc CG + GAMG (petsc4py) | 5.4 s | 20 | 1e-10 |

AMG iterations stay nearly constant under refinement, so the gap grows with model size. PETSc (GAMG) runs through the same interface when petsc4py is installed.

![Bracket stress](figures/fem_bracket_vonmises.png)

### 2.1 Heat transfer, dynamics and nonlinear analysis

| Benchmark | Reference | Result |
|---|---|---|
| `fem_heat_conduction` | radial conduction in a cylinder (curved tri6 / quad8 meshes); flux + convection bar; heat source slab | max nodal error **1.2e-5** (tri6) and **5.8e-6** (quad8) of the inner temperature, heat rate error 3e-7 / 8e-9; the other two exact (3e-12) |
| `fem_transient_heat` | decay of the fundamental mode; sudden surface temperature (Fourier series) | time convergence rate **2.00** (Crank–Nicolson) and **0.97** (backward Euler); step response error 0.2% |
| `fem_thermal_stress` | free body with a linear temperature, fully constrained body, thermal bending of a beam | zero stress (1e-14), \(-E\alpha\Delta T/(1-\nu)\) or \(/(1-2\nu)\), tip deflection \(\kappa L^2/2\): all exact to round-off |
| `fem_dynamics` | exact modal superposition of the same discrete cantilever | Newmark error rate **1.97** (theory 2); step-load amplification **1.96**; harmonic response with Rayleigh damping error **2e-10**; resonance at f1 |
| `fem_hyperelastic` | homogeneous uniaxial stretch (neo-Hookean); elastica, Mattiasson (1981) | stress exact (2e-11), 3 Newton iterations per step; tip displacements within **8e-5 L** for \(PL^2/EI\) = 1, 2, 5, 10 |
| `fem_plasticity` | uniaxial loading, unloading and reverse yielding; thick cylinder under pressure (Hill) | stress path exact (2e-11 σy); plastic radius within **0.1%**; outer displacement within 2% (ν = 0.49 vs incompressible theory); equilibrium up to 99.94% of the limit pressure, none above it |

Both nonlinear tangents are consistent (checked against finite differences in the tests), so Newton converges quadratically. The models: total Lagrangian neo-Hookean hyperelasticity (2D plane strain), small-strain J2 plasticity with linear isotropic hardening (3D and plane strain), Newton–Raphson with load stepping and automatic step halving.

![Elastica](benchmarks/hyperelastic_elastica.png)

![Plasticity](benchmarks/plasticity.png)

### 2.2 NAFEMS standard benchmarks (`nafems_le1`, `nafems_le10`, `nafems_le11`, `nafems_fv32`)

Since 0.24.1 the NAFEMS benchmarks LE1 (elliptic membrane, σyy(D) = 92.7 MPa), LE10 (thick plate under pressure, σyy(D) = −5.38 MPa), LE11 (solid cylinder, taper and sphere under a temperature field, σzz(A) = −105 MPa) and FV32 (tapered membrane, six frequencies) are solved with every applicable element type on four mesh refinements (LE11: one to three). On the finest meshes the quadratic elements are within 0.1 % (LE1 quad8, tri6, quad9), 1.9 % (LE10 hex20; tet10 0.7 %), 0.2 % (LE11 hex20 and tet10) and 0.04 % (FV32 quad8, quad9, tri6) of the targets. The stress at the target point is the recovered nodal stress (patch recovery); the direct nodal average of the element stresses, also recorded, is closer on coarse quad8 and hex20 meshes and much worse on linear elements. Tables and convergence plots: [verification report, section 1](verification.md#1-nafems-standard-benchmarks).

### 2.3 Comparison with other codes (`xcode_*`, `fem_crosscheck_calculix`)

The topology optimizer repeats the reference codes top88 (Andreassen et al. 2011) iteration by iteration and top3d (Liu & Tovar 2014) for its first iterations, when it uses their bisection of the OC update (`SIMPOptions(oc_bisection="top88")`); the histories and densities of the reference codes, run in GNU Octave, are stored with the package. CalculiX solves the same meshes as AdaptOSOP: exported STEP and STL designs re-analysed with tet10 (displacements, compliance and integration-point stresses within 1e-6), natural frequencies, buckling load factors and steady heat conduction with flux and convection on hex20 and tet10 meshes (within 3e-7 to 3e-5). [Verification report, section 2](verification.md#2-comparison-with-other-codes).

## 3. Optimization

### 3.1 SIMP–OC topology optimization (`opt_mbb_simp`)
SIMP with p = 3 and a linear density filter. The design is updated by Optimality Criteria, with bisection on the Lagrange multiplier. The method works on **any mesh**, including unstructured and 3D meshes, which is what allows remeshing between cycles.

- MBB beam 60×20: compliance 1007 → **229**, volume 0.5000, converged in 89 iterations (stationary compliance, `ctol`).
- **Analytic sensitivities match finite differences**, with relative error 7.7e-9.

![MBB](benchmarks/mbb_simp.png)

### 3.2 Sizing – 10-bar truss (`opt_sizing_10bar`)
SLSQP with analytic sensitivities (direct differentiation).

- Stress and displacement limits: **5060.85 lb**. Haftka & Gürdal report 5060.8 lb, and the member areas match the published solution.
- Stress limits only: **1593.18 lb** (literature: 1593.2 lb).

![truss](benchmarks/truss10.png)

### 3.3 RBF shape optimization (`opt_rbf_hole_shape`)
Six control points define the hole boundary (a spline in the polar angle). The boundary motion spreads into the mesh through a **thin-plate-spline RBF with mirror symmetry**, so the mesh topology never changes and the objective stays smooth. The hole area is held constant.

- Loads σx : σy = 1 : 2. Theory predicts an **ellipse with axis ratio 2** and a uniform hoop stress of 3.
- AdaptOSOP: axis ratio **2.18**, peak von Mises **5.03 → 3.28**, area change 1e-12. The remaining difference comes from the finite domain and the mesh resolution.

![rbf](benchmarks/rbf_hole.png)

### 3.4 BESO and Heaviside projection (`opt_mbb_beso_heaviside`)
**Projection.** The smooth Heaviside projection (Wang, Lazarov & Sigmund 2011) is applied after the density filter, with β-continuation 1 → 32 (doubling every 40 iterations, or earlier on convergence). The design is updated by OC; at β = 32 the move limit is halved and the run stops when the compliance is stationary (spread < 5e-4 over 10 iterations).

**BESO.** Soft-kill BESO (Huang & Xie 2007): filtered, history-averaged strain-energy density as sensitivity number, evolutionary ratio ER = 0.02, AR_max = 0.05, convergence on the compliance history (τ = 1e-3). Ranking by energy density and accumulating element volumes keep it valid on unstructured meshes.

| MBB 60×20, V = 0.5 | Compliance | Iterations | Grayness |
|---|---|---|---|
| SIMP + OC | 229.11 | 89 | 0.307 |
| **SIMP + OC + Heaviside** | **189.71** | 162 | **0.0004** |
| **BESO (soft-kill)** | **190.04 (+0.17%)** | **61** | 0 |

- Projected sensitivities agree with central finite differences to < 1e-4 (relative) at β = 1, 8 and 32.
- Both crisp designs have a lower compliance than plain SIMP because intermediate densities, penalised by SIMP, are removed.
- On the bracket (`examples/`), BESO reaches 78.86 in 64 iterations and SIMP + Heaviside 78.87 in 200 iterations.

![BESO and projection](benchmarks/mbb_beso_heaviside.png)

### 3.5 Several load cases (`opt_multiload_symmetry`)
The objective is the weighted sum of compliances \(\sum_k w_k F_k^\mathsf{T}u_k\); its sensitivity is the weighted sum of the case sensitivities, with one solve per case. A cantilever 2 × 1 (80 × 40 quad4, V = 0.4) with two mirrored tip loads (up and down, equal weights) must give a design symmetric about the mid-plane, which a single combined load (zero resultant) cannot produce.

- Asymmetry (max density difference to the mirrored design): **4.2e-10**; weighted compliance 192.3 after 89 iterations.
- Sensitivities against finite differences: **6.1e-9**.

![Two load cases](benchmarks/multiload.png)

### 3.6 Stress-based topology optimization (`opt_stress_lbracket`)
**Formulation.** Soft-kill BESO with the objective \(J = (1-w)\,c/c_0 + w\,P/P_0\):
- \(P\) is the p-norm (p = 8) of qp-relaxed centroid von Mises stresses \(\sigma_e = x_e^{0.5}\sqrt{s_e^\mathsf{T}Vs_e}\) over the solid elements;
- \(c_0\) and \(P_0\) are the values of the first iteration;
- the adjoint load is \(\partial P/\partial u\), giving one extra solve per iteration;
- the element sensitivity number is \(x_e^{p-1}[(1-w)\,u_e^\mathsf{T}K_e^0u_e/c_0 + w\,\lambda_e^\mathsf{T}K_e^0u_e/P_0]/v_e\), filtered and history-averaged as in compliance BESO.

With w = 0 the run is identical to compliance BESO (tested).

**Safeguards.** Two safeguards were added after a parameter study showed disconnected designs (compliance ~1e9) for some settings:
- negative stress terms \(\lambda_e^\mathsf{T}K_e^0u_e\) are set to zero;
- a step that raises the compliance by more than 1.5× is rejected: the design goes back to the previous one, ER is halved and w is halved.

**Problem.** L-bracket 100 × 100 with arms of width 40, clamped at the top. The load (100, downward) is applied on a passive solid pad 8 × 8 at the free arm tip; V = 0.4; 6400 quad4 elements; filter radius 4 (2 elements).

| Design | Compliance | Peak von Mises | Iterations |
|---|---|---|---|
| Minimum compliance (BESO) | 28.99 | 94.6 | 56 |
| **Stress-based, w = 0.5** | **30.02 (+3.6%)** | **70.2 (−25.9%)** | 53 |

The stress design moves material away from the re-entrant corner and rounds it. The adjoint p-norm sensitivities agree with central finite differences to **6.8e-9** (relative).

**Parameter study** (with the safeguards; h = 2–3, w = 0.3–0.7):

| Filter radius | Peak reduction | Failures |
|---|---|---|
| 2 elements | 12–27% | none |
| 2.5 elements | 13–22% | none |
| 3 elements | 1–18% | none |
| 4 elements | −21% to +1% | one disconnected design (h = 3, w = 0.5) |

**Notes.**
- The method needs a filter of about 2 elements. Large filters blur the stress concentration, and the compliance term then dominates.
- Without a load pad, the singular stress under a point load dominates the p-norm.
- These designs are heuristic. A pure stress objective (w = 1) is not recommended, and hard stress constraints are not implemented.

![Stress-based L-bracket](benchmarks/stress_lbracket.png)

### 3.7 Frequency topology optimization (`opt_frequency_beam`)
**Formulation.** Maximize \(\omega_1\) of \(K\phi = \omega^2M\phi\) at a given volume.
- Stiffness interpolation: SIMP, p = 3.
- Mass interpolation (Du & Olhoff 2007): \(\rho = x\) for \(x > 0.1\), \(6\cdot10^5x^6 - 5\cdot10^6x^7\) below, which suppresses localized modes in void regions.
- Sensitivity: \(\phi^\mathsf{T}(\partial K - \lambda\,\partial M)\phi\), averaged over modes within 2% of \(\lambda_1\).
- Update: damped OC (\(\eta\) = 0.3, move limit 0.05) with history averaging and Heaviside projection (β = 1 → 16).
- Safeguard: a step that lowers \(\omega_1\) by more than 20% below the best design of the current projection phase is rejected (return to that design, half the move limit).

**Problem.** Clamped–clamped beam 8 × 1, E = 10⁷, ρ = 1, V = 0.5, 80 × 10 quad4 (the setting of Du & Olhoff).

- ω1: **145.6 (uniform) → 337.1 (×2.32)**; ω2/ω1 = 1.20; volume exact. The OC run ends at the 300-iteration limit while it still oscillates slightly, so ω1 changes by a few percent between machines (337–371 with different BLAS kernels).
- Eigenvalue sensitivities against finite differences: **2.9e-7**.

**Limitations observed.**
- Without the safeguard, OC with strong projection oscillated and on finer meshes collapsed to near-zero frequencies (a thin load path is cut). The safeguard prevents collapse, but ω1 still oscillates by a few percent at β = 16 and the run stops at the iteration limit, not on a convergence criterion.
- The final grayness is 0.19. On a 40 × 5 mesh, thin quad4 members are too stiff in bending and the gain is overestimated (×4.5).
- The bound formulation of Du & Olhoff is available with the gradient-based methods, including AdaptOSOP's own MMA (sections 3.10, 3.14): on the 40 × 5 beam it reached ω1 = 714 against 665 with OC.

![Frequency beam](benchmarks/frequency_beam.png)

### 3.8 Adjoint shape sensitivities (`opt_rbf_hole_shape`)
The RBF shape gradient uses one adjoint solve per iteration. The total derivative is \(dP/dd = (\partial P/\partial X - \lambda^\mathsf{T}\partial(Ku)/\partial X)\,dX/dd\), where:
- \(dX/dd\) is exact (the RBF morphing is linear in the control values);
- the element-level partial derivatives are central differences at fixed \(u\), which is cheap and local.

Agreement with full finite differences: **4.7e-6**. The optimum is unchanged (axis ratio 2.18, peak 5.03 → 3.28).

### 3.9 Frame sizing (`opt_frame_sizing`)
SLSQP with direct-differentiation sensitivities of the member-end stresses \(N/A \pm Mc/I\) and of the displacements.
- **Stepped cantilever** (5 members, rectangular sections of width 50, tip load 50 kN, σ_allow = 160): the fully stressed closed form \(h_i = \sqrt{6M_i/(b\sigma)}\) is reproduced; weight error **2e-14**, size error **4e-14**.
- **Portal frame** (circular members, stress limit 160, drift limit 15): weight 0.682, stress ratio 1.000, drift ratio 0.948; the sizes of the two beam members are equal, as symmetry requires.
- Sensitivities against finite differences: **2.8e-8**.

![Frame sizing](benchmarks/frame_sizing.png)

### 3.10 Gradient-based topology optimization with IPOPT (`opt_ipopt_*`)
**Method.** The SIMP problem with a density filter and optional Heaviside projection is passed to IPOPT 3.11 (interior point; limited-memory BFGS Hessian; MUMPS linear solver) through cyipopt. IPOPT is an optional dependency under the Eclipse Public License; AdaptOSOP only calls it.

- **Responses:** volume, weighted compliance, the p-norm stress of each load case and the lowest eigenvalues. All have analytic adjoint sensitivities; the benchmarks require agreement with central finite differences below 1e-4 (measured 4e-6 to 4e-5).
- **Scaling:** each function is scaled by the inverse of its largest density derivative at the initial design.
- **Outer loops:** the run is split into outer loops with warm starts (multipliers kept, barrier parameter 1e-5). Between loops the projection β doubles and the stress normalisation is updated.

**Stress constraint.** The constraint is \(c_n PN \le \sigma_{\lim}\), where \(c_n = \max\sigma/PN\) is updated between outer loops (damped average), following Le et al. 2010.

**Frequency.** Bound formulation: maximize \(\beta\) subject to \(\beta \le \lambda_i/\lambda_0\), i = 1..4, with the volume constraint as an equality, and a move limit of 0.1 per outer loop.

| Benchmark | Result | Reference |
|---|---|---|
| `opt_ipopt_mbb` (60 × 20) | c = **209.38**, 163 iterations, converged | SIMP-OC 210.94 (−0.7%) |
| `opt_ipopt_stress_lbracket` (a) min c, V ≤ 0.5 | c = 25.12, max vM = **82.5** | violates the limit 60 by 38% |
| (b) min c, V ≤ 0.5, max vM ≤ 60 | c = 25.63 (**+2.0%**), max vM = **62.7** (within the 5% p-norm tolerance), grayness 0.08 | |
| (c) min V, max vM ≤ 60 | V = **0.428**, max vM = 60.1, grayness 0.14 | |
| `opt_ipopt_frequency_beam` (80 × 10) | ω1 = **378.6**, ω1 ≈ ω2 (bimodal), grayness 0.36 | SIMP-OC 337.1, grayness 0.19 |

![IPOPT stress constraints](benchmarks/ipopt_stress_lbracket.png)

**Development notes.** These issues were found while testing:
1. **Projection with the volume objective:** without a move limit, the run collapsed to V = 0.01 with an infeasible stress. A move limit of 0.2 per outer loop fixed it.
2. **Frequency, inequality volume constraint:** the optimizer used only 19% of the material and reported a meaningless frequency. The Du–Olhoff interpolation makes low densities stiffer per unit mass than solid material.
3. **Frequency without a move limit:** IPOPT stayed infeasible on the coarse mesh.
4. **Unscaled problems:** IPOPT stalled (frequency designs with grayness 0.94).
5. **Restarting each outer loop cold:** the near-0/1 design was pushed back into the interior and changed completely. Warm starts fixed this.

**Limitations.**
- The runs typically end at the iteration limit, not on IPOPT's optimality test. The designs are feasible but not certified optimal. When the outer loops do not converge, the best feasible design of the final projection stage is returned; returning the last iterate made the frequency result depend on the CPU (ω1/ω1,OC from 0.85 to 1.07 across BLAS kernels).
- Run time is several minutes for a few thousand elements.
- The frequency design is greyer than the OC design.
- An MMA-type optimizer of AdaptOSOP's own was added in 0.11.0 (section 3.14).

### 3.11 Buckling (`fem_buckling_euler`, `opt_ipopt_buckling_column`)
**Linear buckling.** The prebuckling state \(Ku = F\) defines the geometric stiffness \(K_\sigma(u)\), and the load factors solve \((K + \lambda K_\sigma)\phi = 0\), computed as the largest \(\mu = 1/\lambda\) of \(-K_\sigma\phi = \mu K\phi\) (Lanczos with a sparse LU of \(K\)).

**In optimization loops (0.21.0).** From the second design on, the load factors are computed with ARPACK's shift-invert buckling mode, \((K - \sigma A)^{-1}K\) with \(A = -K_\sigma\) and the shift \(\sigma = 0.8\,\lambda_1\) of the previous design: the wanted load factors are then the dominant eigenvalues, and the Lanczos iteration needs 36–55 solves instead of 105–155. The shifted matrix is indefinite; it is factorized with PARDISO (general LU, symbolic analysis kept across iterations) or SuperLU. The iteration starts from the sum of the previous modes; when it fails or finds fewer positive load factors than wanted, the unshifted iteration is used. The load factors are the Rayleigh quotients of the converged modes, so that eigenvalues and modes are consistent to the eigensolver tolerance (the gradients use the modes). The factorization of \(K\) from the compliance analysis is shared with the eigenvalue solve, and the adjoint solves use it too.

| `fem_buckling_euler` (cantilever column 0.5 × 10, Euler \(P_{cr} = \pi^2EI/4L^2\)) | Error of λ1 |
|---|---|
| quad4, 2D | +0.6% |
| quad8, 2D | **−0.17%**; λ2/λ1 = 8.9 (theory 9) |
| hex20, 3D | **−0.15%** |
| hex8, 3D | +12% (bending locking of linear hexahedra) |

**Optimization.** Interpolation after Ferrari, Sigmund & Guest (2021): \(E_K = E_{\min} + (1-E_{\min})x^p\) for the stiffness and \(E_G = x^p\) for the prestress, so void elements cannot buckle. The adjoint sensitivity of \(\mu\),

$$
\frac{\partial\mu}{\partial x_e} = -E_G'\,\phi_e^\mathsf{T}K^0_{\sigma,e}\phi_e + E_K'\,w_e^\mathsf{T}K^0_e u_e - \mu E_K'\,\phi_e^\mathsf{T}K^0_e\phi_e, \qquad K w = \partial(\phi^\mathsf{T}K_\sigma\phi)/\partial u,
$$

agrees with finite differences to 1e-7–2e-6 on quad4, tri6 and hex8 meshes (NLP gradients with buckling constraints: 9e-6 in the benchmark with the step 1e-5, criterion 1e-4; with the step 1e-6 round-off raises the difference to 6e-5–1e-4). The constraint is \(\lambda_i \ge L\) for the four lowest load factors; the objective uses the bound formulation.

| `opt_ipopt_buckling_column` (column 1 × 3, central top load, V ≤ 0.25) | λ1 | Compliance |
|---|---|---|
| (a) minimum compliance, h = 1/15 (2824 elements) | 0.308 | reference |
| (b) + \(\lambda_i \ge 2\lambda_1^{(a)}\) = 0.617 | **0.618** (feasible) | **+40%** |
| (b) on a finer mesh, h = 0.05 (study, not in the hub) | 0.591 = limit | +28%, 1065 s |

Design (a) is a single slender column; design (b) is an A-frame with a brace, the expected answer to a buckling limit.

![Buckling-constrained column](benchmarks/buckling_column.png)

### 3.12 3D stress and frequency topology optimization (`opt_stress_lbracket_3d`, `opt_frequency_3d`)
The stress (BESO) and frequency (OC) methods and all IPOPT responses run on 3D meshes. The 3D adjoint stress, compliance, eigenvalue and NLP gradients agree with finite differences to 1e-8–2e-6 (hex8 and tet4).

| Benchmark | Result | Reference |
|---|---|---|
| `opt_stress_lbracket_3d` (L-bracket extruded to T = 10, 13 356 tet4, V = 0.4) | peak von Mises **−24%**, compliance **+2.2%** | minimum-compliance BESO design |
| `opt_frequency_3d` (clamped beam 8 × 1 × 1, 48 × 6 × 6 hex8, mid-span mass, V = 0.5) | ω1 1.163 → **2.394** (×2.06); IPOPT: 2.167 in 369 s (study) | uniform beam of the same mass |

![3D stress-based L-bracket](benchmarks/stress_lbracket_3d.png)

![3D frequency beam](benchmarks/frequency_3d.png)

**Observation.** Without a non-structural mass, the 3D frequency design (and the adaptive 2D one) became disconnected: removing a whole section lowers the mass as much as the stiffness. The benchmarks therefore carry a mid-span mass of a quarter of the structural mass.

### 3.13 Exact Hessian for IPOPT (`opt_ipopt_exact_hessian`)
For compliance and volume responses, `hessian: "exact"` passes the Hessian of the Lagrangian of the nested problem,
\(\nabla^2 c = 2G^\mathsf{T}K^{-1}G - \operatorname{diag}(E''_e c_e)\) with \(G_{:,e} = E'_e K_e u\), chained through the projection and the filter: \(W^\mathsf{T}[D H D + \operatorname{diag}(P''g)]W\). It agrees with finite differences of the gradient (1.4e-7).

| MBB beam, minimum compliance | Exact Hessian | L-BFGS |
|---|---|---|
| 15 × 5 (study) | 0.30 s | 0.15 s |
| 30 × 10 (benchmark) | 7.8 s, 211 iterations, c = 195.7 | 0.31 s, 54 iterations, c = 201.7 |
| 60 × 20 (study) | 437 s | 4.1 s |

**Result: the exact Hessian is slower, not faster.** It reached a 3% lower compliance on the 30 × 10 beam, but took 25× longer, and the gap grows with the mesh. The matrix is dense (one solve per element, \(O(n_e^3)\) factorization in IPOPT's KKT system), and the problem is nonconvex, so IPOPT spends many iterations on inertia correction. It is kept as a verified option for small problems, with L-BFGS as the default. A simultaneous analysis and design (SAND) formulation with a sparse Hessian was prototyped: IPOPT's derivative checker found no errors, but it did not converge on the MBB beam (c = 365 after 500 iterations against 210 nested), so it was not included.

### 3.14 Method of Moving Asymptotes (`opt_mma_svanberg`, `opt_mma_comparison`)
**Method.** MMA (Svanberg 1987) and its globally convergent version GCMMA (Svanberg 2002) are implemented in `adaptosop/opt/mma.py` from the published descriptions (including Svanberg's 2007 note), without code from other implementations, under the MIT License.
- Each function is replaced by \(r_i + \sum_j p_{ij}/(U_j-x_j) + q_{ij}/(x_j-L_j)\) with \(p_{ij} = (U_j-x_j)^2(1.001\,(\partial_j f_i)^+ + 0.001\,(\partial_j f_i)^- + \rho_i/\Delta_j)\), \(q_{ij}\) likewise; asymptote update with factors 0.7 / 1.2, every constraint with an elastic variable (cost \(c = 1000\), \(d = 1\)).
- The convex subproblem is solved through its dual (L-BFGS-B over the multipliers; closed-form minimizer per variable). Equality constraints are linearized and get free-sign multipliers (per-variable safeguarded Newton step). Splitting an equality into two inequalities did not work: the two convex approximations together admit only the current point, and the frequency run stalled at ω1 = 146 (IPOPT 709).
- GCMMA: inner iterations raise \(\rho_i\) until each approximation is conservative at the trial point.
- Topology settings: objective rescaled to 10 at the start of every outer loop (with the raw scaled objective of about 1400, the elastic cost was too low and the minimum-volume run kept a 43% stress violation through the first loop); step limit 25% of the loop's density range. With Svanberg's general 50%, MMA oscillated on the minimum-volume L-bracket once the projection was sharp (V = 0.44–0.51); smaller initial asymptote distances (0.2–0.3) helped there but cost 4% compliance on the stress-constrained compliance problem. Since 0.23.0 the initial asymptote distance is at most 2 × the mean density of the start design ([#11](https://github.com/D-NguyenKien/AdaptOSOP/issues/11)): at low volume fractions the distance 0.5 from a start design of 0.15 was far too wide, and MMA stalled on a 3D cantilever (48 × 16 × 8 hex8, V = 0.15) 34% above SIMP-OC after 300 iterations. It now converges in 163 iterations to 2.3% above OC (1858.6 vs 1816.9); at V = 0.1 (36 × 12 × 6) it ends 15% below OC, at V = 0.3 0.6% above. Start designs of 0.25 and more keep the distance 0.5, so the four problems of `opt_mma_comparison` (all starting at 0.5 or 1) are unchanged (objectives within 1e-5 when re-run).
- `"method": "mma"` is the default as soon as a project lists `constraints` (or the objective is volume or buckling). IPOPT falls back to MMA for an outer loop in which it fails.

**Test problems** (`opt_mma_svanberg`): five-segment cantilever, min \(0.0624\sum x_j\) s.t. \(\sum C_j/x_j^3 \le 1\): MMA reaches the analytic optimum (\(x_j \propto C_j^{1/4}\), f = 1.33996) in 11 iterations (x error 3e-8), GCMMA in 15 iterations / 50 evaluations. Toy problem with two nonconvex ball constraints: both agree with SLSQP to 1e-8. A cross-check against NLopt's MMA is in the tests and runs when NLopt is installed (it was not in the reference environment).

**Topology problems** (`opt_mma_comparison`, same NLP and outer loops for every optimizer):

| Problem | SIMP-OC | MMA | GCMMA | IPOPT |
|---|---|---|---|---|
| MBB 60 × 20, min c, V ≤ 0.5 | 210.94 | 211.20 (98 it.) | 210.79 (99 it.) | **209.38** (163 it.) |
| L-bracket h = 4, min c, V ≤ 0.5, vM ≤ 60 | – | 26.296 | 26.296 | 26.296 |
| L-bracket h = 4, min V, vM ≤ 60 | – | 0.3957 | **0.3927** | 0.3954 |
| Clamped beam 40 × 5, max ω1, V = 0.5 | 665.2 | **714.0** | 703.8 | 709.4 |

All designs are feasible; MMA and GCMMA are within 0.9% of IPOPT or better. Run times (one run, 4-core machine): on the three static problems MMA was the fastest (1.1 s, 28 s and 25 s against 3.2 s, 42 s and 26 s for IPOPT); on the frequency problem it took 65 s against 22 s. GCMMA needs 1.5–2× the time of MMA for its inner FE solves; it found the lowest volume.

![MMA, GCMMA, IPOPT and OC](benchmarks/mma_comparison.png)

![Run times](benchmarks/mma_runtime.png)

**Robustness: deep adaptive refinement in 3D.** The 3D stress-constrained L-bracket (`lbracket3d_stress_ipopt`) with three remeshing cycles (start 8, h_min = 2, final mesh about 20 500 DOF):

| Optimizer | Final design | Max vM (limit 8) | Feasible | Time |
|---|---|---|---|---|
| IPOPT, no fallback | c = 2.542, V = 0.520 | 9.47 | **no**: restoration phase failed in every loop of the last two stages | 225 s |
| IPOPT with MMA fallback (default) | c = 2.485, V = 0.500 | 8.29 | yes (5% p-norm tolerance) | 2524 s |
| MMA | c = 2.467, V = 0.500 | 8.30 | yes | 2355 s |

MMA removes the failure, but not the underlying cost: on this problem deep refinement gives no better design than a uniform mesh of size 4 (c = 2.354 in 116 s with IPOPT, section 6), and each MMA stage on 20 000 DOF takes 12–25 minutes. The robustness gain is that the run ends with a feasible design instead of an infeasible one.

**Limitations.**
- MMA runs usually end at the iteration limit of each outer loop (`converged` false), like IPOPT; the designs are feasible but not certified optimal.
- With the frequency objective MMA needed 600 iterations and was slower than IPOPT (the eigenvalue bounds change between loops and the per-loop stop test is rarely met).
- The step limit and asymptote settings were tuned on the problems above; other problems may need `move` (outer) adjustments.

### 3.15 Protected regions at loads and supports (`tests/test_protect.py`)

At a point load or support the linear-elastic stress is singular, so a stress limit that includes the neighbouring elements cannot be met. Since 0.14.0, with a stress objective or constraint, AdaptOSOP keeps the elements within a radius of 1.5 h (h = `mesh.h`, a fixed length on adaptive meshes) of every point-like load and support solid and leaves them out of the stress measure (`optimization.protect`). A load or support is point-like if it acts on a face smaller than 4 h² (2D: an edge shorter than 4 h) or on nodes that span less than 2 h.

2D L-bracket, force on a 1 mm edge, minimum volume with a von Mises limit of 60 (MMA, uniform mesh):

| | h = 2.5 | h = 1.25 |
|---|---|---|
| No protection | infeasible, peak 111 at the load | infeasible, peak 111 at the load |
| Default protection (radius 1.5 h) | feasible, V = 0.464 | feasible, V = 0.764 |
| 8 mm solid pad (`passive_solid`) | feasible, V = 0.440 | feasible, V = 0.727 |

The automatic region gives nearly the design of a hand-made pad; the protected volume is 0.2% of the part. The higher volume on the finer mesh is caused by the re-entrant corner, whose stress is also singular (the pad shows the same effect). With the adaptive mesh (default) the protected run is feasible as well (V = 0.70, final elements down to h/2).

**Large faces.** Protection was also tried on the four 3D parts of the robustness matrix (section 6.1), whose supports are clamped faces or bolt holes. On the compliance + stress problems with V = 0.3 the stress limit is exceeded over hundreds of elements, most of them more than 3 h from any load or support. Protecting the supports used about 10% of the volume, and the peak moved to the edge of the band and rose (box: 65 to 97; bracket plate: 37, unchanged). These problems are infeasible by construction: the minimum-volume runs with the same stress limits need V = 0.47–0.63. Large faces are therefore not protected by default (`"anchors": "all"` does it on request).

### 3.16 Coupled optimization: heat, thermal stress, large deformation (`opt_heat_conduction`, `opt_thermoelastic`, `opt_hyperelastic_snap`)

Since 0.18.0 the gradient-based topology optimization runs on three analyses besides linear statics (`adaptosop/opt/coupled.py`, [Coupled optimization](user-guide/coupled-optimization.md)):

- **Steady heat conduction.** Conductivity \(k(x) = k(k_\text{min} + (1-k_\text{min})x^p)\), objective or constraint thermal compliance \(\mathbf{q}^T\mathbf{T}\).
- **Thermal stress.** Compliance under the mechanical load plus the design-dependent thermal load. The temperature is uniform, or solved by conduction on the same design; the conduction coupling is included in the adjoint.
- **Hyperelasticity.** End compliance of the neo-Hookean large-deformation analysis, with the energy interpolation of Wang et al. (2014) and load continuation.

All sensitivities are adjoint derivatives. Central finite differences agree to 1e-7 or better: 2D and 3D, zero and non-zero fixed temperatures, convection, the conduction-coupled thermal load, and hyperelastic designs with void regions (tests in `tests/test_coupled_opt.py`). For the solid design each model reproduces the plain analysis (`solve_heat`, `solve_thermal_stress`, `solve_hyperelastic`) to round-off.

| Benchmark | Problem | Result |
|---|---|---|
| `opt_heat_conduction` | volume-to-point heat conduction, 60 × 60, 30% conductor | tree-like design; thermal compliance 2.24 = 0.069 × the uniform material |
| `opt_thermoelastic` | clamped beam, 80 × 40, mid-span load + uniform heating, 40% | thermoelastic design 22.6% stiffer when heated than the design optimized for the mechanical load alone |
| `opt_hyperelastic_snap` | clamped beam, 80 × 20, mid-span load deflecting it by 0.23 H, 30% | the linear design (an arch) snaps through at 0.86 of the load; the nonlinear design hangs from the supports and carries it (Buhl et al. 2000) |

Three findings shaped the nonlinear implementation:

- **Interpolation threshold.** With Wang et al.'s threshold \(x_0 = 0.01\), filtered designs kept many elements just above it (densities 0.015–0.12, stiffness below \(10^{-3}E\)). These elements were fully nonlinear and distorted until Newton's method failed, so the default is \(x_0 = 0.1\).
- **Load continuation.** The uniform initial design (V = 0.3) carried only about 20% of the benchmark load. The load factor starts at 80% of what the initial design carries and is raised after every outer loop.
- **Tangent solver.** The tangent matrix of a design with void regions is indefinite and very ill-conditioned. PARDISO's symmetric indefinite mode (mtype −2) returned Newton corrections with 35–94% error (residual 2e-7), so Newton's method stalled. The general LU (mtype 11) is exact to 1e-13 at the same speed; without PARDISO, SuperLU is used.

The thermoelastic compliance is a weak objective when the thermal load dominates (Gao & Zhang 2010): with a three times larger temperature rise the design kept many intermediate densities, and with Heaviside projection it used only 0.33 of the allowed 0.4 of the volume.

### 3.17 Fully distributed topology optimization (`opt_distributed`)

Since 0.19.0, `adaptosop.dist` runs compliance topology optimization with every MPI rank holding only its block of a structured grid: nodes and elements (PETSc DMDA), densities, filter rows (a distributed matrix), part of the stiffness matrix and its share of the MMA update ([Distributed optimization](user-guide/distributed-optimization.md)). The design follows TopOpt_in_PETSc (Aage et al. 2015):

- **Solver.** CG with geometric multigrid on a nested grid hierarchy: Galerkin coarse operators, symmetric SOR smoothing and a direct solve on the coarsest grid. GMRES takes over when round-off makes the preconditioner look indefinite to CG.
- **MMA.** The MMA dual problem uses global sums, reduced on rank 0 and broadcast so that all ranks take identical dual steps (`allsum` hook in `adaptosop.opt.mma`).

**Verification.**

- The distributed solve matches AdaptOSOP's serial direct solver to 1e-8 (2D and 3D, geometric and algebraic multigrid).
- The filter's chain rule is its exact transpose.
- MMA on a split vector takes the same step as MMA on the whole vector.
- 2 MPI ranks reproduce 1 rank to 7e-10 (`tests/test_distributed.py`).
- In `opt_distributed` (half MBB beam, 120 × 40), the serial solver re-analyses the distributed design to 3e-13. The design's compliance (205.1, 56 iterations) is 2.2 % above that of AdaptOSOP's serial MMA optimizer on the same grid (200.6, 305 iterations).

**Scaling** (3D cantilever, 8 iterations, idle 4-core machine):

| DOF | 1 rank | 2 ranks | 4 ranks | Memory of the largest rank (1 → 4 ranks) |
|---|---|---|---|---|
| 0.70 M | 192 s | 105 s | 58 s | 1 357 → 681 MB |
| 1.64 M | 306 s | 165 s | 98 s | 2 917 → 1 339 MB |

Two choices were measured on the way:

- **Smoother.** PETSc's default Chebyshev/Jacobi smoother made CG stop with an indefinite preconditioner after about 10 iterations of a 2D run on 2 ranks; symmetric SOR does not.
- **Coarse operators.** The all-at-once triple product saves 30 % of the memory per rank but makes the solves about 35 % slower, so it is an option (`low_memory`), not the default.

### 3.18 MFEM as the FEM core (`opt_mfem`)

Since 0.20.0, `adaptosop.mfem_core` runs the same compliance problem on an **unstructured** mesh of any AdaptOSOP geometry, with MFEM (PyMFEM, BSD-3-Clause) as the FEM core ([MFEM as the FEM core](user-guide/mfem-backend.md)). Rank 0 meshes with Gmsh and writes the mesh in MFEM's format (element attributes for passive sets, boundary attributes for the named facet groups); MFEM partitions it with METIS and refines it uniformly in parallel. Elasticity uses H1 elements of order 1 or 2 with CG and hypre BoomerAMG; the densities are piecewise constant (L2) and filtered with the PDE filter of Lazarov and Sigmund (2011), whose forward map is \(\tilde\rho = V^{-1} B A^{-1} B^T \rho\) (A: r² × diffusion + mass on H1, B: mixed L2–H1 mass matrix, V: element volumes) and whose chain rule is its transpose. Sensitivities use element matrices computed once for unit stiffness; MMA and the stopping rules are those of section 3.17.

**Verification.**

- On the 3D L-bracket, MFEM reproduces AdaptOSOP's serial compliance to 1e-8 for linear and quadratic tetrahedra; on the 2D bracket (plane stress, thickness 8) to 1e-12. The sum of the element energies equals the compliance.
- The filter keeps constants (1e-13) and its chain rule is its transpose (1e-14); the filtered compliance gradient matches central differences to 1e-7, on 1 and 3 ranks.
- In `opt_mfem` (2D bracket, 7 375 triangles), AdaptOSOP's serial solver re-analyses the MFEM design to 4e-13. The design has the topology of AdaptOSOP's serial MMA design; its compliance (97.6, 300 iterations) is 5.5 % above the serial one (92.6, 305 iterations), because the PDE filter leaves wider gray edges than the density filter of the same radius. 2 ranks reproduce 1 rank to 5e-9.

**Scaling** (3D L-bracket refined twice in parallel: 337 856 tetrahedra, 200 913 DOF, 20 iterations, idle 4-core machine): 628 s on 1 rank, 346 s on 2, 214 s on 4; memory of the largest rank 1 654 → 627 MB. The solves take 90 % of the time; the mean CG iteration count (88–89) does not depend on the number of ranks.

Two findings on the way:

- **AMG setup.** hypre's systems AMG must be told how the vector DOF are ordered. With the nodes ordered by vector dimension and the elasticity options (rigid-body modes), the CG iterations of the quadratic 2D bracket fell from about 500 to about 20 and the run became 5 times faster. In 3D, the elasticity options cost more than they save, so the systems options are used there.
- **Quadratic tetrahedra.** BoomerAMG is slow on them (a 24 000 DOF solve takes 13 s on 4 ranks); linear elements with parallel refinement are the better choice in 3D.

## 4. Adaptive mesh refinement

### 4.1 Adaptive FEM (`amr_kirsch`)
- Error estimate: Zienkiewicz–Zhu type estimator.
- New element sizes: from error equidistribution.
- Remeshing: Gmsh with a background size field.
- Accuracy check: the **exact error** from the Kirsch solution.

| | DOF | Relative energy error |
|---|---|---|
| Uniform h = 0.05 | 23 052 | 1.04% |
| Uniform h = 0.025 | 90 672 | 0.53% |
| **AMR, cycle 4** | **22 210** | **0.47%** |

- Uniform refinement needs **about 115 000 DOF (5.2×)** to reach the same error.
- The estimator effectivity index is 0.96–0.99, so the estimate is close to the true error.

![amr kirsch](benchmarks/amr_kirsch.png)

### 4.2 Adaptive Structural Optimization – automotive bracket (`amr_topology_bracket`)
Each cycle of the loop:
1. Solve the FEM problem.
2. Estimate the error with a strain-form estimator. It is stiffness-weighted, so void regions do not pollute it.
3. Compute the |∇ρ| design indicator.
4. Mark elements (Dörfler marking for the error).
5. Refine where the error is high and at structural boundaries; coarsen voids.
6. Remesh.
7. **Transfer the density field** to the new mesh (P1 interpolation).
8. **Restore the volume constraint.**
9. Continue SIMP–OC.

| | Compliance | DOF | Time |
|---|---|---|---|
| Uniform mesh h = 0.75 | 96.70 | 29 792 | 10.5 s |
| **Adaptive (3 cycles)** | **96.71** (+0.01%) | **19 650** (66%) | **6.7 s** (1.6× faster) |

The volume fraction stays at exactly 0.400 after each remeshing.

![amr bracket](benchmarks/amr_bracket.png)

### 4.3 Open research questions
1. **Is the error lower at the same number of DOF?** Yes. For pure FEM at about 22k DOF, the error is 2.2× lower, and reaching the same error takes 5.2× fewer DOF. For topology optimization, the same compliance was reached with 66% of the DOF. In 3D (tet4), reaching the same exact error takes 6.6× fewer DOF.
2. **How should the error indicator and the sensitivity be combined?** One scheme is implemented: each indicator marks elements independently (Dörfler marking for the error, a threshold for |∇ρ|), and void regions are coarsened. Weighted combinations, direct sensitivity use and goal-oriented indicators still need to be studied.
3. **What is the effect on convergence and run time?** Run time was 1.6× shorter on the bracket (2.8× before SIMP runs also stopped on a stationary compliance, which shortened the uniform run more than the adaptive one). A wider study across problems and parameters is needed, including the stability of the convergence history after remeshing.

These findings come from a small set of standard problems on one machine. The benchmark set should be extended before publication.

### 4.4 3D adaptive FEM (`amr_kirsch_3d`)
**Test problem.** A thick quarter plate with a cylindrical hole (`plate_with_hole_3d`, T = 0.5):
- w = 0 on both faces, so the state is plane strain;
- loaded with the exact Kirsch tractions.

The in-plane Kirsch stresses do not depend on the material, so the exact 3D solution is known, with σzz = ν(σxx + σyy). The error is therefore measured exactly.

**Method.**
- Estimator: the ZZ estimator for tet4.
- Size update: \(h_{new} = h(\eta_t/\eta_e)^{2/5}\).
- Remeshing: of the CAD solid, through a Gmsh size callback.
- Field transfer: P1, by barycentric point location.

| | DOF | Relative energy error |
|---|---|---|
| Uniform h = 0.25 | 4 125 | 5.17% |
| Uniform h = 0.13 | 20 244 | 3.34% |
| **AMR, cycle 3** | **4 227** | **3.04%** |

Results:
- Uniform refinement needs about 27 800 DOF (**6.6×**) for the same error. The gain is larger than in 2D because the number of DOF grows as h⁻³.
- Effectivity index 0.91–0.96.

![3D AMR](benchmarks/amr_kirsch_3d.png)

Adaptive topology optimization uses the same machinery in 3D (`test_adaptive_topology_3d`).

### 4.5 AMR with quadratic elements (`amr_kirsch_quadratic`)
**Estimator.** For quadratic elements the recovered strain comes from superconvergent patch recovery (SPR): around each vertex, a complete quadratic polynomial is fitted by least squares to the strains at the sampling points of the patch (stiffness rule of tri6/tet10, reduced Gauss points of quad8/quad9/hex20) and evaluated at the patch nodes. A linear strain field is recovered exactly (tested for all five quadratic elements). Since 0.24.0 the same recovery gives the nodal stress (`von_mises_nodal`, `max_von_mises`) of static analyses ([#22](https://github.com/D-NguyenKien/AdaptOSOP/issues/22)): on a clamped tet10 beam (1000 × 50 × 100 mm, 1 MPa) the mid-span bending stress is 25.04 MPa with 40 mm elements against 25 MPa from beam theory, where the average of the centroid stresses gave 20.1 MPa. The size update uses \(h_{new} = h(\eta_t/\eta_e)^{1/(2+d/2)}\).

| Problem | Final adaptive mesh | Uniform DOF for the same error | Effectivity |
|---|---|---|---|
| 2D Kirsch plate, tri6 | 22 398 DOF, error 1.8e-4 | **7.0×** more | 0.96–1.00 |
| 3D thick plate, tet10 | 14 661 DOF, error 2.8e-3 | **5.6×** more | 0.89–0.92 |

![Quadratic AMR](benchmarks/amr_kirsch_quadratic.png)

### 4.6 Adaptive topology optimization with frequency and IPOPT (`amr_topology_frequency`, `amr_topology_stress`)
The adaptive loop now drives the frequency OC optimizer and the gradient-based optimizer. For the frequency objective, the ZZ indicator is computed from the first mode shape.

| Benchmark | Adaptive | Uniform mesh at h_min |
|---|---|---|
| `amr_topology_frequency` (beam 8 × 1 with mid-span mass, h_min = 0.05) | ω1 = **2.486**, 3068 DOF, 16 s | ω1 = 2.456, 7776 DOF, 53 s |
| `amr_topology_stress` (L-bracket, IPOPT, V ≤ 0.5, vM ≤ 60, h_min = 1.5) | c = **26.69**, max vM 61.2, 5182 DOF, 90 s | c = 27.15, max vM 58.9, 7102 DOF, 153 s |

In both cases the adaptive run reaches an equal or better objective with fewer DOF and in less time. The adaptive stress design exceeds the stress limit by 2% (within the 5% p-norm tolerance), the uniform one does not.

![Adaptive frequency](benchmarks/amr_frequency.png)

![Adaptive stress-constrained](benchmarks/amr_stress.png)

## 5. Design export (`cad_export_reanalysis`)

**Implemented** (`adaptosop.export`, `adaptosop export`, the `export` key of a topology optimization):
- element densities are averaged to the nodes; the region \(\rho \ge s\) of the piecewise-linear field is extracted by marching triangles (2D; quadrilaterals split into four triangles) or marching tetrahedra (3D; hexahedra split into 24 tetrahedra about face and body centres, so that the surface is watertight);
- the threshold \(s\) keeps the volume of the density design; the region measure is computed exactly per simplex;
- Taubin smoothing, followed by a common offset that restores the volume; small disconnected pieces are removed. In 2D the points stay on their mesh edges, so the curve cannot intersect itself. In 3D (since 0.23.0, [#16](https://github.com/D-NguyenKien/AdaptOSOP/issues/16)) points inside the domain move freely by at most half their mesh edge, points on the domain boundary slide along their edges, and moves that fold a facet are undone; the volume offset follows the vertex normals. Keeping every 3D point on its edge, as before, removed most of the smoothing: on a cylinder (h = 1) the median angle between neighbouring facets rose from 9.5° to 13.2° with 10 passes; it now falls to 3.8°;
- 2D: B-spline iso-lines and straight boundary segments become OpenCASCADE faces with holes, written as a planar STEP face and as a STEP solid extruded to the thickness, and meshed to a binary STL;
- 3D: closed, outward-oriented binary STL and an AP214 STEP solid with smooth faces (`adaptosop.export_smooth`, 0.16.0): the triangle surface is cut into disk-shaped patches about 8 edge lengths across (sharp edges above 40° always separate patches; farthest-point seeds, geodesic assignment, splitting of non-disk patches), patch boundaries become interpolating B-splines, each patch an OpenCASCADE filling surface (or a plane), and the faces of each closed surface are sewn into a shell (cavities and separate parts included). The solid volume (within 3%), the vertex-to-face distance (within 1.5 edge lengths) and the re-imported file are checked; the construction runs in a child process with a time limit and falls back to a faceted B-rep STEP file. Since 0.17.0 patches below 0.1 × the target area, and patches whose filling fails, are merged into a neighbour. L-bracket (`lbracket3d_adaptive`): 140 faces (86 B-spline, 54 planar) for 14 942 triangles, volume 0.3%, distance max 0.62 / mean 0.05 edge lengths, 4 s; since 0.23.1 ([#20](https://github.com/D-NguyenKien/AdaptOSOP/issues/20)) the fillings, which met their boundary curves only within a fraction of a millimetre and gave lumpy solids that Gmsh rejected as self-intersecting, are replaced by fitted faces: the surface is first refined by one level of Loop subdivision with crease rules at the domain faces (volume restored by a normal offset), node skins thinner than 0.25 of an element on the domain boundary are removed, the patch boundaries are straightened by a guarded majority filter, each chain becomes a least-squares cubic B-spline (clamped ends, bending penalty) onto which the chain vertices are moved (with a harmonic falloff over three rings), and each curved patch a least-squares bicubic B-spline height field over its mean plane (curve samples weighted 100, bending penalty 0.1), trimmed by the shared 3D curves; patches that do not project one-to-one, or that OpenCASCADE cannot trim, keep a filling. All faces are sewn together, flat regions on a domain face are single plane faces with holes, and every attempt must also pass the Gmsh mesh check. FreeCAD bracket of #20 (61 352 triangles): 194 B-spline and 8 plane faces, volume 0.05%, distance max 0.14 / mean 0.006 edge lengths, 19 566 tetrahedra in 7 s, 71 s in all. Since 0.24.0 only flat patches become plane faces (a curved domain face, such as a bolt hole touched by the design, is patched like the rest), the height fields are solved as sparse normal equations, and the trimmed faces are checked once after all are made (bracket: 193 + 22 faces in 41 s). The very smooth design (`design_smooth.*`, 0.24.0) replaces the nodal densities by a moving-least-squares blend of the element densities (linear basis, Wendland C2 weight, radius 2.5 element sizes, exact for linear fields up to the domain boundary): the iso-surface of the blend is moved onto its level set by Newton steps along the gradient (domain-face vertices restricted to their plane or line, alternated with tangential relaxation), the level is set by a secant iteration on the enclosed volume, and the STEP is fitted with patches of 12 edge lengths and knots every 0.75 edge lengths; the numbers of parts and through-holes (genus) are compared with the plain export. A Shepard (zeroth-order) blend lowered the density at the domain boundary and pulled the bracket away from its supports (compliance × 1.6 at 2.3 element sizes); with the linear basis the re-analysed very smooth bracket deflects 22% less than `design.step`;
- `stl_file` geometry: a closed STL (with cavities) is filled with tetrahedra, so that exported designs can be analysed again.

The benchmark optimizes SIMP cantilevers (load window at the tip, rmin = 3 elements, V = 0.3), exports them, meshes the files again and re-analyses them with the same supports and load:

| Case | Exported volume / design | Files read back | Re-analysis / design compliance |
|---|---|---|---|
| 2D, 80 × 40 quad4 → STEP face, tri6 (9 679 elements) | **1.000** | re-meshed face area +0.1%, STL volume 0.3% | **0.982** |
| 3D, 32 × 8 × 8 hex8 → STL (13 184 triangles), tet10 (34 384 elements) | **0.999** | STEP solid meshed again with tet10 (34 296 elements): **0.932**; the smooth STEP failed the meshing check (overlapping boundary facets), so the faceted STEP was written (volume exact, < 1e-9) | **0.932** (0.951 against the thresholded design on hex20) |

The exported shapes are slightly stiffer than the density designs, which still contain penalized intermediate densities. Two limits were found in the studies: members must be about three elements thick (on 24 × 6 × 6 hex8 with thinner members the exported design was 54% more compliant), and with rmin ≤ 2 elements SIMP can join diagonal members at a single node, which the exported shape cuts apart (40 × 20 cantilever: 13 times more compliant). OpenCASCADE's own mass properties of B-spline bounded faces are approximate by several percent, so the 2D files are checked by meshing. Since 0.23.0 every smooth 3D STEP solid is meshed once with Gmsh in a child process with a time and memory limit, and replaced by the faceted solid when that fails ([#17](https://github.com/D-NguyenKien/AdaptOSOP/issues/17)). The smooth STEP of this benchmark is such a case: with 0.22.2, Gmsh did not finish meshing it within 12 minutes; Gmsh now reports overlapping boundary facets on two B-spline faces after 2 s. Up to 0.22 the 3D STL re-analysis gave 0.946 (0.964 against hex20); the smoother 0.23 surface gives 0.932 (0.951).

![Design export and re-analysis](benchmarks/export_reanalysis.png)

## 6. Workflow

One JSON project file describes the whole chain: geometry → mesh → material → constraints and loads → optimization. `adaptosop validate` checks it without solving, and `adaptosop run` produces a result folder with provenance. Thirty-seven example projects are in `examples/`.

**FreeCAD workbench (0.17.0).** `adaptosop/freecad_workbench/AdaptOSOP` is a FreeCAD workbench (installed with `adaptosop freecad install`). A study is a document group that links the solid and holds supports and loads (Part::FeaturePython objects that reference faces); material, problem (minimum compliance, with or without a stress limit, or minimum volume with a stress limit), mesh size and optimizer are properties. *Run* exports the solid to STEP, writes the AdaptOSOP project (a `cad_file` geometry whose groups are points on the selected faces, a total force converted to a traction over the face area) and runs `adaptosop run` as a separate process (its own Python; FreeCAD's library paths are removed from its environment), polled by a timer so that FreeCAD stays responsive. The design (`design.step`) is imported into the document. The new `points` group selector picks, for each point, the boundary entity within `tol` (default 1e-4 × model size) of it, preferring the trimmed face that contains it when the untrimmed surfaces of several faces pass through the point; a point near no face is an error. Tested: the project builder and selector with pytest; a complete study inside `freecadcmd`; the GUI commands (new study, support, load, check, run in the background, import) in FreeCAD 26.3 under Xvfb, including saving and reopening the document.

**Results viewing (0.23.0).** Every run writes `results.html`, a single self-contained page: the corner connectivity of the mesh, the scalar fields and the displacement are embedded as base64 float32 arrays, and a WebGL viewer (no external library) draws the boundary of the region where the nodal density exceeds a threshold. Quadrilaterals are split into 4 triangles and hexahedra into 24 tetrahedra around shared face and body centres; the iso-surface of the linearly interpolated density (marching tetrahedra) is clipped by the section plane, the section face is clipped by the iso-surface and the outer faces of the mesh by both, so every vertex is a weighted sum of at most four nodes and values are interpolated. Vertices are keyed by their nodes, so neighbouring elements share them; the iso-surface gets six Taubin passes (λ = 0.5, μ = −0.53) with the outer and section faces fixed, and normals are averaged over faces meeting at less than about 50°. Colours come from a 256-entry texture of FreeCAD's blue–cyan–green–yellow–red map, the same map PyVista uses, and the default range is that of the shown region (nodes inside it and vertices of its surface), as a FreeCAD scalar clip gives it. Labels carry units from the project key `units`. Above 40 MB of data, a 3D page keeps only the smoothed design surface of the STL export, with the values of the nearest node. `adaptosop view` opens `results.vtu` with PyVista (a scalar clip on `density_nodal`, warp, clip, plot over a line; off-screen pictures and GIF animations of the deformation). The VTU file adds `density_nodal` (volume-weighted nodal average) and `results.json` the largest displacement. In FreeCAD, the workbench loads `results.vtu` into a FEM post-processing pipeline: a scalar clip on `density_nodal` at 0.5 followed by a parallel branch with a warp, a plane clip and a line sample; the warp factor is set for a displacement of 10 % of the part size, with the scale of FreeCAD's warp filter (1000 in FreeCAD 26.3, which reads the vector field in metres) measured on a one-element model. Tested: the page payload for tri3, quad4, quad8, hex8 and hex20 meshes (the simplices fill the domain exactly once; the outer faces of 3D meshes are oriented outward, checked by the divergence theorem) and the surface mode; the units; the page in headless Chromium (no script errors, sections change the drawn triangles); the viewer's threshold, section and scale; the pipeline inside `freecadcmd`; the result views in FreeCAD's GUI under Xvfb.

**Adaptive mesh by default.** Since 0.10.0 topology optimization (SIMP, frequency, MMA / GCMMA / IPOPT / SLSQP) runs on an adaptive mesh unless the project sets `"adaptive": false` or `adaptosop run --no-adaptive` is used; `mesh.h` is then the design resolution (start 2h, refined to h/2 along the design boundary, coarsened to 4h in the void). BESO, quadrilateral/hexahedral and quadratic meshes run on a uniform mesh, and the log, `results.json` and `adaptosop validate` report the choice and the reason.

| 3D L-bracket (tet4) | Adaptive mesh | Uniform mesh |
|---|---|---|
| SIMP + projection, V = 0.4 (`lbracket3d_adaptive` / `_uniform`) | c = **2.887**, 20 922 DOF, 227 s | c = 2.895, 26 592 DOF (h = 2), 271 s |
| IPOPT, V ≤ 0.5, vM ≤ 8 (`lbracket3d_stress_ipopt`, one cycle) | c = 2.375, vM 6.94, 6 189 DOF, 237 s | c = **2.354**, vM 6.14, 4 743 DOF (h = 4), 116 s |

In 3D the adaptive mesh matches the uniform design with about 20% fewer DOF for compliance, and brings no gain for the stress-constrained IPOPT problem; with deeper refinement (20 000 DOF) IPOPT failed in its restoration phase; since 0.11.0 it falls back to MMA, which ends feasible (section 3.14).

![3D L-bracket on adaptive and uniform meshes](figures/lbracket3d_adaptive.png)

### 6.1 Robustness test matrix {#robustness-test-matrix}

`python -m adaptosop.benchmarks.robustness OUTDIR` runs every configuration on four 3D parts: a cantilever box, an L-bracket, a bracket plate with holes and an angle bracket imported from STEP (`cad_angle`). Each case is a separate `adaptosop run` with default settings (adaptive mesh included) and a time limit of 600 s. The limits are derived from the solid part: stress limit 2.5 × the 99th-percentile von Mises stress, frequency limit 0.8 × its first frequency, buckling limit 0.3 × its first load factor, volume fraction 0.3. A case is *ok* when it ends with all constraints met, *infeasible* when it ends with a violated constraint, and *timeout* when it does not finish in time. The runs used a shared 4-core machine.

**Baseline (0.11.0, default mesh, 12 configurations × 4 parts).** 15 of 48 cases ended ok, 3 infeasible (BESO with a stress objective), and 30 timed out. All four OC/BESO configurations finish in 9–365 s. Every MMA, GCMMA and IPOPT configuration with stress, frequency or buckling responses exceeded 600 s except two on the smallest part. On this machine the gradient-based 3D runs with default settings need longer than the time limit, which is what the pre-flight run-time estimate ([Reliability](user-guide/reliability.md)) now warns about.

**Gradient-based configurations on a coarser mesh (`--coarse 2`, mesh size and filter radius doubled), 0.11.0 against 0.12.0:**

| Configuration (4 parts each) | 0.11.0 | 0.12.0 |
|---|---|---|
| compliance + stress (MMA, IPOPT, GCMMA) | 0/12 ok, 12 infeasible | 0/12 ok, 12 infeasible, warned by pre-flight |
| volume + stress (MMA, IPOPT) | 8/8 ok | 8/8 ok |
| frequency, compliance + frequency (MMA) | 8/8 ok | 8/8 ok |
| compliance + buckling (MMA) | 0/4 ok, 2 infeasible, 2 timeouts | 1/4 ok, 3 timeouts |
| **Total** | **16/32 ok**, 94 min | **17/32 ok**, 109 min |

- **Compliance + stress is infeasible by construction.** At V = 0.3 the minimum-compliance design already reaches 2.1–5.4 times the stress limit (the limit asks for a stress reduction of 52–81%). In 0.12.0 the pre-flight check reports this before the run starts, and also reports the stress singularities at the point load and the re-entrant corner of the L-bracket. The automatic retries (uniform mesh, then the other optimizer) do not make these problems feasible, but the best attempt is kept: with MMA the remaining maximum stress is 13–27% lower than in 0.11.0 (box: 90.9 against 124.7; L-bracket 18.5 against 21.9; bracket plate 58.8 against 67.4; angle 57.4 against 68.6), and none of the 0.12.0 results violates the volume limit, against four of the twelve in 0.11.0.
- **Buckling.** The L-bracket, infeasible in 0.11.0 (volume 0.335 > 0.3), ends feasible in 0.12.0 after the retry on a uniform mesh. The angle bracket, infeasible after 583 s in 0.11.0, now runs past the time limit because the retries add to the run time. The buckling constraint on 3D adaptive meshes remains the slowest configuration.
- **Cost.** The retries make failing cases slower: the same matrix took 109 min instead of 94 min. Cases that succeed at the first attempt take the same time within the machine-load noise (±30%).

These results say that 0.12.0 reports unreachable limits earlier and returns better best-effort designs, not that it solves problems that have no solution. A stress limit that the minimum-compliance design misses by a factor of three needs more material or a different load introduction, which is what the pre-flight message says.

**Default mesh, 0.13.0.** After the speed-ups of 0.13.0 (section 6.2) the full matrix was run again with the default mesh, two jobs at a time with two threads each, 600 s per case:

| Configuration (4 parts each) | 0.11.0 | 0.13.0 |
|---|---|---|
| SIMP compliance | 4/4 ok, 133–365 s | 4/4 ok, 78–122 s |
| BESO compliance, BESO stress objective | 5/8 ok, 3 infeasible | 8/8 ok, 5–17 s |
| OC frequency | 4/4 ok | 4/4 ok |
| compliance + stress (MMA, IPOPT, GCMMA) | 0/12 ok, 12 timeouts | 3/12 ok (angle bracket), 9 infeasible, 129–472 s |
| volume + stress (MMA, IPOPT) | 0/8 ok, 8 timeouts | 8/8 ok, 112–208 s |
| frequency objective (MMA) | 1/4 ok, 3 timeouts | 1/4 ok, 3 timeouts |
| compliance + frequency (MMA) | 1/4 ok, 3 timeouts | 4/4 ok, 166–327 s |
| compliance + buckling (MMA) | 0/4 ok, 4 timeouts | 0/4 ok, 4 timeouts |
| **Total** | **15/48 ok**, 30 timeouts, 334 min | **32/48 ok**, 7 timeouts, 181 min |

The BESO stress-objective cases were fixed in 0.12.0 (loaded elements kept solid). The other gains come from the speed of 0.13.0: SIMP is 2–3 times faster, and 23 of the 30 timeouts now finish. With the default mesh the compliance + stress problems are still infeasible on three parts, with the maximum stress 1.8–2.0 times the limit (2.3–3.0 times on the coarse mesh above), and feasible on the angle bracket. The remaining timeouts are the frequency objective (bound formulation, 20 outer loops) and the buckling constraint.

**Buckling and mesh refinement.** The buckling limit of the matrix is 0.3 times the first load factor of the solid part on the uniform mesh. With linear tetrahedra this load factor falls as the mesh is refined: 1082 at h = 4, 762 at h = 2 and 708 at h = 1.5 for the L-bracket. A design that meets the limit on the uniform mesh (it does after the retry, in 38 s) therefore does not meet it on the refined adaptive mesh, where the same load factor is computed more accurately: the adaptive attempt ends with volume 0.38 instead of 0.30. The coarse-mesh result is not the better design, only the less accurate one. Pre-flight now says this for buckling problems with linear elements and suggests checking the design on a finer mesh or with quadratic elements.

**Faster buckling constraint, 0.21.0.** The compliance + buckling configuration was the slowest of the matrix: 4 timeouts in 0.13.0. Three changes, measured on the box (3 087 DOF, 40 MMA iterations, profile): 206 s → 93 s; for a 3D model with 10 000 DOF one buckling evaluation takes 0.82 s instead of 1.41 s (52 PARDISO solves instead of 113).

- Shift-invert Lanczos from the second design on (section 3.11): about 3 times fewer solves per eigenvalue problem.
- The compliance analysis lends its factorization of \(K\) to the eigenvalue and adjoint solves, so \(K\) is assembled and factorized once per design.
- In 3D optimization loops PARDISO is used from 1 500 free DOF (4 000 in 2D): 3D stiffness matrices fill more, and PARDISO's numerical refactorization with the analysis kept is 10–15 times faster than SuperLU there.

A buckling run whose last 60 MMA iterations (of at least 120) stay infeasible without improving the violation by 2 % or the objective by 0.5 % now stops and reports the stall instead of running to the iteration limit.

| Part | 0.13.0 | 0.21.0 |
|---|---|---|
| box | timeout | timeout (infeasible: 46 % above the limit on the uniform mesh) |
| L-bracket | timeout | **ok, 288 s** |
| bracket plate | timeout | **ok, 319 s** |
| angle bracket | timeout | timeout (ok in 712 s without the time limit) |

The L-bracket run with output takes 230 s instead of 794 s. The remaining timeouts are a design that cannot meet the limit and a part that needs 12 minutes.

**Feasible stress limits and infeasible-by-design cases, 0.15.0.** The compliance + stress limits above (2.5 × the 99th-percentile stress of the solid part) were chosen independently of the volume limit, so three of the four parts could not meet them with V = 0.3: the minimum-volume runs with the same limits need V = 0.47–0.63. Since 0.15.0 the matrix sets the stress limit of the compliance + stress problems to 0.9 × the peak stress of the quick minimum-compliance design at V = 0.3 (the design of the pre-flight check): the limit is active (a 10% stress reduction) and attainable. The old limit is kept in one configuration per part, `mma_compliance_stress_tight`, which is infeasible on purpose and checks the advice of `on_infeasible` (default `"suggest"`, [Reliability](user-guide/reliability.md#when-the-limits-need-more-material)). Default mesh, two jobs with two threads each, 600 s per case:

| Configuration (4 parts each) | 0.13.0 (old limit) | 0.15.0 |
|---|---|---|
| compliance + stress (MMA, IPOPT, GCMMA), limit 0.9 × compliance-design stress | – | **12/12 ok**, 119–449 s |
| compliance + stress (MMA), old limit (`_tight`) | 0/3 ok, 3 infeasible, 236–305 s (angle bracket ok) | 3/3 recognised with the volume needed, 151–230 s (angle bracket ok, 193 s) |

| Part | Volume needed (companion run, uniform mesh) | Suggested volume limit | Minimum-volume run with the same limit (adaptive, section above) |
|---|---|---|---|
| box | 0.444 | 0.466 | 0.483 |
| L-bracket | 0.432 | 0.454 | 0.521 |
| bracket plate | 0.449 | 0.471 | 0.478 |

- **The new limits are met by every optimizer on every part, but on three parts only on the uniform mesh.** In 9 of the 12 cases the adaptive attempt ended above the limit (box 5–8%, L-bracket 5–29%, angle bracket 58–75%), and the automatic retry on a uniform mesh met it. The limit was derived on the uniform mesh; the refined adaptive mesh resolves the stress peaks at corners and edges better and finds higher stresses there (the same effect as for buckling below). The uniform-mesh design is therefore not safer, only less accurately analysed: a stress limit should be checked on the mesh it was set on. The bracket plate met the limit at the first, adaptive attempt.
- **Infeasible by design.** After the first attempt AdaptOSOP solved the minimum-volume companion problem (17–25 s), found that the limit needs about 0.44 of the volume instead of 0.3, skipped the retries and reported the volume needed. The `_tight` cases are now 53–75 s faster than in 0.13.0, where two retries ran in vain. On the angle bracket the old limit is attainable (the compliance-design stress there is only 1.15 times the limit) and the case ends ok.
- **The suggestion is a lower bound.** The companion runs on a uniform mesh; the minimum-volume runs on the adaptive mesh needed 2–20% more material (0.478–0.521). With `"on_infeasible": "relax_volume"` the box ended feasible at the suggested 0.466 (stress 33.0 for a limit of 32.2, within the 5% tolerance of the p-norm).

### 6.2 Linear solvers and parallel runs

The optimization loops keep one solver object per run (`adaptosop.fem.linsolve`), which reuses the factorization for adjoint and eigenvalue solves, keeps PARDISO's symbolic analysis and the multigrid hierarchy across iterations and warm-starts CG. `"solver": {"method": "auto"}` chooses SuperLU, Intel MKL PARDISO (pypardiso), PETSc GAMG or pyamg by problem size; under `mpiexec` the PETSc method assembles and solves in parallel. The global matrix is assembled into a fixed sparsity pattern (one weighted sum per entry) instead of being sorted again in every iteration. The user guide page [Linear solvers and large models](user-guide/solvers.md) gives the details; for 12 SIMP-like iterations on a 3D box (0.13.0, idle 4-core machine):

| Free DOF | SuperLU | PARDISO | PETSc GAMG | PETSc GAMG, 2 MPI ranks (0.12.0) |
|---|---|---|---|---|
| 9 633 | 5.7 s | **1.0 s** | 3.8 s | – |
| 63 285 | 481 s (0.12.0) | **10.2 s** | 42.8 s | – |
| 174 060 | not run | **58.6 s** | 165 s | 87 s |

**Profile of a constrained run.** The minimum-volume problem with a stress constraint on the 3D box (MMA, default adaptive mesh, 18 075 DOF on the final mesh, about 1 030 response evaluations) took 1 085 s in 0.12.0, 72 % of it in SuperLU factorizations. In 0.13.0 it takes 161 s with the same result (volume fraction 0.49, maximum stress 32.1 for the limit 32.15): PARDISO with the analysis kept, assembly into the fixed pattern, two-step element contractions instead of three-operand `einsum` calls, and the adjoint right-hand sides scattered with `bincount`. Two effects that were not visible in 0.12.0 were found on the way: SuperLU's column ordering fills 3D stiffness matrices much more than PARDISO's nested dissection, and idle OpenBLAS threads slowed PARDISO by up to ten times (section [Threads](user-guide/solvers.md#measured-performance) of the solver guide).

All solvers agree on the compliance to 8–10 digits, and a full SIMP run on two MPI ranks matches the serial run to 2·10⁻⁹ (test `test_mpiexec_run_matches_serial`). This MPI solver distributes only the linear algebra: rank 0 still holds the mesh, the filter and the optimizer, so the model size is bounded by the memory of one node. The fully distributed optimizer of section 3.17 removes this bound for compliance problems on structured grids, and the MFEM backend of section 3.18 on unstructured meshes.

## 7. Limitations

| Item | Status |
|---|---|
| FreeCAD workbench | One solid and one load case per study; no keep-in / keep-out regions in the workbench yet. |
| FEM core language | Python + NumPy/SciPy (vectorised). Large models use PARDISO, PETSc GAMG (also in parallel under MPI) or pyamg (section 6.2); assembly on rank 0 is vectorised but single-threaded, and the element arrays need memory proportional to elements × (element DOF)². |
| Elements | Linear and quadratic triangles, quadrilaterals, tetrahedra and hexahedra (no 27-node hexahedra, no reduced integration or incompatible modes, so hex8/quad4 are stiff in bending). Hexahedral meshes of general geometry come from tetrahedron subdivision and are irregular. |
| AMR | Remeshing with triangles (2D) and tetrahedra (3D) of order 1 or 2; quadrilateral and hexahedral meshes are not adapted. In 3D the size field is interpolated by inverse-distance weighting. Adaptive topology optimization is the default, but BESO cannot use it. Stress-constrained IPOPT on strongly graded 3D meshes can fail (restoration phase); it then falls back to MMA, which ends feasible but slowly, with no gain over a uniform mesh in the L-bracket study. |
| Nonlinear and multiphysics | Hyperelasticity: dead loads, 2D plane strain only, no follower pressure, no arc-length control (snap-through and buckling paths are not followed). Plasticity: small strain, isotropic hardening, plane strain and 3D (no plane stress). Thermal coupling is one-way (temperature → stress). Dynamics: linear, homogeneous supports. Topology optimization is coupled with steady conduction, thermal stress and hyperelasticity (section 3.16), with compliance-type responses only (no stress responses); plasticity, transient and dynamic analyses are not coupled. |
| Topology | OC and BESO: compliance (one or several load cases), stress (BESO, weighted with compliance) and fundamental frequency objectives with one volume constraint. MMA / GCMMA (built in) and IPOPT / SLSQP (optional): any objective with several volume, compliance, stress, frequency and buckling constraints (sections 3.10–3.11, 3.14), at a higher computational cost than OC. Buckling responses use the first load case only. The exact Hessian is limited to compliance and volume and is much slower than L-BFGS beyond a few hundred elements (section 3.13). BESO is not combined with adaptive refinement. |
| Distributed optimization | `adaptosop.dist`: compliance with a volume constraint (one load case, MMA) on box and rectangle geometries meshed as structured grids. `adaptosop.mfem_core` (MFEM backend): the same problem on unstructured meshes of any geometry, with uniform parallel refinement but no adaptive refinement between cycles; quadratic tetrahedra are slow with BoomerAMG. Neither has other responses. The STL/STEP export gathers the densities on rank 0 (up to 2·10⁶ elements by default; not after a parallel refinement). |
| Buckling | Linear (bifurcation) buckling only; no imperfections or post-buckling path. Frame sizing does not check member buckling. |
| Frequency | OC heuristic with a step safeguard: ω1 oscillates at high projection sharpness (section 3.7). |
| RBF shape | Adjoint gradients with semi-analytic element derivatives; the hole parametrization is polar (star-shaped holes). |
| Sizing | Trusses and plane frames (rectangular or circular solid sections; Euler–Bernoulli, no buckling or second-order effects). |
| Design export | The smooth 3D STEP fits B-spline faces to the triangle surface (within about one edge length); it has no CAD features; quality depends on the mesh resolution of the density design (members of about three elements or more); 2D export is a straight extrusion. |
| AI-agent interface | MCP server with workspace, CAD-path and problem-size controls. |

## 8. Reproduction

```bash
pip install -e ".[dev,mcp,ipopt,amg]" && pytest -q   # all tests
adaptosop bench run -o docs/benchmarks             # 52 benchmarks + figures (about 45 min on 4 cores)
python examples/make_verification_report.py   # docs/verification.md from the results
python examples/make_figures.py               # CAD/mesh and FEM figures
```

---
© 2026 D. Nguyen Kien. Released under the MIT License. The copyright belongs to the author, who is currently working at Hanoi University of Industry (HaUI), Hanoi, Vietnam.
