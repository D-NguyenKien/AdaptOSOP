# Verification report

This report records the verification of AdaptOSOP 0.24.1 ([#21](https://github.com/D-NguyenKien/AdaptOSOP/issues/21)): every benchmark of the Benchmark Hub run at full level on one machine, with the reference, the criterion, the result and the software versions. It follows the structure of the verification manuals of commercial and open codes: NAFEMS standard benchmarks over element types and mesh refinements, analytical and published solutions, a regression set of tests per feature, and comparison with other codes only where no analytical or NAFEMS reference exists.

## Run

| | |
|---|---|
| AdaptOSOP | 0.24.1 (commit `80d395f`) |
| Date | 2026-12-27 |
| Python, NumPy, SciPy, Gmsh | 3.13.18, 2.5.3, 1.18.1, 4.15.2 |
| pypardiso (direct solver) | 0.4.7 |
| pyamg | 5.4.1 |
| petsc4py | 3.26.2 |
| cyipopt | 1.7.0 |
| NLopt | 2.11.0 |
| CalculiX | 2.21 |
| GNU Octave (reference codes) | GNU Octave, version 8.4.0 |
| PyMFEM (opt_mfem, separate environment) | 4.10.0.3 |
| Platform | Linux-6.18.44-fc-v5796-x86_64-with-glibc2.39 |
| Machine | Intel(R) Xeon(R) Processor @ 2.10GHz, 4 cores, 15.7 GB RAM |
| Benchmarks | 52: 52 passed, 0 failed, 0 skipped |
| Run time | 42 min, the sum of the benchmark run times (one process at a time, benchmarks one after the other); wall clock 05:07 to 05:49 UTC (about 45 min with process start-up) |

Reproduce the whole record, or one group, with one command (each benchmark writes `<name>.json` with its metrics, criterion, result and provenance, and its figures):

```bash
adaptosop bench run --level full -o results                 # everything
adaptosop bench run --level full --group NAFEMS -o results  # one group: FEM, NAFEMS, Cross-code, OPT, AMR, CAD
python examples/make_verification_report.py                 # this page, from docs/benchmarks/
```

The results of this run are stored in `docs/benchmarks/` (JSON and figures). The cross-code references of top88 and top3d need GNU Octave only to be produced again; the CalculiX comparisons need `ccx` and are skipped without it.

| Group | Benchmarks | Passed or skipped | Run time (min) |
|---|---|---|---|
| AMR | 6 | 6 | 3.8 |
| CAD | 1 | 1 | 7.7 |
| Cross-code | 4 | 4 | 9.4 |
| FEM | 15 | 15 | 1.1 |
| NAFEMS | 4 | 4 | 4.1 |
| OPT | 22 | 22 | 15.7 |

## 1. NAFEMS standard benchmarks

NAFEMS publication TNSB Rev. 3, *The Standard NAFEMS Benchmarks* (1990). The geometries are meshed directly with Gmsh: mapped meshes of quadrilaterals or triangles in 2D, swept hexahedra and unstructured tetrahedra in 3D; *n* is the mesh parameter of each case (elements across the width, or the refinement level). The stress at the target point is the nodal value of superconvergent patch recovery, the stress AdaptOSOP reports (`von_mises_nodal`, since 0.24.0); the direct nodal average of the element stresses (the stress at the node evaluated in each element and averaged, as most commercial codes print it) is given for comparison.

### LE1 elliptic membrane

Quarter elliptic membrane (inner ellipse 2000 × 1000 mm, outer 3250 × 2750 mm, 100 mm thick, plane stress), 10 MPa outward on the outer edge. Target σyy at D (2000, 0) = 92.7 MPa.

Criterion: finest mesh (32 x 64 elements) within 0.5% of 92.7 MPa for the quadratic elements (tri6, quad8, quad9) and within 2% for the linear elements (tri3, quad4); quick (8 x 16): 5% and 20%. Result: **PASS** (3 s).

| Element | Mesh n | Elements | DOF | Value | Error % (SPR, reported) | Error % (direct average) | Time (s) |
|---|---|---|---|---|---|---|---|
| tri3 | 4 | 64 | 90 | 58.12 MPa | -37.30 | -45.74 | 0.01 |
| tri3 | 8 | 256 | 306 | 77.26 MPa | -16.66 | -27.72 | 0.01 |
| tri3 | 16 | 1024 | 1122 | 87.54 MPa | -5.56 | -15.20 | 0.04 |
| tri3 | 32 | 4096 | 4290 | 91.52 MPa | -1.28 | -7.79 | 0.18 |
| tri6 | 4 | 64 | 306 | 81.39 MPa | -12.21 | -13.23 | 0.01 |
| tri6 | 8 | 256 | 1122 | 90.99 MPa | -1.84 | -5.17 | 0.02 |
| tri6 | 16 | 1024 | 4290 | 92.75 MPa | +0.05 | -1.74 | 0.09 |
| tri6 | 32 | 4096 | 16770 | 92.74 MPa | +0.04 | -0.54 | 0.48 |
| quad4 | 4 | 32 | 90 | 80.87 MPa | -12.76 | -6.36 | 0.01 |
| quad4 | 8 | 128 | 306 | 92.63 MPa | -0.07 | +0.17 | 0.02 |
| quad4 | 16 | 512 | 1122 | 94.43 MPa | +1.87 | +1.72 | 0.06 |
| quad4 | 32 | 2048 | 4290 | 93.78 MPa | +1.16 | +1.40 | 0.23 |
| quad8 | 4 | 32 | 242 | 77.25 MPa | -16.66 | -4.03 | 0.01 |
| quad8 | 8 | 128 | 866 | 90.2 MPa | -2.69 | -0.15 | 0.02 |
| quad8 | 16 | 512 | 3266 | 92.81 MPa | +0.12 | +0.20 | 0.10 |
| quad8 | 32 | 2048 | 12674 | 92.79 MPa | +0.10 | +0.06 | 0.46 |
| quad9 | 4 | 32 | 306 | 77.19 MPa | -16.73 | -0.45 | 0.01 |
| quad9 | 8 | 128 | 1122 | 90.19 MPa | -2.70 | +0.47 | 0.03 |
| quad9 | 16 | 512 | 4290 | 92.81 MPa | +0.12 | +0.23 | 0.10 |
| quad9 | 32 | 2048 | 16770 | 92.8 MPa | +0.10 | +0.05 | 0.53 |

![LE1 elliptic membrane](benchmarks/nafems_le1.png)

### LE10 thick plate under pressure

Thick elliptic plate (same ellipses, 600 mm thick), 1 MPa on the upper face, outer face held in x and y and its mid-plane in z. Target σyy at D (2000, 0, 300) = −5.38 MPa.

Criterion: finest mesh within 3% of -5.38 MPa for hex20 and tet10, 5% for hex8 and 10% for tet4 (quick, two coarse meshes: hex20 and tet10 within 10%). Result: **PASS** (143 s).

| Element | Mesh n | Elements | DOF | Value | Error % (SPR, reported) | Error % (direct average) | Time (s) |
|---|---|---|---|---|---|---|---|
| hex20 | 2 | 16 | 423 | -4.909 MPa | -8.75 | -5.92 | 0.02 |
| hex20 | 4 | 128 | 2355 | -5.045 MPa | -6.22 | -1.02 | 0.16 |
| hex20 | 8 | 1024 | 15363 | -5.21 MPa | -3.16 | +1.18 | 5.28 |
| hex20 | 16 | 8192 | 110211 | -5.276 MPa | -1.92 | +0.80 | 48.97 |
| tet10 | 2 | 672 | 3876 | -5.666 MPa | +5.31 | -2.70 | 0.16 |
| tet10 | 4 | 1176 | 6549 | -5.686 MPa | +5.68 | -1.52 | 0.35 |
| tet10 | 8 | 5438 | 27195 | -5.481 MPa | +1.88 | -0.45 | 1.28 |
| tet10 | 16 | 34287 | 157299 | -5.42 MPa | +0.74 | -0.41 | 20.50 |
| hex8 | 4 | 128 | 675 | -4.942 MPa | -8.15 | -4.87 | 0.04 |
| hex8 | 8 | 1024 | 4131 | -5.519 MPa | +2.58 | +2.99 | 0.39 |
| hex8 | 16 | 8192 | 28611 | -5.567 MPa | +3.47 | +3.96 | 2.45 |
| hex8 | 32 | 65536 | 212355 | -5.504 MPa | +2.30 | +2.86 | 33.08 |
| tet4 | 4 | 1176 | 1074 | -4.492 MPa | -16.50 | -45.39 | 0.05 |
| tet4 | 8 | 5438 | 4131 | -4.618 MPa | -14.16 | -32.07 | 0.28 |
| tet4 | 16 | 34287 | 22086 | -5.783 MPa | +7.49 | -9.54 | 1.76 |
| tet4 | 32 | 257141 | 143592 | -5.848 MPa | +8.70 | -0.75 | 18.48 |

![LE10 thick plate under pressure](benchmarks/nafems_le10.png)

### LE11 solid cylinder, taper and sphere under temperature

Axisymmetric solid revolved over 90°, temperature T = r + z (α = 2.3e-4, E = 210 GPa, ν = 0.3). Target σzz at A (1, 0, 0) m = −105 MPa.

Criterion: finest mesh within 2% of -105 MPa for hex20 and within 3% for tet10; hex8 reported. Result: **PASS** (98 s).

| Element | Mesh n | Elements | DOF | Value | Error % (SPR, reported) | Error % (direct average) | Time (s) |
|---|---|---|---|---|---|---|---|
| hex20 | 1 | 864 | 13599 | -103.6 MPa | -1.30 | -1.31 | 2.25 |
| hex20 | 2 | 6912 | 95451 | -104.8 MPa | -0.18 | +0.12 | 29.30 |
| hex8 | 1 | 864 | 3705 | -100.3 MPa | -4.49 | -7.25 | 0.33 |
| hex8 | 2 | 6912 | 24975 | -103.5 MPa | -1.44 | -3.00 | 2.47 |
| hex8 | 4 | 55296 | 182427 | -104.9 MPa | -0.06 | -0.92 | 29.45 |
| tet10 | 1 | 6423 | 32526 | -104.8 MPa | -0.21 | -1.85 | 3.10 |
| tet10 | 2 | 43442 | 197502 | -105.1 MPa | +0.05 | -0.27 | 28.58 |

![LE11 solid cylinder, taper and sphere under temperature](benchmarks/nafems_le11.png)

### FV32 cantilevered tapered membrane

Trapezoid 10 m long, 5 m to 1 m high, clamped at x = 0, plane stress (E = 200 GPa, ν = 0.3, ρ = 8000 kg/m³). Targets: the first six natural frequencies.

Criterion: largest error of the six frequencies on the finest mesh (16 x 32 elements) below 0.5% for the quadratic elements and below 3% for the linear elements; quick (4 x 8): 2% and 25%. Result: **PASS** (1 s).

| Element | Mesh n | DOF | f1 (target 44.623 Hz) | f2 (target 130.03 Hz) | f3 (target 162.7 Hz) | f4 (target 246.05 Hz) | f5 (target 379.9 Hz) | f6 (target 391.44 Hz) | Largest error % |
|---|---|---|---|---|---|---|---|---|---|
| tri3 | 2 | 30 | 59.55 | 164.96 | 180.95 | 372.50 | 421.01 | 588.18 | 51.39 |
| tri3 | 4 | 90 | 49.50 | 148.25 | 163.78 | 292.46 | 400.88 | 468.89 | 19.79 |
| tri3 | 8 | 306 | 45.97 | 135.41 | 162.99 | 260.17 | 394.13 | 407.85 | 5.74 |
| tri3 | 16 | 1122 | 44.97 | 131.44 | 162.77 | 249.81 | 387.43 | 392.19 | 1.98 |
| tri6 | 2 | 90 | 44.76 | 131.93 | 162.91 | 256.60 | 393.38 | 411.54 | 5.13 |
| tri6 | 4 | 306 | 44.64 | 130.22 | 162.73 | 247.12 | 383.50 | 391.65 | 0.95 |
| tri6 | 8 | 1122 | 44.62 | 130.04 | 162.70 | 246.10 | 380.05 | 391.45 | 0.04 |
| tri6 | 16 | 4290 | 44.62 | 130.02 | 162.69 | 246.00 | 379.75 | 391.41 | 0.04 |
| quad4 | 2 | 30 | 48.58 | 158.78 | 164.59 | 339.60 | 419.48 | 568.84 | 45.32 |
| quad4 | 4 | 90 | 45.71 | 138.07 | 163.21 | 272.77 | 398.81 | 442.96 | 13.16 |
| quad4 | 8 | 306 | 44.91 | 132.12 | 162.83 | 252.99 | 393.31 | 396.26 | 3.53 |
| quad4 | 16 | 1122 | 44.69 | 130.55 | 162.73 | 247.77 | 383.92 | 391.90 | 1.06 |
| quad8 | 2 | 74 | 44.71 | 131.13 | 162.77 | 253.17 | 392.53 | 407.62 | 4.13 |
| quad8 | 4 | 242 | 44.64 | 130.14 | 162.72 | 246.63 | 382.02 | 391.55 | 0.56 |
| quad8 | 8 | 866 | 44.62 | 130.03 | 162.70 | 246.05 | 379.90 | 391.44 | 0.00 |
| quad8 | 16 | 3266 | 44.62 | 130.02 | 162.69 | 246.00 | 379.73 | 391.41 | 0.04 |
| quad9 | 2 | 90 | 44.68 | 130.96 | 162.77 | 252.11 | 392.45 | 402.56 | 3.30 |
| quad9 | 4 | 306 | 44.63 | 130.11 | 162.71 | 246.52 | 381.79 | 391.51 | 0.50 |
| quad9 | 8 | 1122 | 44.62 | 130.02 | 162.69 | 246.03 | 379.87 | 391.42 | 0.01 |
| quad9 | 16 | 4290 | 44.62 | 130.01 | 162.69 | 245.99 | 379.73 | 391.41 | 0.04 |

![FV32](benchmarks/nafems_fv32.png)

**Patch recovery and direct averaging.** Neither is better everywhere. Patch recovery is much more accurate on linear triangles and tetrahedra, on tri6 and in LE11; the direct average is closer on coarse quad8 and hex20 meshes and for tet10 in LE10. Both converge to the target on fine meshes. AdaptOSOP keeps patch recovery as the reported nodal stress and the benchmarks record both.

## 2. Comparison with other codes

Only where no analytical or NAFEMS reference exists.

### 2.1 Topology optimization: top88 and top3d

The published reference codes of Andreassen et al. (2011, `top88.m`, half MBB beam) and Liu & Tovar (2014, `top3d.m`, 3D cantilever) were run unmodified in GNU Octave; their iteration histories and final densities are stored in `adaptosop/benchmarks/data/topopt_reference.json`. AdaptOSOP solves the same problems (same mesh, loads, penalization, filter and stopping rule) once with the bisection of the OC update of the reference codes (`oc_bisection='top88'`) and once with its own finer bisection.

| Case | Reference: iterations, compliance | AdaptOSOP, top88 bisection: iterations, identical iterations, compliance difference, largest density difference | AdaptOSOP, own bisection: iterations, compliance difference |
|---|---|---|---|
| `top88(60,20,0.5,3,1.5,1)` | 94, 203.192 | 94, 94, 7.9e-13, 5.0e-09 | 94, -5.5e-05 |
| `top88(60,20,0.5,3,1.5,2)` | 127, 218.803 | 127, 127, 6.5e-11, 6.4e-09 | 126, -2.0e-06 |
| `top88(150,50,0.5,3,4,2)` | 451, 223.185 | 451, 451, 9.3e-11, – | 305, +3.9e-04 |
| `top3d(60,20,4,0.3,3,1.5)` | 150, 2417.67 | 200, 59, 4.0e-04, – | 200, -6.6e-04 |

Identical iterations: relative compliance difference below 1e-6 in every iteration up to that one. In 2D every iteration is identical to round-off (about 1e-11) and the final densities agree within 1e-8. In 3D the first iterations are identical; later, round-off differences of the two linear solvers grow through the OC bisection, and the designs drift apart while the final compliances stay within a fraction of a percent.

**Finding.** This comparison found an error in AdaptOSOP's filter: the weight of an element in its own filtered value was counted twice (2 rmin instead of rmin), because SciPy returns the zero-distance pairs that the code then added again. Before the fix, AdaptOSOP's compliance on the 60 × 20 density-filter case was 3.6% below top88 with a visibly different design; it is fixed in 0.24.1.

![top88](benchmarks/xcode_top88.png)

![top3d](benchmarks/xcode_top3d.png)

### 2.2 CalculiX on the same mesh

The same mesh, loads and constraints are solved by AdaptOSOP and by CalculiX (ccx 2.21). CalculiX prints seven significant digits, which limits the agreement that can be seen to about 1e-6.

**Static analysis of the bracket** (`fem_crosscheck_calculix`): largest nodal displacement difference, relative to the largest displacement.

| Case | DOF | Difference |
|---|---|---|
| tet4_bracket3d | 4854 | 3.7e-07 |
| tet10_bracket3d | 13773 | 2.2e-07 |
| hex8_bracket3d | 15492 | 2.8e-07 |
| hex20_bracket3d | 56799 | 2.2e-07 |
| tri3_bracket2d | 1240 | 2.9e-03 |
| quad8_bracket2d | 12388 | 1.5e-03 |

2D elements are expanded into 3D bricks and wedges by CalculiX, so their difference is that of two different models.

**Exported designs re-analysed** (`xcode_calculix_export`): the STEP and STL files written by `export_design`, meshed again with quadratic tetrahedra; differences relative to the largest value.

| Design file | DOF | Displacement | Compliance | von Mises at the integration points | Max von Mises (AdaptOSOP / CalculiX) | Time AdaptOSOP / CalculiX (s) |
|---|---|---|---|---|---|---|
| cantilever_step | 181287 | 8.7e-08 | 2.4e-09 | 1.6e-07 | 64.18 / 64.18 | 7.28 / 19.46 |
| cantilever_stl | 181425 | 8.7e-08 | 1.8e-08 | 1.6e-07 | 64.17 / 64.17 | 7.19 / 19.09 |
| lbracket_step | 111369 | 1.5e-07 | 4.4e-09 | 2.7e-07 | 16.93 / 16.93 | 3.58 / 6.39 |

Criterion: same mesh and loads: displacements and compliance within 1e-5, integration-point von Mises stresses within 1e-4 (relative to the largest). Result: **PASS**.

**Natural frequencies, buckling and heat conduction** (`xcode_calculix_physics`): square steel column (10 × 10 × 200 mm, hex20) and the 3D bracket (tet10). Heat: fixed temperatures, a surface heat flux and convection on a face (CalculiX `*DFLUX` and `*FILM` on element faces).

| Analysis | Element | DOF | AdaptOSOP | CalculiX | Largest relative difference |
|---|---|---|---|---|---|
| frequencies (Hz) | hex20 | 5160 | 209.232, 209.232, 1296.32, 1296.32, 3566.09, 3566.09 | 209.232, 209.232, 1296.32, 1296.32, 3566.09, 3566.09 | 2.4e-07 |
| frequencies (Hz) | tet10 | 13773 | 614.457, 2231.9, 3601.24, 3705.48, 7124.87, 9850.03 | 614.457, 2231.9, 3601.24, 3705.49, 7124.96, 9850.28 | 2.5e-05 |
| buckling load factors | hex20 | 5160 | 10.8123, 10.8123, 95.7451, 95.7451 | 10.8123, 10.8123, 95.7451, 95.7451 | 3.4e-08 |
| buckling load factors | tet10 | 13773 | 785.835, 2015.64, 3274.12, 4343.69 | 785.836, 2015.64, 3274.12, 4343.69 | 1.1e-07 |
| steady temperature (max) | hex20 | 1720 | 21.9484 | 21.9484 | 2.5e-06 of the range |
| steady temperature (max) | tet10 | 4591 | 40 | 40 | 3.1e-06 of the range |

Criterion: same mesh: frequencies and buckling load factors within 1e-4 (relative), temperatures within 2e-5 of the temperature range (CalculiX prints 7 significant digits). Result: **PASS**.

## 3. All benchmarks

Analytical solutions, published results and the checks above, with the criterion and the result of this run. Details and figures: [Benchmark Hub](benchmarks.md) and [technical report](TECHNICAL_REPORT.md).

| Group | Benchmark | What is checked | Criterion | Result | Time (s) | Peak memory (GB) |
|---|---|---|---|---|---|---|
| AMR | `amr_kirsch` | Error-driven AMR (ZZ estimator, equidistribution) on the Kirsch problem vs uniform refinement, measured with the EXACT energy error.  Research question 1: lower error at the same number of DOF? | uniform refinement needs > 2x more DOF for the same exact error; estimator effectivity in [0.8, 1.25] | PASS | 5.8 | 0.6 |
| AMR | `amr_kirsch_3d` | 3D error-driven AMR with tet4 elements: thick quarter plate with a cylindrical hole in plane strain (w = 0 on both faces), for which the Kirsch solution is exact in 3D. ZZ estimator, equidistribution and remeshing of the CAD geometry vs uniform refinement, measured with the EXACT energy error. | uniform refinement needs > 2x more DOF for the same exact error; estimator effectivity in [0.7, 1.3] | PASS | 10.7 | 1.0 |
| AMR | `amr_kirsch_quadratic` | Error-driven AMR with quadratic elements: tri6 on the 2D Kirsch plate and tet10 on the thick 3D plate (plane strain, exact Kirsch solution). ZZ estimator with superconvergent patch recovery (SPR), equidistribution with the h^(2 + dim/2) element error model, vs uniform quadratic meshes, measured with the EXACT energy error. | for tri6 and tet10, uniform quadratic refinement needs > 2x more DOF for the same exact error; SPR effectivity in [0.8, 1.25] (2D) and [0.7, 1.3] (3D) after the first cycle | PASS | 20.8 | 1.7 |
| AMR | `amr_topology_bracket` | Adaptive Structural Optimisation of the automotive bracket with bolt holes: SIMP-OC with 3 remeshing cycles driven by ZZ error + density gradient, design transfer and volume preservation, compared with SIMP-OC on a uniform mesh of the finest size. | compliance within 3% of uniform-mesh design, < 80% of its DOF, volume kept | PASS | 9.4 | 0.9 |
| AMR | `amr_topology_frequency` | Adaptive remeshing for frequency topology optimization: clamped-clamped beam 8 x 1 (triangles) with a mid-span mass, SIMP-OC with 2 remeshing cycles (ZZ error of the first mode + density gradient) against SIMP-OC on a uniform mesh of the finest size. | adaptive omega1 at least 98% of the uniform fine-mesh design with < 80% of its DOF (quick: fewer DOF) | PASS | 48.7 | 0.5 |
| AMR | `amr_topology_stress` | Adaptive remeshing for stress-constrained topology optimization (IPOPT): L-bracket, minimum compliance with V <= 0.5 and max von Mises <= 60 (p-norm, Heaviside projection), 2 remeshing cycles (ZZ error + density gradient), against the same problem on a uniform mesh of the finest size. | both designs feasible (max von Mises <= 60 with the 5% p-norm tolerance, V <= 0.5); adaptive compliance within 5% of the uniform design with < 85% of its DOF (quick: fewer DOF) | PASS | 135.1 | 0.9 |
| CAD | `cad_export_reanalysis` | Export of topology designs to STEP and STL: SIMP cantilevers in 2D (quad4) and 3D (hex8) are exported (iso-contour / iso-surface at the volume-preserving threshold), the exported geometry is meshed again from the file (2D STEP face with tri6, 3D STL and STEP solid with tet10) and re-analysed with the same supports and load; the STEP solids are read back with OpenCASCADE. | STL closed and consistently oriented; exported volume within 1% of the design; files read back: 2D STEP face re-meshed and 2D STL (of the extruded CAD solid) within 1% of the exported area / volume, 3D STEP solid volume within 2% (smooth B-spline faces; faceted fallback: < 1e-6) and meshed again (full run); re-analysed compliance within 5% of the design in 2D (quick 10%) and within 10% in 3D, for the STL and the STEP solid (full run; the quick 3D mesh is too coarse, see the documentation) | PASS | 463.7 | 6.4 |
| Cross-code | `xcode_calculix_export` | Exported designs re-analysed by AdaptOSOP and by CalculiX on the same quadratic tetrahedral mesh: the STEP and the STL of the optimized 3D cantilever of cad_export_reanalysis and (full level) the STEP of an optimized L-bracket. Compares displacements, compliance and von Mises stresses at the integration points. | same mesh and loads: displacements and compliance within 1e-5, integration-point von Mises stresses within 1e-4 (relative to the largest) | PASS | 493.2 | 6.3 |
| Cross-code | `xcode_calculix_physics` | Natural frequencies (*FREQUENCY), linear buckling load factors (*BUCKLE) and steady heat conduction with fixed temperatures, surface flux and convection (*HEAT TRANSFER) of 3D parts, solved by AdaptOSOP and by CalculiX on the same mesh: a square column on hex20 and the 3D bracket on tet10. | same mesh: frequencies and buckling load factors within 1e-4 (relative), temperatures within 2e-5 of the temperature range (CalculiX prints 7 significant digits) | PASS | 10.8 | 0.8 |
| Cross-code | `xcode_top3d` | 3D cantilever against the 169-line code of Liu & Tovar (2014), run in GNU Octave: 30x10x2 (quick) and 60x20x4 (full) hexahedra, volume fraction 0.3, density filter rmin 1.5. With the bisection of top88/top3d the first 50 iterations must be identical (rounding differences grow afterwards on this problem); the final compliance must agree within 0.5% with both bisections. | top88 bisection: first 50 iterations identical (relative compliance difference < 1e-6); final compliance within 0.5% with both bisections | PASS | 40.8 | 1.0 |
| Cross-code | `xcode_top88` | Half MBB beam against the 88-line code of Andreassen et al. (2011), run in GNU Octave: 60x20 with the sensitivity and the density filter, 150x50 with the density filter (full level). With the bisection of top88 (oc_bisection='top88') AdaptOSOP must repeat every iteration; with its own finer bisection the final compliance must agree within 0.1%. | top88 bisection: every iteration identical (relative compliance difference < 1e-6), same iteration count, final densities within 1e-6; default bisection: final compliance within 0.1% | PASS | 21.7 | 0.4 |
| FEM | `fem_3d_cantilever` | 3D cantilever beam (box) under end shear vs Timoshenko beam theory: convergence of the tip deflection with tet4 and hex8 (stiff in bending) and accuracy of tet10 and hex20 on coarse meshes. | tet4: error decreases monotonically, finest error < 10% (20% quick) - linear tets are stiff in bending; tet10 on the coarsest mesh: error < 2% and below the finest tet4 error; structured hex8 converges monotonically; hex20 with two elements through the thickness is within 1.5% (3D clamping effects ~1% remain) and with one element already better than the finest hex8 | PASS | 3.6 | 0.8 |
| FEM | `fem_buckling_euler` | Linear buckling of a cantilever column (L = 10, square or rectangular section b = 0.5, E = 1000, nu = 0) against Euler's load P_cr = pi^2 EI / (4 L^2) and the second mode 9 P_cr; 2D (quad4, quad8) and 3D (hex8, hex20). Buckling load factor sensitivities against finite differences. | P1 within 1% of Euler (quad8, hex20) and 3% (quad4); P2/P1 within 3% of 9 (quad8); equal bending modes of the square section (hex20); load factor gradients within 1e-4 of finite differences. hex8 is reported only (shear locking with 2 x 2 elements over the section). | PASS | 0.6 | – |
| FEM | `fem_cantilever_timoshenko` | Plane-stress cantilever with parabolic end shear (exact Timoshenko-Goodier solution). Mesh refinement study: tip deflection error and energy-norm error convergence rate (expected 1 for tri3/quad4 and 2 for tri6, quad8 and quad9). | quad4 finest tip error < 1% (2% quick); asymptotic energy rate > 0.85 for tri3/quad4 (theory: 1) and > 1.7 for tri6/quad8/quad9 (theory: 2); quadratic elements: tip error < 0.1% | PASS | 0.3 | – |
| FEM | `fem_crosscheck_calculix` | Same mesh, loads and constraints solved by AdaptOSOP and by CalculiX (ccx): 3D bracket with tet4 (C3D4), tet10 (C3D10), hex8 (C3D8) and hex20 (C3D20) elements, and 2D bracket with tri3 (CPS3) and quad8 (CPS8). Reports the max nodal displacement difference. | 3D: < 1e-5 relative; 2D: < 2% | PASS | 13.7 | 3.1 |
| FEM | `fem_dynamics` | Structural dynamics of a cantilever (quad8): Newmark average-acceleration integration of a smooth load pulse against the exact modal superposition of the same discrete system (second-order convergence in dt); step load (dynamic amplification ~2); harmonic response with Rayleigh damping against exact modal superposition; resonance at the first natural frequency. | Newmark rate > 1.8 (theory 2); step-load amplification in [1.85, 2.05] (theory 2 for the undamped fundamental mode); harmonic response equals modal superposition (< 1e-8); resonance peak within 3% of f1 | PASS | 0.4 | 0.1 |
| FEM | `fem_frame_beams` | Plane frame element (Euler-Bernoulli beam-column) against closed-form beam results: cantilever tip deflection PL^3/3EI and root stress, fixed-fixed beam with central load PL^3/192EI, inclined cantilever with combined axial and bending load. | all relative errors < 1e-9 (the element is exact for end loads) | PASS | 0.0 | 0.2 |
| FEM | `fem_heat_conduction` | Steady heat conduction: radial conduction in a thick cylinder (quarter ring, curved tri6 and quad8 meshes; T = T1 ln(b/r) / ln(b/a)) with mesh convergence and the total heat rate; a bar with prescribed flux and convection; a slab with uniform heat generation. | ring: errors decrease, finest max nodal error < 2e-4 of T1, heat rate within 1e-5; flux/convection and heat source problems exact (< 1e-9) | PASS | 0.2 | – |
| FEM | `fem_hyperelastic` | Geometrically nonlinear analysis (total Lagrangian, neo-Hookean): homogeneous uniaxial stretch of a cube (exact nominal stress) and the large-deflection cantilever under an end load (elastica; reference values of Mattiasson 1981 for P L^2 / EI = 1, 2, 5, 10). | uniaxial nominal stress exact (< 1e-8) with quadratic Newton convergence (<= 6 iterations); elastica tip displacements within 0.002 L of Mattiasson's values | PASS | 2.9 | 0.2 |
| FEM | `fem_kirsch_plate` | Plate with circular hole under uniaxial tension (Kirsch). Exact tractions on a finite quarter model; stress concentration factor Kt=3 and energy-norm convergence. | Kt error decreases monotonically (finest < 5% in full run); asymptotic energy rate > 0.8 | PASS | 1.0 | 0.1 |
| FEM | `fem_large_model_solvers` | Solvers for large 3D models: structured hex8 cantilever with more than 1e5 DOF (full run; 2.5e4 quick) solved by the sparse direct solver (PARDISO when pypardiso is installed, else SuperLU), by CG preconditioned with smoothed-aggregation algebraic multigrid (pyamg, rigid body modes as near-null space) and, when petsc4py is installed, by PETSc CG + GAMG; the 2.5e4-DOF model also by SuperLU. Same solution, wall-clock times and iteration counts. | iterative solutions within 1e-6 of the direct solutions; full run: > 1e5 DOF solved by AMG-preconditioned CG in at most 30 iterations (wall-clock times are reported, not a criterion: they depend on the machine and on the optional PARDISO solver) | PASS | 26.7 | 3.7 |
| FEM | `fem_modal_cantilever` | Natural frequencies of a slender cantilever (L/H = 20, plane stress): first two bending frequencies against Euler-Bernoulli beam theory, f_n = (beta_n L)^2 / (2 pi L^2) sqrt(EI / (rho A)), for quad4, tri3 and tri6 elements. | f1 within 1% (quick 3%) and f2 within 4% (quick 6%) of Euler-Bernoulli theory (the 2D model includes shear and rotary inertia, which lower f2 slightly) | PASS | 0.8 | 0.1 |
| FEM | `fem_patch_test` | Patch tests: a linear displacement field on unstructured meshes (tri3, quad4, quad8 and quad9 with curved edges, tet4, hex8, hex20) and a quadratic pure-bending field (tri6, tet10, and quad8, quad9, hex20 on graded affine grids) imposed on the boundary must be reproduced exactly (to round-off) in the interior. | max relative error < 1e-8 | PASS | 6.0 | 2.8 |
| FEM | `fem_plasticity` | Small-strain J2 plasticity: (a) uniaxial loading, unloading and reverse yielding of a cube with linear isotropic hardening (exact stress path); (b) thick-walled cylinder under internal pressure in plane strain, elastic-perfectly plastic (Hill): radius of the plastic zone, outer displacement and limit pressure 2 sigma_y ln(b/a) / sqrt(3). | uniaxial stress path exact (< 1e-8 sigma_y); cylinder: plastic radius within 1% (3% quick), outer displacement within 5% of Hill's incompressible solution (nu = 0.49), equilibrium found up to > 99% of the limit pressure and not beyond it | PASS | 7.7 | 0.3 |
| FEM | `fem_thermal_stress` | Thermal stress: (a) a free body with a linear temperature field has zero stress (plane stress, plane strain, 3D); (b) a fully constrained body has sigma = -E alpha dT / (1 - nu) (plane stress) and -E alpha dT / (1 - 2 nu) (3D); (c) a free beam with a linear temperature through the depth bends with curvature alpha dT / h (exact tip deflection). | all cases exact to round-off (relative error < 1e-8) | PASS | 0.0 | – |
| FEM | `fem_transient_heat` | Transient conduction in a slab (theta-method): decay of the fundamental mode (Crank-Nicolson converges as dt^2, backward Euler as dt) and response to a sudden surface temperature (Fourier series solution) with backward Euler. | time convergence rate > 1.8 for Crank-Nicolson and ~1 for backward Euler; sudden surface temperature: max error < 1% with backward Euler | PASS | 0.0 | 0.1 |
| NAFEMS | `nafems_fv32` | NAFEMS FV32 cantilevered tapered membrane (plane stress): the first six natural frequencies against the targets 44.623, 130.03, 162.70, 246.05, 379.90 and 391.44 Hz, for tri3, tri6, quad4, quad8 and quad9 on mapped meshes. | largest error of the six frequencies on the finest mesh (16 x 32 elements) below 0.5% for the quadratic elements and below 3% for the linear elements; quick (4 x 8): 2% and 25% | PASS | 0.8 | 0.3 |
| NAFEMS | `nafems_le1` | NAFEMS LE1 elliptic membrane (plane stress, 10 MPa normal tension on the outer ellipse): sigma_yy at D against the target 92.7 MPa, for tri3, tri6, quad4, quad8 and quad9 on mapped meshes refined three times. | finest mesh (32 x 64 elements) within 0.5% of 92.7 MPa for the quadratic elements (tri6, quad8, quad9) and within 2% for the linear elements (tri3, quad4); quick (8 x 16): 5% and 20% | PASS | 2.8 | 0.3 |
| NAFEMS | `nafems_le10` | NAFEMS LE10 thick plate under 1 MPa pressure: sigma_yy at D on the upper surface against the target -5.38 MPa, for hex8 and hex20 (swept mapped meshes) and tet4 and tet10 (unstructured). | finest mesh within 3% of -5.38 MPa for hex20 and tet10, 5% for hex8 and 10% for tet4 (quick, two coarse meshes: hex20 and tet10 within 10%) | PASS | 143.4 | 5.9 |
| NAFEMS | `nafems_le11` | NAFEMS LE11 solid cylinder/taper/sphere under the temperature field T = r + z (thermal stress): sigma_zz at A against the target -105 MPa, for hex20 (revolved mapped mesh, as in the NAFEMS drawing) and tet10 (unstructured). | finest mesh within 2% of -105 MPa for hex20 and within 3% for tet10; hex8 reported | PASS | 97.9 | 6.1 |
| OPT | `opt_distributed` | Fully distributed topology optimization (TopOpt_in_PETSc design: structured grid, distributed filter, multigrid CG and MMA with global sums): half MBB beam, 50% material. The distributed result is compared with AdaptOSOP's serial MMA optimizer on the same grid, its design is re-analysed with the serial direct solver, and the same project on 2 MPI ranks is compared with 1 rank. | serial re-analysis of the distributed design within 1e-6; volume 0.5; compliance within 5% of AdaptOSOP's serial MMA optimizer; 2 MPI ranks give the compliance of 1 rank within 1e-6 (30 iterations) | PASS | 15.3 | 0.6 |
| OPT | `opt_frame_sizing` | Frame sizing: (a) stepped cantilever with a tip load, whose minimum-weight design is the fully stressed design h_i = sqrt(6 M_i / (b sigma)) (closed form); (b) statically indeterminate portal frame with stress and drift limits: analytic sensitivities against finite differences, constraints met. | cantilever weight within 1e-6 and sizes within 1e-4 of the closed form; FD sensitivity error < 1e-5; portal frame feasible (stress and drift ratios <= 1) | PASS | 0.3 | – |
| OPT | `opt_frequency_3d` | Maximum fundamental eigenfrequency in 3D: clamped-clamped beam 8 x 1 x 1 (hexahedra) carrying a non-structural mass of 1 at mid-span (a quarter of the structural mass), V = 0.5, SIMP-OC with the Du-Olhoff interpolation and projection, against the uniform beam of the same mass; 3D eigenvalue and NLP bound-formulation gradients against finite differences. | omega1 > 1.5 x the uniform design of the same mass; every cross-section keeps solid material (connected design); volume 0.5; NLP gradient within 1e-4 of FD | PASS | 53.1 | 0.6 |
| OPT | `opt_frequency_beam` | Maximum fundamental eigenfrequency of a clamped-clamped beam 8 x 1 (E = 1e7, rho = 1, V = 0.5; Du & Olhoff 2007 setting): SIMP with the Du-Olhoff mass interpolation, damped OC and Heaviside projection. Eigenvalue sensitivities against finite differences. | omega1 more than doubled with respect to the uniform design, connected beam (every cross-section keeps density > 0.3), volume 0.5, eigenvalue sensitivity FD error < 1e-4 | PASS | 67.1 | 0.5 |
| OPT | `opt_heat_conduction` | Volume-to-point heat conduction (Gersborg-Hansen et al. 2006): a square with uniform heat generation and a sink in the middle of one edge; 30% of a conductor (void conductivity 0.001) minimizes the thermal compliance. Adjoint sensitivities checked by finite differences; the design is compared with the uniform distribution of the same material. | adjoint gradient within 1e-6 of central differences; volume constraint met; thermal compliance below 0.1 x that of the uniform 30% material | PASS | 2.3 | 0.3 |
| OPT | `opt_hyperelastic_snap` | Geometrically nonlinear topology optimization (Buhl, Pedersen & Sigmund 2000): a beam clamped at both ends with a large mid-span load (deflection about a quarter of the height), 30% material, neo-Hookean, end compliance with the energy interpolation of Wang et al. (2014) and load continuation. The linear design is an arch that snaps through before the full load; the nonlinear design hangs from the supports and carries it. | adjoint gradient within 1e-6 of central differences; the nonlinear design carries the full load (load continuation ends at 1) and meets the volume limit; the linear design cannot (limit load below 0.95) | PASS | 101.3 | 0.4 |
| OPT | `opt_ipopt_buckling_column` | Buckling-constrained topology optimization (IPOPT) of a column 1 x 3 compressed by a central top load, V <= 0.25: (a) minimum compliance; (b) minimum compliance with the four lowest buckling load factors >= 2 lambda_1(a) (Ferrari, Sigmund & Guest 2021 setting). NLP gradients against finite differences. | design (b) feasible: volume <= 0.25 and lowest load factor >= 2 lambda_1(a); NLP gradient (with buckling constraints) within 1e-4 of finite differences | PASS | 135.4 | 0.6 |
| OPT | `opt_ipopt_exact_hessian` | Exact Hessian of the compliance / volume Lagrangian for IPOPT (density filter and Heaviside projection, several load cases) against finite differences of the gradient, and IPOPT with the exact Hessian against the limited-memory (L-BFGS) Hessian on the MBB beam (V = 0.5): iterations, run time and compliance. | Hessian within 1e-5 of finite differences of the gradient; both IPOPT runs within 5% in compliance (no speed criterion: see the run times) | PASS | 10.1 | 0.3 |
| OPT | `opt_ipopt_frequency_beam` | Clamped-clamped beam 8 x 1, V = 0.5: maximum fundamental eigenfrequency with the bound formulation (max beta, beta <= lambda_i) solved by IPOPT, against the SIMP-OC result on the same mesh; NLP gradients against finite differences. | IPOPT omega1 at least 95% of SIMP-OC on the same mesh; volume 0.5; NLP gradient FD error < 1e-4 | PASS | 86.9 | 0.5 |
| OPT | `opt_ipopt_mbb` | MBB beam 60 x 20, V = 0.5: minimum compliance with IPOPT (interior point, L-BFGS Hessian) against SIMP-OC on the same problem; NLP gradients (objective and constraints) against finite differences. | IPOPT compliance within 2% (quick mesh 8%) of SIMP-OC; volume exact; NLP gradient FD error < 1e-4 | PASS | 3.4 | 0.3 |
| OPT | `opt_ipopt_stress_lbracket` | Hard stress constraints with IPOPT on the L-bracket (load on a solid pad): (a) minimum compliance at V <= 0.5 (Heaviside projection); (b) the same with max von Mises <= 60 (p-norm with adaptive normalisation, Heaviside projection); (c) minimum volume with max von Mises <= 60 (projection, move limit 0.2). NLP gradients against finite differences. | the unconstrained design violates the limit by > 10% (quick mesh 5%); designs (b) and (c) satisfy max von Mises <= limit (5% tolerance of the p-norm estimate); (b) costs < 15% compliance; NLP gradient FD error < 1e-4 | PASS | 68.1 | 0.6 |
| OPT | `opt_mbb_beso_heaviside` | MBB beam: crisp 0/1 designs by two routes - SIMP with Heaviside projection (beta continuation 1 -> 32, OC update) and soft-kill BESO (bi-directional evolutionary optimization) - against plain SIMP-OC. Checks convergence, the volume constraint, agreement of the two crisp designs and projected sensitivities vs finite differences. | all converged (Heaviside: or compliance spread over the last 10 iterations < 0.5%) with /V-0.5/<1e-3; Heaviside design grayness < 0.01; BESO compliance within 3% of the Heaviside design; projected FD sensitivity error < 1e-4 (beta = 1, 8, 32) | PASS | 5.2 | 0.3 |
| OPT | `opt_mbb_simp` | MBB beam (half model, 60x20 quad4, volume fraction 0.5, p=3): SIMP + density filter + OC. Checks volume constraint, convergence and analytic sensitivities vs finite differences. | /V-0.5/<1e-4, converged, FD sensitivity error < 1e-4, compliance halved | PASS | 2.0 | 0.3 |
| OPT | `opt_mfem` | MFEM as the FEM core (adaptosop.mfem_core): the 2D bracket optimized on its unstructured triangle mesh (PDE filter, BoomerAMG-preconditioned CG, MMA with global sums). The MFEM design is re-analysed with AdaptOSOP's serial direct solver, compared with AdaptOSOP's serial MMA optimizer (density filter) on the same mesh, and the same project on 2 MPI ranks is compared with 1 rank. | AdaptOSOP's serial re-analysis of the MFEM design within 1e-6; volume 0.4; compliance within 8% of AdaptOSOP's serial MMA optimizer (PDE filter against density filter); 2 MPI ranks give the compliance of 1 rank within 1e-6 (30 iterations) | PASS | 73.6 | 0.2 |
| OPT | `opt_mma_comparison` | MMA and GCMMA against IPOPT (and SIMP-OC where it applies) on four topology problems: MBB beam minimum compliance; L-bracket minimum compliance with V <= 0.5 and max von Mises <= 60; L-bracket minimum volume with max von Mises <= 60; clamped beam maximum fundamental frequency (bound formulation, V = 0.5). Objective, feasibility, iterations and run time; IPOPT columns are skipped without cyipopt. | MMA and GCMMA feasible on every problem and at most 3% worse than IPOPT (without IPOPT: SIMP-OC where it applies) | PASS | 255.1 | 0.5 |
| OPT | `opt_mma_svanberg` | MMA and GCMMA on test problems of Svanberg: the five-segment cantilever (minimum weight with a deflection constraint, analytic optimum x_j ~ C_j^(1/4)) and the toy problem with two nonconvex constraints (against SciPy SLSQP). | cantilever: x within 1e-5 (relative) of the analytic optimum; toy problem: x within 1e-5 of SLSQP; both converged, for MMA and GCMMA | PASS | 0.1 | – |
| OPT | `opt_multiload_symmetry` | Two symmetric load cases (upward and downward tip load on a cantilever 2 x 1): the weighted-compliance SIMP design must be symmetric about the mid-plane, while a single load case is not; weighted-compliance sensitivities against finite differences. | two-case design symmetric (max density difference < 1e-6), volume exact, FD error < 1e-5 | PASS | 2.4 | 0.5 |
| OPT | `opt_rbf_hole_shape` | RBF shape optimisation of a hole under biaxial stress (sx:sy = 1:2) at constant hole area. Theory (infinite plate): optimum is an ellipse with axis ratio sy/sx = 2 and uniform hoop stress sx+sy = 3 (circle: peak 5). Gradients by the semi-analytic adjoint method, checked against central finite differences. | axis ratio within 15% of 2; peak stress reduced > 25%; hole area preserved; adjoint gradient within 1e-4 of finite differences | PASS | 2.3 | 0.4 |
| OPT | `opt_sizing_10bar` | Classic 10-bar truss (P=100 kips, E=1e4 ksi, rho=0.1 lb/in3, /stress/<=25 ksi, /u/<=2 in, A>=0.1 in2). Literature optimum 5060.8 lb (Haftka & Gurdal); stress-only case 1593.2 lb. | both weights within 0.1% of literature; constraints satisfied | PASS | 0.2 | – |
| OPT | `opt_stress_lbracket` | Stress-based topology optimization of the L-bracket (re-entrant corner, V = 0.4): BESO with the weighted compliance / p-norm von Mises objective (w = 0.5) against the minimum-compliance BESO design on the same mesh; adjoint p-norm sensitivities against finite differences. | both converged, volume 0.4; peak von Mises at least 15% (quick 10%) below the minimum-compliance design with less than 10% more compliance; adjoint FD error < 1e-4 | PASS | 40.4 | 0.9 |
| OPT | `opt_stress_lbracket_3d` | Stress-based topology optimization in 3D: the L-bracket extruded to thickness 10 (tetrahedra), BESO with the weighted compliance / p-norm von Mises objective (w = 0.5) against the minimum-compliance BESO design, V = 0.4; 3D adjoint stress, compliance and NLP gradients against finite differences. | peak von Mises reduced by > 15% (quick mesh 5%) for < 10% more compliance; volume 0.4; 3D NLP gradients (stress objective, stress constraint with projection) within 1e-4 of finite differences | PASS | 11.4 | 0.8 |
| OPT | `opt_thermoelastic` | Thermoelastic compliance (Gao & Zhang 2010): a beam clamped at both ends with a mid-span load and a uniform temperature rise, 40% material. The design optimized with the thermal load is compared with the design optimized for the mechanical load alone, both analysed with the thermal load; adjoint sensitivities (uniform and conduction-coupled temperature) checked by finite differences. | adjoint gradients within 1e-6 of central differences (uniform and conduction-coupled temperature); under the thermal load the thermoelastic design is at least 15% (quick: 5%) stiffer than the design optimized for the mechanical load alone | PASS | 5.7 | 0.4 |

Peak memory: largest resident memory of the benchmark process and its child processes (Gmsh, CalculiX, MPI ranks), sampled every 2 s, each benchmark in a fresh process (`adaptosop bench run NAME`); – : the run took less than the sampling interval, or ran in another environment (`opt_mfem`).

## 4. Regression tests per feature

The test suite (`pytest`, run by CI on every push with the quick level of every benchmark) checks each feature against stored or exact results; the slow tests (`-m slow`) and the quick Benchmark Hub run in a separate CI job.

| Feature | Test files (test functions) | Benchmarks |
|---|---|---|
| Elements (tri3, tri6, quad4, quad8, quad9, tet4, tet10, hex8, hex20), static solution | `test_fem.py` (6), `test_elements_quad_hex.py` (7) | `fem_patch_test`, `fem_cantilever_timoshenko`, `fem_3d_cantilever`, `fem_kirsch_plate`, `nafems_le1`, `nafems_le10`, `fem_crosscheck_calculix` |
| Nodal stress recovery (SPR) and reported von Mises stress | `test_issue_22.py` (3) | `nafems_le1`, `nafems_le10`, `nafems_le11`, `xcode_calculix_export` |
| Linear solvers (SuperLU, PARDISO, AMG-CG, PETSc) | `test_linsolve.py` (10), `test_physics.py` (14) | `fem_large_model_solvers` |
| Natural frequencies | `test_eigen_reuse.py` (3), `test_physics.py` (14) | `fem_modal_cantilever`, `nafems_fv32`, `xcode_calculix_physics` |
| Linear buckling | `test_opt_extended.py` (16), `test_eigen_reuse.py` (3) | `fem_buckling_euler`, `xcode_calculix_physics` |
| Heat conduction (steady, transient), thermal stress | `test_physics.py` (14) | `fem_heat_conduction`, `fem_transient_heat`, `fem_thermal_stress`, `nafems_le11`, `xcode_calculix_physics` |
| Dynamics, hyperelasticity, plasticity | `test_physics.py` (14) | `fem_dynamics`, `fem_hyperelastic`, `fem_plasticity` |
| Frames and trusses | `test_optimization.py` (8) | `fem_frame_beams`, `opt_frame_sizing`, `opt_sizing_10bar` |
| Error estimation and adaptive refinement | `test_amr_quadratic.py` (4), `test_adaptive_default.py` (5), `test_quadratic_beso_amr3d.py` (12) | `amr_kirsch`, `amr_kirsch_3d`, `amr_kirsch_quadratic`, `amr_topology_bracket`, `amr_topology_frequency`, `amr_topology_stress` |
| SIMP, density and sensitivity filters, OC update | `test_optimization.py` (8), `test_issue_21.py` (9), `test_issues_1_5.py` (5) | `opt_mbb_simp`, `xcode_top88`, `xcode_top3d` |
| Heaviside projection, BESO, several load cases | `test_optimization.py` (8), `test_quadratic_beso_amr3d.py` (12) | `opt_mbb_beso_heaviside`, `opt_multiload_symmetry` |
| Gradient-based optimizers (IPOPT, MMA, GCMMA, exact Hessian) | `test_gradient_nlp.py` (10), `test_mma.py` (12), `test_opt_extended.py` (16) | `opt_ipopt_mbb`, `opt_mma_svanberg`, `opt_mma_comparison`, `opt_ipopt_exact_hessian` |
| Stress-based design, protected regions | `test_opt_extended.py` (16), `test_gradient_nlp.py` (10), `test_protect.py` (8) | `opt_stress_lbracket`, `opt_ipopt_stress_lbracket`, `opt_stress_lbracket_3d`, `amr_topology_stress` |
| Frequency and buckling design | `test_opt_extended.py` (16) | `opt_frequency_beam`, `opt_ipopt_frequency_beam`, `opt_frequency_3d`, `opt_ipopt_buckling_column` |
| Coupled design (heat, thermoelastic, geometrically nonlinear) | `test_coupled_opt.py` (7) | `opt_heat_conduction`, `opt_thermoelastic`, `opt_hyperelastic_snap` |
| Shape optimization (RBF morphing, adjoint) | `test_optimization.py` (8) | `opt_rbf_hole_shape` |
| Distributed optimization (MPI), MFEM core | `test_distributed.py` (6), `test_mfem_core.py` (6) | `opt_distributed`, `opt_mfem` |
| Geometry, CAD import, meshing in a child process | `test_cad_mesh.py` (7), `test_issues_0_22_3.py` (5), `test_issues_1_5.py` (5) | – |
| Design export (STEP, STL, very smooth), re-analysis | `test_export.py` (12), `test_issue_20.py` (2), `test_very_smooth.py` (9) | `cad_export_reanalysis`, `xcode_calculix_export` |
| Project files, CLI, pre-flight checks, retries | `test_workflow_cli.py` (4), `test_first_run.py` (5), `test_reliability.py` (14), `test_remedy.py` (5) | – |
| Results viewers, FreeCAD workbench, MCP server | `test_issues_0_23_0.py` (14), `test_freecad_workbench.py` (7), `test_mcp_server.py` (2) | – |
| Packaging, former name `osop` | `test_packaging.py` (4), `test_rename_compat.py` (5) | – |

## 5. Findings and limitations

- **Filter error found and fixed** (0.24.1): see 2.1. Designs and compliances of SIMP, BESO and the gradient-based optimizers change slightly against earlier versions; the stored benchmark results are those of this run.
- **Gradient checks at the noise level** ([#18](https://github.com/D-NguyenKien/AdaptOSOP/issues/18), fixed in 0.24.1): central differences with a single step of 1e-6 gave about 1e-4 relative error on p-norm stress functions from round-off alone. Each derivative is now compared at the steps 1e-6 and 1e-5 and the smaller error counts.
- **Maximum fundamental frequency** (`opt_frequency_beam`): on coarse meshes (up to 64 elements along the beam) the optimizer cuts the clamped–clamped beam in the middle into two clamped stubs, whose fundamental frequency is higher. That design is admissible for the formulation but is not a beam; the benchmark now requires every cross-section to keep material and uses 80 elements.
- **Point stresses on coarse meshes** (NAFEMS LE10): with hex8 and tet4 the stress at D is within 3% and 9% on the finest meshes only; use quadratic elements for stresses.
- **top3d**: identical for the first iterations only; round-off growth through the OC bisection (2.1).
- **Exported designs**: a coarse design may fall apart into several parts after thresholding (the quick 3D cantilever of `cad_export_reanalysis`), and its re-analysis is singular; such cases are reported, not solved. The smooth STEP of the 3D cantilever takes several minutes to build and check. The volume mesh of an STL keeps the surface triangles, so a finely subdivided STL gives large models (see the export guide).
- **Gmsh 5**: B-spline faces trimmed by 3D curves are rejected; AdaptOSOP trims them in the parameter plane (0.24.0). The STEP file of [#20](https://github.com/D-NguyenKien/AdaptOSOP/issues/20) meshes with Gmsh 4.15 and 5.0.
- **Optional components**: PyMFEM brings its own MPI (MPICH), which conflicts with petsc4py built with Open MPI; `opt_mfem` was run in a separate environment with PyMFEM, at the same commit. Without an optional component its benchmarks are skipped (IPOPT, MFEM, CalculiX).
- **Performance**: run times are those of one process at a time on the machine above, with the benchmarks one after the other; they are not tuned and include figure output. PARDISO, when installed, is the direct solver.

