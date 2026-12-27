<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/D-NguyenKien/AdaptOSOP/main/docs/assets/logo/adaptosop-logo-dark@2x.png">
    <img src="https://raw.githubusercontent.com/D-NguyenKien/AdaptOSOP/main/docs/assets/logo/adaptosop-logo@2x.png" alt="AdaptOSOP – Adaptive Open Structural Optimization Platform" width="460">
  </picture>
</p>

# AdaptOSOP – Adaptive Open Structural Optimization Platform

[![CI](https://github.com/D-NguyenKien/AdaptOSOP/actions/workflows/ci.yml/badge.svg)](https://github.com/D-NguyenKien/AdaptOSOP/actions/workflows/ci.yml)

**An open, adaptive and AI-ready computational platform for structural optimization in mechanical and automotive engineering.**

> Called **OSOP** up to version 0.21.0. Since 0.22.0 the package, the command and the FreeCAD workbench are named AdaptOSOP; `import osop` and the `osop` command still work for now and point to the new name.

AdaptOSOP connects the whole design chain in one reproducible workflow:

```
CAD  →  Mesh  →  FEM  →  Optimization  →  Adaptive Mesh Refinement  →  Results
```

AdaptOSOP is developed by Dr. D. Nguyen Kien, a lecturer at the School of Mechanical and Automotive Engineering, Hanoi University of Industry (HaUI), Hanoi, Vietnam.

| | |
|---|---|
| **Author** | **D. Nguyen Kien** |
| **Affiliation** | School of Mechanical and Automotive Engineering, Hanoi University of Industry (HaUI), Hanoi, Vietnam |
| **Email** | d.nguyenkien@haui.edu.vn or nkdung@hotmail.com |
| **ORCID** | [0000-0002-6406-1158](https://orcid.org/0000-0002-6406-1158) |
| **Version** | 0.24.3 |
| **Copyright** | © 2026 D. Nguyen Kien |
| **License** | MIT – see [LICENSE](https://github.com/D-NguyenKien/AdaptOSOP/blob/main/LICENSE) |

> The copyright of AdaptOSOP belongs to the author, D. Nguyen Kien, who is currently working at
> Hanoi University of Industry (HaUI), Hanoi, Vietnam.

---

## Key features

- **Optimization-first.** The finite element core is the analysis engine of the design loop.
- **CAD and meshing.** Parametric geometry on the OpenCASCADE kernel, STEP/IGES/BREP import and STEP export, and 2D/3D meshing with Gmsh: linear (tri3, quad4, tet4, hex8) and quadratic (tri6, tet10, quad8, quad9, hex20) elements, with curved mid-nodes on the CAD geometry. Supports local refinement and background size fields.
- **Verified FEM.** Linear elastostatics with bar2, tri3, tri6, quad4, quad8, quad9, tet4, tet10, hex8 and hex20 elements (isoparametric), plane Euler–Bernoulli frames, and vectorised sparse assembly; modal analysis (consistent mass, shift-invert Lanczos) and linear buckling (geometric stiffness). Verified against analytical solutions (including higher-order patch tests and beam theory) and the CalculiX solver.
- **Multiphysics and nonlinear analysis.** Steady and transient heat conduction (flux, convection, sources), thermal stress, structural dynamics (Newmark time integration, harmonic response with Rayleigh or structural damping), geometrically nonlinear hyperelasticity (total Lagrangian, neo-Hookean) and J2 plasticity (return mapping, consistent tangent), each verified against analytical solutions.
- **Large models.** The optimization loops keep one linear solver for the whole run: factorizations are reused for adjoint solves and multigrid hierarchies across iterations. Solvers: SuperLU, Intel MKL PARDISO (multithreaded, optional), CG with algebraic multigrid (PETSc GAMG or pyamg, optional), chosen automatically by model size. With `mpiexec`, PETSc assembles and solves the stiffness matrix in parallel over MPI ranks. See [Linear solvers and large models](https://github.com/D-NguyenKien/AdaptOSOP/blob/main/docs/user-guide/solvers.md).
- **Fully distributed optimization.** With `"distributed": true`, every MPI rank holds only its block of a structured grid: densities, filter, part of the stiffness matrix (multigrid CG) and its share of the MMA update, as in TopOpt_in_PETSc. A 1.6 million DOF cantilever runs 3 times faster on 4 ranks than on one, and each rank needs less than half the memory. See [Distributed optimization](https://github.com/D-NguyenKien/AdaptOSOP/blob/main/docs/user-guide/distributed-optimization.md).
- **MFEM as the FEM core.** With `"distributed": {"backend": "mfem"}`, any geometry (CAD parts, shapes with holes) is optimized on an unstructured mesh that MFEM partitions and refines in parallel, with hypre AMG solves and a PDE filter. See [MFEM as the FEM core](https://github.com/D-NguyenKien/AdaptOSOP/blob/main/docs/user-guide/mfem-backend.md).
- **Optimization methods:**
  - topology optimization (SIMP + density filter, optional Heaviside projection with β-continuation) with the Optimality Criteria, and bi-directional evolutionary structural optimization (BESO, soft-kill), on any mesh, 2D or 3D, for one or **several load cases**;
  - **stress-based** topology optimization (BESO, p-norm von Mises stress with adjoint sensitivities) and **frequency** topology optimization (maximum fundamental eigenfrequency, SIMP), in 2D and 3D;
  - **gradient-based topology optimization with several constraints** with AdaptOSOP's own **MMA / GCMMA** (Method of Moving Asymptotes, written from Svanberg's papers; the default for constrained problems) or the open-source **IPOPT** optimizer (optional, with MMA as fallback): any of compliance, volume, stress, frequency or **buckling** load factor as objective, with hard volume, compliance, stress, frequency and buckling constraints, a limited-memory or exact Hessian, in 2D and 3D;
  - **coupled topology optimization**: heat-sink design (steady heat conduction), parts under mechanical and **thermal loads** (uniform or conduction-coupled temperature), and **large-deformation** design (hyperelastic end compliance with load continuation), all with exact adjoint sensitivities;
  - sizing optimization of trusses and **plane frames** (SLSQP with analytic sensitivities);
  - shape optimization by radial-basis-function (RBF) mesh morphing with **adjoint** gradients.
- **Adaptive Structural Optimization (on by default).** Topology optimization runs on an adaptive mesh unless `"adaptive": false` (or `adaptosop run --no-adaptive`) asks for a uniform one. The ZZ error estimator and the density-gradient indicator drive remeshing of the CAD geometry inside the topology optimization loop (compliance, frequency and IPOPT with stress constraints), in 2D and 3D, with design-field transfer and volume preservation. Error-driven adaptive analysis is also available on its own, with linear or quadratic elements (superconvergent patch recovery).
- **Reliability.** Before a topology optimization starts, pre-flight checks warn about stress limits that cannot be met, stress singularities at sharp corners or point loads, supports that leave the part free to move, and the expected run time and memory. A failed or infeasible run is retried with fallbacks (MMA, uniform mesh, GCMMA, coarser mesh) and explained in plain words. Adaptive 3D remeshing limits the size gradation and optimises the element quality. A robustness test matrix (3D parts, including a STEP file, × methods × constraints) measures the success rate and run time.
- **Design export.** Optimized topology designs are exported as STEP (2D: extruded solid with B-spline edges; 3D: solid with smooth B-spline faces, or faceted) and as closed, consistently oriented STL for CAD and 3D printing, with a volume-preserving threshold and smoothing. A very smooth version (`design_smooth.step`, densities blended by moving least squares) is available for 3D printing and assembly CAD, in 2D and 3D. Every topology run also writes `design_smoothed.png`: the design after the run next to the strongly smoothed design, with the same volume. In 2D the smoothed design keeps straight members straight, is checked against fixed criteria (thin or lost members) and is re-analysed: its stress and stiffness are compared with the optimized design and the initial domain. Exported files can be meshed again and re-analysed.
- **FreeCAD workbench.** Pick the part, supports and loads in FreeCAD, set the material and a volume or stress limit, and run: AdaptOSOP optimizes in the background and the design comes back as a solid (`adaptosop freecad install`; see [FreeCAD workbench](https://github.com/D-NguyenKien/AdaptOSOP/blob/main/docs/user-guide/freecad.md)).
- **Benchmark Hub.** Standard problems with pass/fail criteria and a reproducibility record for every run (versions, parameters, timings).
- **Automation.** JSON project files with validation, a command-line interface and a Python API.
- **AI-ready.** An MCP server lets AI assistants (Claude Desktop, Claude Code, IDE agents) set up, validate, run and inspect models through controlled tools.
- **Continuous integration.** Tests, quick benchmarks and the documentation build run on every push (Python 3.10–3.13).

## Installation

From PyPI:

```bash
pip install adaptosop                # numpy, scipy, matplotlib, gmsh
pip install "adaptosop[pardiso,mcp]" # optional extras: faster direct solver, MCP server for AI agents
adaptosop examples my_examples       # copy the example projects into ./my_examples
```

**Linux: install Gmsh's system libraries before the first run.** The Gmsh package from PyPI needs graphics libraries of the operating system, which pip does not install, even on a server without a display. Without them every command that meshes stops with `libGLU.so.1: cannot open shared object file` (AdaptOSOP then prints these instructions). On Ubuntu/Debian:

```bash
sudo apt-get install -y libglu1-mesa libxcursor1 libxinerama1 libxft2 libxrender1 libxfixes3 libgl1
```

Fedora/RHEL: `sudo dnf install -y mesa-libGLU libXcursor libXinerama libXft libXrender libXfixes mesa-libGL`. Windows and macOS need nothing extra.

From the source code, for development (tests, benchmarks, documentation):

```bash
git clone https://github.com/D-NguyenKien/AdaptOSOP.git adaptosop && cd adaptosop
pip install -e ".[dev,mcp]"      # editable install with tests and the MCP server
pytest -q -m "not slow"          # fast test suite
pytest -q                        # all tests, a few minutes
```

CalculiX (`ccx`) is optional. It is only used by the solver cross-check benchmark.

## Quick start

```bash
adaptosop about                                         # author and copyright notice
adaptosop validate examples/bracket_fem.json            # check a project without solving it
adaptosop run examples/bracket_fem.json                 # 2D FEM analysis of an automotive bracket
adaptosop run examples/bracket3d_fem.json               # 3D FEM analysis (tet4)
adaptosop run examples/bracket_topology_adaptive.json   # adaptive topology optimization + STEP/STL (~50 s)
adaptosop run examples/bracket_topology_heaviside.json      # SIMP + Heaviside projection: crisp 0/1 design
adaptosop run examples/bracket_topology_beso.json           # BESO: solid/void design
adaptosop run examples/bracket3d_quadratic.json        # 3D analysis with quadratic tetrahedra (tet10)
adaptosop run examples/plate_hole_3d_adaptive.json     # 3D error-driven adaptive analysis
adaptosop run examples/hole_shape_rbf.json              # RBF shape optimization
adaptosop run examples/truss10_sizing.json              # sizing of the classic 10-bar truss
adaptosop run examples/bracket_multiload.json           # topology optimization for two load cases
adaptosop run examples/lbracket_stress.json             # stress-based topology optimization (L-bracket)
adaptosop run examples/beam_frequency.json              # maximum fundamental frequency of a beam
adaptosop run examples/beam_modal.json                  # modal analysis (natural frequencies)
adaptosop run examples/portal_frame_sizing.json         # minimum-weight sizing of a portal frame
adaptosop run examples/lbracket_stress_mma.json         # hard stress constraint with AdaptOSOP's MMA, adaptive mesh (no extra dependency)
adaptosop run examples/lbracket_stress_ipopt.json       # the same with IPOPT on a uniform quad mesh (needs cyipopt)
adaptosop run examples/column_buckling.json             # linear buckling of a column (Euler load)
adaptosop run examples/column_buckling_ipopt.json       # buckling-constrained topology optimization (needs cyipopt)
adaptosop run examples/lbracket3d_stress.json           # 3D stress-based topology optimization
adaptosop run examples/lbracket3d_adaptive.json         # 3D topology optimization on the default adaptive mesh + STEP/STL (~4 min)
adaptosop run examples/bracket_topology_uniform.json --no-adaptive  # switch the adaptive mesh off
adaptosop run examples/beam_frequency_adaptive.json     # adaptive frequency topology optimization
adaptosop run examples/heat_sink_topology.json          # heat-sink design: topology optimization on heat conduction (~2 min)
adaptosop run examples/beam_thermoelastic_topology.json # topology optimization under a mechanical and a thermal load
adaptosop run examples/beam_nonlinear_topology.json     # large-deformation (hyperelastic) topology optimization (~3 min)
mpiexec -n 2 adaptosop run examples/mbb_distributed.json            # fully distributed optimizer (MPI), 2D
mpiexec -n 4 adaptosop run examples/cantilever3d_distributed.json   # fully distributed optimizer, 3D (~2 min)
mpiexec -n 4 adaptosop run examples/lbracket3d_mfem.json            # MFEM as FEM core, unstructured 3D mesh (needs PyMFEM)
adaptosop cad examples/bracket_cad.json -o bracket.step # export parametric geometry to STEP
adaptosop export results/bracket_topology_heaviside     # export an optimized design to STEP and STL
adaptosop export results/lbracket3d_adaptive --very-smooth   # very smooth design_smooth.step / .stl
adaptosop view results/bracket_topology_heaviside       # look at it: sections, thresholds, pictures
adaptosop mesh '{"type": "bracket"}' -s 3 -o mesh.png   # mesh a geometry
adaptosop bench list                                    # list the Benchmark Hub
adaptosop bench run -o benchmark_results                # run all benchmarks (~45 min; --group NAFEMS for one group)
```

Every `adaptosop run` writes a self-contained result folder:

| File | Content |
|---|---|
| `project.json` | the exact input of the run |
| `results.json` | results, convergence history, log and provenance (AdaptOSOP and library versions, parameters, timings, author) |
| `results.vtu` | fields for `adaptosop view` and ParaView |
| `results.html` | interactive 3D view of the results in any browser (one file, nothing to install) |
| `*.png` | stress field, optimized design, final mesh |
| `design.step`, `design.stl` | exported design (with `"export"` in the optimization) |

### Project file

```json
{
  "name": "bracket_topology_adaptive",
  "geometry": {"type": "bracket"},
  "mesh": {"h": 4.0},
  "material": {"E": 70000, "nu": 0.33, "thickness": 8.0},
  "boundary_conditions": [{"set": ["bolt1", "bolt2"], "components": [0, 1]}],
  "loads": [{"type": "force", "set": "load", "vector": [0, -1000]}],
  "optimization": {
    "type": "topology", "volfrac": 0.4, "rmin": 3.0, "passive_solid": ["rings"],
    "adaptive": {"cycles": 3, "iters_per_cycle": 25, "final_iters": 150, "h_min": 0.75, "h_max": 4.0},
    "export": {"formats": ["step", "stl"]}
  }
}
```

### Python API

```python
import numpy as np
from adaptosop import mesh
from adaptosop.model import Material, LoadCase, DirichletBC, NodalLoad
from adaptosop.fem import solve
from adaptosop.opt.topology import TopologyProblem, SIMPOptions, run_simp

m = mesh.generate({"type": "bracket"}, h=2.0)            # CAD (OpenCASCADE) + Gmsh
mat = Material(E=70e3, nu=0.33, thickness=8.0)
lc = LoadCase(bcs=[DirichletBC(np.r_[m.node_sets["bolt1"], m.node_sets["bolt2"]], (0, 1))],
              loads=[NodalLoad(m.node_sets["load"], np.array([0, -1000.0]))])

print(solve(m, mat, lc).compliance)                      # linear static FEM
result = run_simp(TopologyProblem(m, mat, lc, passive_solid=m.element_sets["rings"]),
                  SIMPOptions(volfrac=0.4, rmin=3.0))    # SIMP-OC topology optimization
```

## Documentation

The user documentation is in [`docs/`](https://github.com/D-NguyenKien/AdaptOSOP/blob/main/docs/index.md): installation, quick start, five tutorials, a user guide (project file, geometry and meshing, analysis, optimization, adaptive refinement, CLI, Python API), the MCP guide, the Benchmark Hub and an API reference generated from the source code. It reads directly on GitHub, or can be built as a website:

```bash
pip install -e ".[docs]"
mkdocs serve          # http://127.0.0.1:8000
```

## AI agents (MCP server)

```bash
pip install -e ".[mcp]"
claude mcp add adaptosop -e ADAPTOSOP_WORKSPACE=$HOME/adaptosop_workspace -- adaptosop-mcp   # Claude Code
```

Tools: `list_capabilities`, `list_examples`, `get_example`, `validate_project`, `mesh_geometry`, `run_project`, `list_runs`, `get_run_results`, `list_benchmarks`, `run_benchmark`, `about`. All output stays in the workspace, CAD files are read only from the workspace, and model size is limited by `ADAPTOSOP_MCP_MAX_DOFS`. See [docs/ai-agents-mcp.md](https://github.com/D-NguyenKien/AdaptOSOP/blob/main/docs/ai-agents-mcp.md).

## Verification (Benchmark Hub)

All 52 benchmarks pass in the full run of 0.24.1 (`opt_mfem` in an environment with PyMFEM). The [verification report](https://github.com/D-NguyenKien/AdaptOSOP/blob/main/docs/verification.md) records the run: reference, criterion, result, run time, memory and software versions of every benchmark, the NAFEMS benchmarks, the comparisons with top88, top3d and CalculiX, and the regression tests per feature. Details and figures are in [`docs/TECHNICAL_REPORT.md`](https://github.com/D-NguyenKien/AdaptOSOP/blob/main/docs/TECHNICAL_REPORT.md).

| Benchmark | Reference | AdaptOSOP result |
|---|---|---|
| Patch tests (all 10 solid elements) | exact linear / quadratic field | error ~1e-15 to 1e-13 |
| Cantilever, Timoshenko–Goodier | exact elasticity solution | quad4 tip error 0.18%, energy rate 1.00; tri6 / quad8 / quad9 tip error ~1e-6, energy rate 1.91 / 2.00 / 2.00 (theory 2) |
| Plate with hole (Kirsch) | exact solution, Kt = 3 | Kt = 2.89 on the finest mesh; rate 1.00 |
| Cross-check with CalculiX | same mesh and loads | 3D difference: tet4 3.7e-7, tet10 2.2e-7, hex8 2.8e-7, hex20 2.2e-7 |
| NAFEMS LE1 elliptic membrane | σyy(D) = 92.7 MPa | finest mesh: quad8 +0.10%, tri6 +0.04%, quad4 +1.2%, tri3 −1.3% |
| NAFEMS LE10 thick plate | σyy(D) = −5.38 MPa | finest mesh: tet10 +0.7%, hex20 −1.9%, hex8 +2.3%, tet4 +8.7% |
| NAFEMS LE11 thermal stress | σzz(A) = −105 MPa | hex20 −0.18%, tet10 +0.05%, hex8 −0.06% |
| NAFEMS FV32 tapered membrane | six natural frequencies | largest error: quad8 / quad9 / tri6 0.04%, tri3 2.0% |
| top88 and top3d (reference codes, GNU Octave) | iteration histories and densities | top88: every iteration identical (1e-11), densities within 1e-8; top3d: first 59 iterations identical, final compliance within 0.07% |
| CalculiX: exported STEP / STL, frequencies, buckling, heat | same mesh and loads | displacements and stresses within 3e-7; frequencies and load factors within 3e-5; temperatures within 4e-6 |
| 3D cantilever, beam theory | Timoshenko beam | tet10 on the coarsest mesh 0.9%, hex20 with one element through the thickness 2.0%; tet4 and hex8 need much finer meshes |
| Large 3D model (107 163 DOF) | sparse direct solver | PARDISO 2.2 s; AMG-preconditioned CG 19 iterations, 5.2 s; PETSc GAMG 5.8 s; same solution (1e-10) |
| Heat conduction | exact solutions (cylinder, flux, convection, source) | cylinder: max error 1.2e-5 (tri6), heat rate 3e-7; others exact |
| Transient conduction | Fourier series, mode decay | Crank–Nicolson rate 2.00, backward Euler 0.97; step response error 0.2% |
| Thermal stress | free expansion, full constraint, thermal bending | exact to round-off |
| Dynamics, cantilever | exact modal superposition | Newmark rate 1.97; step load amplification 1.96; harmonic response error 2e-10 |
| Large-deflection cantilever (elastica) | Mattiasson (1981), P L²/EI up to 10 | tip displacement error < 1e-4 L |
| J2 plasticity: uniaxial cycle, thick cylinder (Hill) | exact stress path; plastic radius, limit pressure | stress path exact; plastic radius within 0.1%; equilibrium up to 99.94% of the limit pressure |
| MBB beam, SIMP + Heaviside projection vs BESO | same optimum, crisp design | BESO within 1.1% of SIMP + Heaviside in 55 vs 161 iterations; projected grayness 5e-3 |
| 10-bar truss sizing | 5060.8 lb (literature) | 5060.85 lb |
| RBF hole shape, biaxial 1:2 | ellipse with axis ratio 2, peak stress 3 | axis ratio 2.18, peak stress 5.03 → 3.28; adjoint gradient error 4.7e-6 |
| Modal analysis, cantilever | Euler–Bernoulli frequencies | f1 error 0.08% (quad4) |
| Plane frame element | closed-form beam and frame results | error ~1e-12 |
| Frame sizing, stepped cantilever | closed-form fully stressed design | weight error 2e-14 |
| Two mirrored load cases | symmetric design | asymmetry 1e-10 |
| Stress-based topology, L-bracket | minimum-compliance BESO design | peak von Mises 94.8 → 69.9 (−26.3%) for +3.6% compliance |
| Frequency topology, clamped beam | uniform beam of the same mass | ω1 145.6 → 345.1 (×2.37) |
| IPOPT, MBB beam | SIMP-OC on the same problem | compliance 214.5 vs 218.8 |
| IPOPT, L-bracket with max von Mises ≤ 60 | same problem without stress constraint | peak 82.3 → 61.9 for +2.3% compliance; minimum volume at the limit 0.461 |
| IPOPT, clamped beam, bound formulation | SIMP-OC on the same mesh | ω1 371.6 vs 356.3 (+4.3%) |
| MMA / GCMMA (AdaptOSOP's own), Svanberg's test problems | analytic optimum; SLSQP | x error < 1e-6 |
| MMA / GCMMA, four topology problems (compliance, stress, frequency) | IPOPT on the same problems | within 0.5% of IPOPT, or better (GCMMA min. volume 0.409 vs 0.410) |
| AMR, Kirsch problem | uniform refinement | 5.2× fewer DOF for the same exact error |
| 3D AMR, thick plate with hole (exact plane-strain solution) | uniform tet4 refinement | 6.6× fewer DOF for the same exact error; effectivity 0.91–0.96 |
| AMR with quadratic elements (SPR estimator) | uniform tri6 / tet10 refinement | 7.0× (2D) and 5.6× (3D) fewer DOF; effectivity 0.89–1.0 |
| Adaptive topology optimization, bracket | uniform fine mesh | same compliance (−0.1%) with 66% of the DOF |
| Euler buckling of a cantilever column | π²EI/(4L²) | quad8 −0.17%, hex20 −0.15%; λ2/λ1 = 8.9 (theory 9) |
| IPOPT, column with buckling constraint λ ≥ 2λ1 | minimum-compliance column | λ1 0.290 → 0.597 for +43% compliance (braced frame) |
| 3D stress-based L-bracket (13 356 tets) | minimum-compliance design | peak von Mises −24% for +2.2% compliance |
| 3D frequency, clamped beam with mid-span mass | uniform beam of the same mass | ω1 × 1.95 |
| Adaptive frequency / IPOPT stress topology | uniform fine mesh | frequency +3.9% with 40% of the DOF; stress design within the limit (57.1 ≤ 60; uniform mesh 62.3) with 78% of the DOF |
| Exact IPOPT Hessian (MBB beam) | finite differences; L-BFGS | error 2.3e-7; 37× slower than L-BFGS on 300 elements (dense Hessian) |
| Design export to STEP / STL, re-meshed and re-analysed | density design (SIMP cantilevers) | volume kept (1.000 / 0.999); compliance ratio 0.98 (2D, STEP face) and 0.93 (3D, STL with tet10; 0.97 against the thresholded design); watertight STL; STEP and STL volume exact |

## Repository layout

| Path | Content |
|---|---|
| `adaptosop/model.py` | common data model: Mesh, Material, boundary conditions, loads |
| `adaptosop/geometry.py` | parametric OpenCASCADE geometry, CAD import/export, named boundary groups |
| `adaptosop/mesh.py` | Gmsh meshing, local refinement, background size fields |
| `adaptosop/fem/` | elements, sparse assembly, loads, solvers, post-processing, modal and buckling analysis, plane frames |
| `adaptosop/opt/` | topology (SIMP-OC, Heaviside projection; BESO; load cases; IPOPT/SLSQP with several constraints), stress, frequency and buckling topology, sizing (truss, frame), shape (RBF morphing, adjoint) |
| `adaptosop/amr/` | error estimation, marking, remeshing, field transfer, adaptive loops |
| `adaptosop/benchmarks/` | analytical solutions, benchmark definitions, provenance, robustness test matrix |
| `adaptosop/workflow.py`, `adaptosop/cli.py` | project workflow, validation, automatic retries and command-line interface |
| `adaptosop/preflight.py`, `adaptosop/diagnose.py` | pre-flight checks; plain-language diagnosis and fallbacks |
| `adaptosop/mcp_server.py` | MCP server for AI agents |
| `adaptosop/export.py`, `adaptosop/export_smooth.py` | STEP/STL export of designs, smooth 3D STEP |
| `adaptosop/freecad_workbench/` | FreeCAD workbench (`adaptosop freecad install`) |
| `adaptosop/io.py`, `adaptosop/viz.py` | VTU/JSON/CalculiX export, plotting |
| `examples/` | ready-to-run project files |
| `tests/` | automated tests (CAD/mesh, FEM, optimization, AMR, workflow, MCP) |
| `docs/`, `mkdocs.yml` | user documentation, technical report, benchmark results and figures |
| `.github/workflows/ci.yml` | continuous integration |

## Planned work

The planned work, with a checkbox per item, is in [ROADMAP.md](https://github.com/D-NguyenKien/AdaptOSOP/blob/main/ROADMAP.md).

## How to cite

If you use AdaptOSOP in your research, please cite it. Citation metadata is provided in [`CITATION.cff`](https://github.com/D-NguyenKien/AdaptOSOP/blob/main/CITATION.cff); GitHub's **"Cite this repository"** button exports it as APA or BibTeX.

> Nguyen Kien, D. (2026). *AdaptOSOP – Adaptive Open Structural Optimization Platform* (Version 0.24.3) [Computer software].
> https://github.com/D-NguyenKien/AdaptOSOP

```bibtex
@software{NguyenKien_AdaptOSOP_2026,
  author  = {Nguyen Kien, D.},
  title   = {{AdaptOSOP - Adaptive Open Structural Optimization Platform}},
  version = {0.24.3},
  year    = {2026},
  url     = {https://github.com/D-NguyenKien/AdaptOSOP},
  license = {MIT}
}
```

Please also cite Gmsh, which AdaptOSOP uses for geometry and meshing, and the original papers of the methods you use, for example:

- C. Geuzaine, J.-F. Remacle. Gmsh: a 3-D finite element mesh generator with built-in pre- and post-processing facilities. *Int. J. Numer. Methods Eng.* 79(11):1309–1331, 2009. [doi:10.1002/nme.2579](https://doi.org/10.1002/nme.2579)
- M. P. Bendsøe. Optimal shape design as a material distribution problem. *Struct. Optim.* 1:193–202, 1989 (SIMP). [doi:10.1007/BF01650949](https://doi.org/10.1007/BF01650949)
- K. Svanberg. The method of moving asymptotes – a new method for structural optimization. *Int. J. Numer. Methods Eng.* 24(2):359–373, 1987 (MMA). [doi:10.1002/nme.1620240207](https://doi.org/10.1002/nme.1620240207)
- K. Svanberg. A class of globally convergent optimization methods based on conservative convex separable approximations. *SIAM J. Optim.* 12(2):555–573, 2002 (GCMMA). [doi:10.1137/S1052623499362822](https://doi.org/10.1137/S1052623499362822)
- B. S. Lazarov, O. Sigmund. Filters in topology optimization based on Helmholtz-type differential equations. *Int. J. Numer. Methods Eng.* 86(6):765–781, 2011 (PDE filter). [doi:10.1002/nme.3072](https://doi.org/10.1002/nme.3072)
- F. Wang, B. S. Lazarov, O. Sigmund. On projection methods, convergence and robust formulations in topology optimization. *Struct. Multidisc. Optim.* 43:767–784, 2011 (Heaviside projection). [doi:10.1007/s00158-010-0602-y](https://doi.org/10.1007/s00158-010-0602-y)

The [technical report](https://github.com/D-NguyenKien/AdaptOSOP/blob/main/docs/TECHNICAL_REPORT.md) names the source of every method it implements.

## Copyright and license

Copyright © 2026 D. Nguyen Kien.

The copyright belongs to the author, who is currently working at Hanoi University of Industry (HaUI), Hanoi, Vietnam.

AdaptOSOP is released under the **MIT License**; see [LICENSE](https://github.com/D-NguyenKien/AdaptOSOP/blob/main/LICENSE).

**Third-party software.** AdaptOSOP needs NumPy, SciPy, Matplotlib, PyVista, VTK and ImageIO (BSD-style or MIT licenses) and Gmsh. The AdaptOSOP package contains none of their code: pip installs each of them as a separate package from its own project. Gmsh is free software under the GNU General Public License: its LICENSE file states GPL version 2 or later, with exceptions, while the metadata of the gmsh 5 package on PyPI declares the GNU Affero GPL version 3 or later; see [gmsh.info](https://gmsh.info) for the current terms. Gmsh includes OpenCASCADE (LGPL). Optional components, each under its own license, are CalculiX (GPL, run as a separate program), NLopt, IPOPT, pyamg, PETSc, PyMFEM, pypardiso, FreeCAD and the MCP Python SDK.

What this means in practice:

- Installing and running AdaptOSOP, for research, teaching or commercial work, is use of the software; the licenses of AdaptOSOP and Gmsh place no conditions on it, and the results you compute (data, figures, STEP and STL files) are yours.
- AdaptOSOP's MIT License is compatible with the GPL and the AGPL, so AdaptOSOP and Gmsh can be combined on the user's computer.
- Anyone who distributes AdaptOSOP **together with Gmsh** as one product (an installer, a container image, a bundled application) must follow Gmsh's license for that product, including providing Gmsh's source code. AdaptOSOP's own releases on GitHub and PyPI do not bundle Gmsh.

## Contact

D. Nguyen Kien – d.nguyenkien@haui.edu.vn or nkdung@hotmail.com – ORCID: [0000-0002-6406-1158](https://orcid.org/0000-0002-6406-1158)
School of Mechanical and Automotive Engineering, Hanoi University of Industry (HaUI), Hanoi, Vietnam
