# AdaptOSOP roadmap

Work planned after 0.12.0 (7 December 2026). Tick an item when it is done and note the version.

**Versions and releases.** Every round of fixes is committed to `main` with its own version number (0.22.1, 0.22.2, ...) and changelog entry. The author decides which of these versions to publish as a GitHub release, which also uploads it to PyPI; versions in between need not be published.

## High priority: speed and reliability of constrained 3D runs

- [x] **1. Faster constrained 3D topology optimization (MMA/IPOPT).** *Done in 0.13.0: 30 → 7 timeouts in the robustness matrix (PARDISO analysis reuse, fixed-pattern assembly, faster contractions); fewer adaptive cycles was not needed.* In the robustness matrix (0.11.0 baseline), 30 of 48 cases at default mesh settings took longer than 10 minutes. Profile where the time goes (assembly, stress evaluation, adjoint solves), speed up assembly and stress evaluation (Numba or multithreading), and reduce the number of adaptive cycles.
- [x] **2. Buckling constraint on adaptive 3D meshes.** *Done in 0.21.0:* shift-invert Lanczos warm-started from the previous modes (about 3 times fewer solves), the factorization of K shared with the compliance analysis, PARDISO from 1 500 free DOF in 3D loops; a 3D MMA run with buckling is 2.2 times faster, and 2 of the 4 buckling cases of the robustness matrix now finish within 10 minutes (0 before). The two others: the box limit cannot be met at V = 0.3, and the angle bracket needs about 12 minutes (technical report, section 6.1). Linear tetrahedra still overestimate the load factors on coarse meshes.
- [x] **3. Calibrate the pre-flight run-time estimate.** *Done in 0.13.0: within 0.45–1.4 times the measured time for SIMP and the gradient-based methods.* It still differs from the measured time by a factor of 2–3.

## Medium term: features

*Also done (0.15.0, not a numbered item): infeasible stress problems get the volume they need (`on_infeasible`), and the robustness matrix uses attainable stress limits (compliance + stress: 12/12 ok).*

- [x] **4. Smarter stress constraints.** *Done in 0.14.0: `optimization.protect`, on by default with a stress measure, keeps point-like loads and supports solid and outside the stress check (2D L-bracket with a point load: infeasible → feasible). Large-face supports are not protected by default: there it only moves the peak (technical report, section 3.15).* Keep the regions next to loads and supports solid automatically (passive regions), since stress singularities there make the problem infeasible.
- [x] **5. Smooth 3D STEP export** (NURBS surfaces instead of triangle facets), for further work in CAD. *Done in 0.16.0: the 3D `design.step` is a solid of a few hundred B-spline and planar faces (L-bracket: 161 faces instead of 14 942 triangles, volume within 0.2%), with automatic fallback to the faceted STEP. Gmsh can stall when meshing such a file below the design's edge length (use the STL for re-analysis).*
- [x] **6. FreeCAD workbench** (graphical user interface). *Done in 0.17.0: `adaptosop freecad install`; study, supports and loads picked on the part in FreeCAD, AdaptOSOP run in the background, design imported as a smooth solid. Faces are passed as points on them (new `points` group selector). One solid and one load case per study; no keep-in/keep-out regions yet.*
- [x] **7. Optimization coupled with nonlinear or thermal analysis.** *Done in 0.18.0: topology optimization on steady heat conduction (thermal compliance), thermal stress (uniform or conduction-coupled temperature) and hyperelastic large deformation (end compliance, energy interpolation, load continuation), with adjoint sensitivities, from project files and on the adaptive mesh. Not coupled: plasticity, transient and dynamic analyses; no stress responses with these analyses.*

## Long term: very large models (10⁶–10⁷ DOF)

- [x] **8. Fully distributed optimization:** mesh, filter, sensitivities and MMA on every rank, following TopOpt_in_PETSc. Rank 0 is the bottleneck today. *Done in 0.19.0 for structured grids (`"distributed": true`, box and rectangle): grid, densities, filter, stiffness matrix (geometric multigrid CG) and MMA distributed; 1.6M DOF 3.1 times faster on 4 ranks than on one, half the memory per rank. Compliance and volume only; CAD geometry and adaptive meshes need item 9.*
- [x] **9. FEniCSx/MFEM as FEM core**, with AdaptOSOP keeping the optimization and the workflow. Items 8 and 9 are two routes to the same goal; see [Linear solvers and large models](docs/user-guide/solvers.md#roadmap-very-large-models). *Done in 0.20.0 with MFEM (`"distributed": {"backend": "mfem"}`): any AdaptOSOP geometry on an unstructured mesh, partitioned and refined in parallel by MFEM, elasticity of order 1 or 2 with hypre AMG, PDE filter, distributed MMA; 200k DOF 2.9 times faster on 4 ranks than on one. FEniCSx was not used (conda only). Compliance and volume only; adaptive refinement between cycles is not used yet.*

## Publication and users

- [ ] **10. Packages on PyPI and conda-forge** (`pip install adaptosop`). *PyPI done in 0.22.0: the project is renamed AdaptOSOP (`osop` is taken on PyPI), the wheel carries the examples, and a published GitHub release uploads it to PyPI (Trusted Publishing). conda-forge is deferred on purpose: first collect feedback from users of the PyPI package, then submit a recipe (built from the PyPI sdist) to conda-forge.*
- [ ] **11. Rerun the Benchmark Hub and the robustness matrix on a dedicated machine**, without other load, so that the timings are not noisy.
- [ ] **12. Paper on AdaptOSOP** (for example JOSS or SoftwareX), using the verification results and the robustness matrix.

Other ideas: level-set topology optimization; buckling with several load cases; nonlinear (post-)buckling.
