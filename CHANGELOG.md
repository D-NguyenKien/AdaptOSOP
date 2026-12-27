# Changelog

All notable changes to AdaptOSOP (called OSOP up to 0.21.0) are listed here. Author: D. Nguyen Kien.

## 0.24.3 – 2026-12-27

Straight members in the strongly smoothed 2D design (GitHub issue #24); stress check and fixed criteria of the strongly smoothed 2D design (GitHub issue #25).

### Added

- **Stress check of the strongly smoothed 2D design** ([#25](https://github.com/D-NguyenKien/AdaptOSOP/issues/25)): 2D topology runs with a static analysis write `smoothed_check.png`. The strongly smoothed shape is meshed with triangles of the run's element size, gets the supports and loads of the project (found by position on the boundary edges of their sets) and is analysed again. The picture shows the von Mises stress of the initial design domain (solid), the design after the run and the smoothed design on one colour scale; `results.json` gets `smoothed_check` with area, compliance, load displacement, largest and 99th-percentile von Mises stress of each state and the relative changes of the smoothed design. The run prints them, and a note when the compliance or the 99th-percentile stress of the smoothed design is more than 10% higher. `results.html` shows the picture as a third design view. Project setting `optimization.smoothed_check` (default true). New module `adaptosop.smooth_check`. L-bracket example: compliance −1.2%, 99th-percentile stress +1.1%.

- **Criteria of the strongly smoothed 2D design** ([#25](https://github.com/D-NguyenKien/AdaptOSOP/issues/25)): the smoothing keeps only members wider than its blending radius, so a design with thin or grey members (a pliers half with crossing braces one element wide) came out with members missing and their ends left as thin spikes. Every 2D run now measures fixed criteria (`quality_2d`, `results.json` `smoothed_figure.criteria`): grayness ≤ 0.15, thinnest member of the design ≥ 2.5 element sizes, no piece of the design of 4 square element sizes or more lost, thinnest member of the smoothed design ≥ 2 element sizes, area within 0.2 %; each one not met is printed, written in red under `design_smoothed.png` and circled at its place. Dead-end spikes inside the domain thinner than 2.5 element sizes are cut off and counted (a dead end carries no load); thin members are reported, not thickened. New functions `member_thickness`, `design_member_thickness`, `lost_material` in `adaptosop.smooth_design`. The user guide lists the criteria with their limits and what to do when one is not met.

### Fixed

- **Straight members in the strongly smoothed 2D design** ([#24](https://github.com/D-NguyenKien/AdaptOSOP/issues/24)): the smoothing spline followed the steps of the element iso-line, so members that are straight in the design came out wavy (L-bracket, MBB beam, any new problem), and the outer boundary showed bumps where members meet. Each curve is now faired: the total variation of its tangent angle is penalized (`fair_curve`, ADMM with an FFT step), which turns waves into straight lines, keeps arcs as arcs and keeps the corners where members meet, which are then rounded to a radius of at least about 3.6 element sizes. Near the boundary of the design domain (within 2 element sizes) the curve blends back into the unfaired spline, so a member keeps its full contact with the support or load it stands on (fairing alone rounded the end of a leg away from its support). The area, the numbers of parts and holes, and the speed stay as before (fairing adds about 0.1–1 s; the area stays within 0.2 %). On a bar with notches and bumps of one element along both edges (`test_straight_members_stay_straight`), the largest deviation of an edge from a straight line falls from 0.78–0.88 to 0.18–0.28 element sizes. New argument `fair` of `smooth_design_2d` (weight in element sizes, default 60; 0 gives the curves of 0.24.2). The figures `smoothed_lbracket.png` and `smoothed_bracket.png` of the user guide are redrawn.

## 0.24.2 – 2026-12-27

Strongly smoothed design figure (GitHub issue #23).

### Added

- **`design_smoothed.png`** for every topology run (2D and 3D; SIMP, BESO, MMA, IPOPT, frequency, stress, adaptive, distributed and MFEM runs): the design after the run, labelled "After AdaptOSOP run", next to the strongly smoothed design, labelled "Strongly smoothed", at the same scale and view, with supports and loads. The element densities are blended by moving least squares (the field of the very smooth export) and the level set that keeps the design volume is drawn. 2D: the outline and the holes are smooth periodic splines that keep the area they enclose, cut to the design domain (edges and corners of the domain stay straight and sharp); the area is measured exactly with OpenCASCADE and kept within 0.2%; holes smaller than the radius and parts below 1% are dropped. 3D: the surface of the very smooth export next to the surface of `design.stl`. A few seconds for 10⁴ elements in 2D. `results.json` gets a `smoothed_figure` entry (radius, volume ratio, parts and holes before and after); if the blending closed a hole or cut a member, the run prints a note. New module `adaptosop.smooth_design`.
- Project setting `optimization.smoothed_figure`: `true` (default, radius 2.5 element sizes as `very_smooth`), `false` or a radius from 0 to 10.
- `results.html`: a **Design view** switch shows the strongly smoothed picture next to the interactive view.
- **Very smooth design in 2D**: `export.very_smooth`, `adaptosop export --very-smooth` and `adaptosop run --very-smooth` now also work for 2D runs and write `design_smooth.step` (extruded), `design_smooth_2d.step` and `design_smooth.stl` from the smooth outline of the figure (before, 2D gave the iso-line of the blended field sampled at the mesh nodes). `adaptosop run` asks about it after 2D runs too.
- Example `examples/cantilever3d_smoothed.json`; user guide section "Strongly smoothed design figure" with figures.

## 0.24.1 – 2026-12-27

Verification record (GitHub issue #21), a fix of the density filter that it found, and #18.

### Fixed

- **Density and sensitivity filter** (`filter_matrix`, used by SIMP, BESO and the gradient-based optimizers): the weight of an element in its own filtered value was counted twice (2 rmin instead of rmin), because SciPy returns the zero-distance pairs that the code then added again. The filter is now the linear hat filter of the literature, and AdaptOSOP repeats the 88-line code of Andreassen et al. (2011) iteration by iteration (relative difference < 1e-9 in every iteration, same final densities) and the first 59 iterations of the 3D code of Liu & Tovar (2014). Designs and compliances of earlier versions change: half MBB beam 60 × 20 with the density filter, rmin 1.5: compliance 218.80 (top88: 218.80) instead of 210.94; designs are slightly smoother.
- Gradient-based topology optimization with hyperelasticity (MMA): once the load continuation had reached the full load, a trial design without an equilibrium lowered the load again, and the run could end below the full load or stop with an error. The load now stays at the full load, and MMA steps back towards the last design with an equilibrium. `opt_hyperelastic_snap` failed with the corrected filter without it.
- `opt_frequency_beam` benchmark: with the corrected filter, the coarse quick mesh (40 elements along the beam) cuts the clamped-clamped beam in the middle into two stubs, whose fundamental frequency is higher; the quick level now uses the full mesh with 150 iterations, and every cross-section must keep material.
- `fem_large_model_solvers`: the criterion "AMG-preconditioned CG faster than the direct solver" depended on the machine and failed with PARDISO (pypardiso), which solves the 1e5-DOF model in 2 s against 4 s for AMG; SuperLU needs more than 13 GB on it. The benchmark now checks that all solvers agree and that AMG needs at most 30 iterations at 1e5 DOF; wall-clock times of PARDISO or SuperLU, AMG and PETSc (and SuperLU on a 2.5e4-DOF model) are reported.
- **Gradient check at the noise level** ([#18](https://github.com/D-NguyenKien/AdaptOSOP/issues/18)): `nlp_gradient_check` compares each derivative at the steps 1e-6 and 1e-5 and keeps the smaller error (`h` may be one step or several). With 1e-6 alone the round-off of the p-norm stress measure was about 1e-4 relative, so `opt_stress_lbracket_3d` (1.02e-4) and `opt_ipopt_stress_lbracket` (1.2e-4) failed their 1e-4 criterion with current NumPy/SciPy although the gradients are right: 9.3e-6 and 6e-6 now; on the 2D stress problem the error falls from 1.2e-4 to 6e-6 to 7e-7 for steps 1e-6, 1e-5 and 1e-4, as round-off and not a gradient error does.

### Added
- **NAFEMS benchmarks** (group NAFEMS): LE1 (elliptic membrane, tri3, tri6, quad4, quad8, quad9), LE10 (thick plate under pressure, hex8, hex20, tet4, tet10), LE11 (solid cylinder, taper and sphere under a temperature field, hex8, hex20, tet10) and FV32 (tapered membrane, six frequencies, five 2D elements), each on four (LE11: one to three) mesh refinements, with the stress at the target point from patch recovery and, for comparison, from direct nodal averaging. Finest meshes: LE1 quad8 +0.10 %, LE10 hex20 −1.9 % and tet10 +0.7 %, LE11 hex20 −0.18 % and tet10 +0.05 %, FV32 quad8 0.04 %.
- **Cross-code benchmarks** (group Cross-code): `xcode_top88` and `xcode_top3d` against the reference codes (histories and densities from GNU Octave stored in `adaptosop/benchmarks/data/topopt_reference.json`); `xcode_calculix_export` re-analyses the exported STEP and STL of a 3D cantilever and the STEP of an L-bracket in AdaptOSOP and CalculiX on the same mesh (displacements, compliance, integration-point stresses within 1e-7); `xcode_calculix_physics` compares natural frequencies, buckling load factors and steady temperatures (fixed temperature, surface flux, convection) on hex20 and tet10 meshes.
- `SIMPOptions(oc_bisection="top88")`: the bisection of the 88-line code, to reproduce it exactly.
- `adaptosop bench run --level full|quick --group NAME`: one command per group of the verification report.
- `adaptosop.io.ccx_mesh_lines` and `run_ccx_deck` for CalculiX input decks.
- Verification report in the documentation (`docs/verification.md`).
- **AdaptOSOP logo**: an icon (the optimized MBB beam, computed with AdaptOSOP and smoothed) and the logo with the name, in `docs/assets/logo/` (SVG, PNG, ICO). It is the FreeCAD workbench icon, the favicon of `results.html` and of the documentation, and heads the README.

## 0.24.0 – 2026-12-26

Very smooth design export for 3D printing and assembly CAD; fix for GitHub issue #22.

### Added
- **Very smooth design** (`design_smooth.step` / `.stl`): the element densities are blended by moving least squares with a linear basis and a Wendland C2 weight (radius 2.5 element sizes by default), and the design surface is moved onto the level set of this smooth field that keeps the design volume; the smooth STEP is fitted to it with larger faces and finer knots. The numbers of parts and through-holes are compared with the normal export. Available as `export.very_smooth` (true or a radius) in project files, `adaptosop export DIR --very-smooth [R]`, a question after a 3D topology run of `adaptosop run` in a terminal (`--very-smooth` writes it without asking, `--no-ask` skips the question), the study property *Very Smooth* in the FreeCAD workbench (the very smooth design is imported), `export_very_smooth` in Python, and `export.smooth_radius` for the main design files. On the FreeCAD bracket of #20: 117 fitted and 11 plane faces, volume within 0.25 %, re-meshable, and 22 % less tip deflection than `design.step` when both STEP files are re-analysed.
- `adaptosop.fem.nodal_stress`: nodal stress by superconvergent patch recovery.

### Changed
- **Nodal stress of static analyses** ([#22](https://github.com/D-NguyenKien/AdaptOSOP/issues/22)): `von_mises_nodal` is recovered by superconvergent patch recovery instead of averaging the element-centroid stresses, which lost the stress gradient inside quadratic elements. Clamped tet10 beam of the issue: 25.04 MPa at mid-span with 40 mm elements (beam theory 25, Ansys 24.998; before: 20.1). `max_von_mises` of a static analysis is the largest recovered nodal value; the old value is `max_von_mises_centroid`.
- The smooth 3D STEP is built faster: sparse least-squares fits of the B-spline faces, and the trimmed faces are checked by OpenCASCADE once after all faces are made (with a rebuild only when one fails). Bracket of #20: 41 s instead of 71 s.

### Fixed
- **Gmsh 5:** Gmsh 5.0 rejects B-spline faces trimmed by 3D curves, so with Gmsh 5 every fitted face of the smooth 3D STEP fell back to a filling surface (0.23.1). A face that cannot be trimmed by its 3D curves is now trimmed by their images in the parameter plane of the surface. Bracket of #20 with Gmsh 5.0.0: 192 fitted and 22 plane faces, volume within 0.05 %, re-meshable.
- The `cad_export_reanalysis` benchmark exports with `refine: 0` again: with the Loop-subdivided STL of 0.23.1, the tet10 model meshed from the STL had 150 000 nodes on the quick 3D mesh, and its direct solve ran out of memory on the CI runner. The export guide says how to re-analyse an STL. A re-meshed design that falls apart into several parts (the coarse quick 3D design has a separate piece at the load) is no longer solved: its model is singular, and the benchmark reported a meaningless compliance for it.
- Smooth 3D STEP: triangles on a curved face of the design domain (a bolt hole the design touches) were treated as a plane, so a curved strip with a hole could become a plane face and give an invalid solid. Only flat patches become plane faces now, and patches with holes that are not flat are merged.

## 0.23.1 – 2026-12-26

Fix for GitHub issue #20: a smooth 3D STEP that can be meshed again.

### Fixed
- **Lumpy smooth 3D STEP** ([#20](https://github.com/D-NguyenKien/AdaptOSOP/issues/20)): the curved faces were OpenCASCADE filling surfaces that matched their boundary curves only approximately. They are now bicubic B-spline surfaces fitted by least squares to the surface (as height fields over the mean plane of each patch) and trimmed by shared, least-squares-fitted boundary curves, onto which the surface is moved first; the patch boundaries are straightened, and a flat region on a face of the design domain is one plane face, holes included. Fillings remain the fallback for patches that cannot be fitted. On the FreeCAD bracket of the issue: 194 fitted and 8 plane faces, volume within 0.05 %, largest distance to the surface 0.14 edge lengths, and the solid meshes into 19 566 tetrahedra in 7 s.
- Material that reaches the design-domain boundary only as a skin thinner than a quarter of an element is no longer exported: it gave slivers parallel to the domain face that the mesh check rejected.

### Added
- `export.refine` (default 1): Loop subdivision of the 3D surface (crease-aware at the domain faces, volume kept) before the STL and STEP are written, which removes most of the facet look of the STL.
- `export.step_mesh_check` now checks every smooth STEP attempt, so a solid that does not mesh is retried with another patch size before the faceted STEP is written.

## 0.23.0 – 2026-12-21

Ways to look at results (GitHub issues #12, #13, #14), and fixes for #8, #11, #16 and the rest of #17.

### Added
- **`results.html`** ([#14](https://github.com/D-NguyenKien/AdaptOSOP/issues/14)): every run writes a self-contained page next to `results.vtu` that opens in any browser, without installing anything: field selection with a colour range up to the 99th percentile, density threshold, x/y/z sections, deformed shape, views, element edges, PNG pictures, the value under the cursor and a summary table. It draws the smooth surface of the nodal density above the threshold (an iso-surface through the elements, clipped against the outer faces and the section plane) with colours interpolated from the nodes ([#19](https://github.com/D-NguyenKien/AdaptOSOP/issues/19)). 2D and 3D, linear and quadratic elements; above 40 MB of data a 3D page keeps only the smooth surface of the design. `"report_html": false` switches it off.
- **`adaptosop view`** ([#13](https://github.com/D-NguyenKien/AdaptOSOP/issues/13)): a PyVista viewer for a result folder or `.vtu` file, with threshold and deformation sliders, a movable section plane, plots along a line, and, without a window, pictures (`--screenshot`, `--section`, `--view`) and GIF animations of the deformation (`--gif`). PyVista and ImageIO are now required dependencies. An animation of the optimization history is not available, because the densities of the iterations are not stored.
- **Results in FreeCAD** ([#12](https://github.com/D-NguyenKien/AdaptOSOP/issues/12)): after *Run*, the workbench loads `results.vtu` into a FEM results pipeline coloured by the von Mises stress of the design, with the toolbar *AdaptOSOP results*: Stress, Deformed shape, Section, Density threshold, Plot along line and Advanced view (starts `adaptosop view`). The study summary adds the maximum and 99th percentile stress and the largest displacement; the study property `ImportResults` switches the pipeline off.
- **One look for all result views** ([#19](https://github.com/D-NguyenKien/AdaptOSOP/issues/19)): `results.html`, `adaptosop view` and FreeCAD use the same colour map (FreeCAD's blue–cyan–green–yellow–red), the same default range (that of the shown design) and the same smooth cut at nodal density 0.5.
- **Units on results** ([#19](https://github.com/D-NguyenKien/AdaptOSOP/issues/19)): the project key `units` (`"N-mm-MPa"` by default, `"N-m-Pa"`, `"none"` or a dict) labels the colour bars, field lists and summaries, e.g. "von Mises stress (solid material) [MPa]".
- `results.vtu` of topology runs has the nodal density `density_nodal`, and `results.json` the largest displacement `max_displacement`.
- **Fillets at supports and loads** ([#8](https://github.com/D-NguyenKien/AdaptOSOP/issues/8)): `export.fillet` (a radius or `"auto"`, twice the element size) rounds the sharp corners of a 2D design where it meets a support or load. The run log lists the sharp corners, and `results.json` up to five `stress_hot_spots`, each marked as next to a support or load or free. A fillet does not remove the singular stress at a clamped edge (−2.6 % with a radius of 10 on a 160 × 50 cantilever, for +2.4 % compliance); the guide says so.
- **The smooth 3D STEP is meshed once before it is written** ([#17](https://github.com/D-NguyenKien/AdaptOSOP/issues/17), part 2): `export.step_mesh_check` (default 300 s, in a child process limited to half the RAM). If Gmsh cannot mesh the solid, the faceted STEP is written instead and `results.json` says why. The `cad_export_reanalysis` benchmark now re-meshes and re-analyses the 3D STEP as well (compliance ratio 0.932 to the optimized model).

### Fixed
- **MMA stalled at low volume fractions in 3D** ([#11](https://github.com/D-NguyenKien/AdaptOSOP/issues/11)): the initial asymptotes were 0.5 wide for a start design of 0.15. They are now at most twice the mean start density; the cantilever of the issue ends 2.3 % above OC instead of 34 %.
- **Faceted look of the 3D STL/STEP** ([#16](https://github.com/D-NguyenKien/AdaptOSOP/issues/16)): the Taubin smoothing projected every vertex back onto its mesh edge, which kept the facets. Vertices inside the design domain now move freely (at most half an edge), vertices on its boundary slide along their edges, folded facets are undone and the volume is restored by a normal offset. On a test cylinder the median angle between neighbouring facets drops from 9.5° to 3.8°.
- An invalid setting in a project is diagnosed as such, not as a time limit.

### Known issues
- The finite-difference gradient checks of the `opt_stress_lbracket_3d` and `opt_ipopt_stress_lbracket` benchmarks are just above their limit (1.0e-4 and 1.2e-4 for 1e-4) with the current library versions; the optimization results are unchanged ([#18](https://github.com/D-NguyenKien/AdaptOSOP/issues/18)).

## 0.22.3 – 2026-12-21

Fixes for GitHub issues #6, #7, #9, #10 and #15, and the first part of #17.

### Fixed
- **Slow linear solves after a large change of the matrix** ([#15](https://github.com/D-NguyenKien/AdaptOSOP/issues/15)). With `amg` or `petsc`, a multigrid hierarchy kept from an earlier matrix could need thousands of CG iterations (up to 108 s per solve in the issue). CG now stops at the iteration count that triggers a rebuild, rebuilds the hierarchy for the current matrix and continues from where it stopped (`stats["early_rebuilds"]`). On an 85 794-DOF 3D test the slowest solve dropped from 124 s to 18 s and five solves from 195 s to 74 s.
- **Slow OC update on large meshes without projection** ([#10](https://github.com/D-NguyenKien/AdaptOSOP/issues/10)). Without Heaviside projection the volume is affine in the design variables, so the bisection of the OC update now uses a precomputed vector instead of filtering the design at every step. On a 47 700-element L-bracket, 20 iterations take 7.0 s instead of 20.2 s, with the same compliance to 10 digits.
- **FreeCAD workbench: Windows paths in the command setting** ([#9](https://github.com/D-NguyenKien/AdaptOSOP/issues/9)). The command was split with POSIX rules, which removed the backslashes of `C:\...\adaptosop.exe`. It is now split with Windows rules on Windows, and a path to an existing file is used as it is.
- **Missing libraries in the CI and publish workflows** ([#7](https://github.com/D-NguyenKien/AdaptOSOP/issues/7)): `libxfixes3` and `libgl1` are installed as in the installation guide; a test checks that README, the installation guide and both workflows list the same libraries.
- **Meshing of imported CAD files** ([#17](https://github.com/D-NguyenKien/AdaptOSOP/issues/17), part 1). An empty volume mesh is reported as such ("Gmsh produced no volume (3D) elements …") instead of "mixed element types []". `cad_file` geometries are meshed in a child process with a time limit (`mesh_timeout`, default 600 s; 0 for no limit), so a stall of Gmsh on a B-spline face ends with an error message instead of hanging.

### Changed
- **Progress of adaptive topology runs** ([#6](https://github.com/D-NguyenKien/AdaptOSOP/issues/6)): `adaptosop run` prints one line per mesh cycle with the element count, iterations, objective, volume, estimated error and minimum element quality.

## 0.22.2 – 2026-12-19

Fixes for the first GitHub issues (#1–#5).

### Fixed
- **SIMP runs ended at the iteration limit with `"converged": false`** on fine unstructured meshes, although the compliance had been stationary for most of the run ([#1](https://github.com/D-NguyenKien/AdaptOSOP/issues/1)). A few boundary elements keep switching under OC, so the largest density change stayed above `tol`; the compliance test (`ctol`) applied only with projection. It now applies to every SIMP run; the cantilever of the issue stops after 42 instead of 150 iterations on the final mesh, with a compliance within 0.2%. `results.json` gives `stop_reason` (`"tol"`, `"ctol"` or `"max_iter"`). Benchmarks: MBB beam 89 instead of 116 iterations (compliance +0.06%), two load cases 89 instead of 163 (+0.2%); the adaptive bracket is now 1.6× faster than the uniform mesh instead of 2.8×, because the uniform run stops earlier too.
- **`cad_file` geometries could not load part of an edge** ([#2](https://github.com/D-NguyenKien/AdaptOSOP/issues/2)): `split` now works for 2D `cad_file` models as for `rectangle` (e.g. to re-analyse an exported `design_2d.step` with the original load). A group that selects nothing is an error that names the group (it showed up later as "load set not found"), and `validate` warns about geometry keys the geometry type does not use.
- **Adaptive runs reported only the final mesh cycle** ([#4](https://github.com/D-NguyenKien/AdaptOSOP/issues/4)): `history` now holds the iterations of every cycle (with `cycle` and `n_elements`), `iterations` counts them all and `iterations_final_cycle` those on the final mesh.

### Changed
- **Stress of optimized designs** ([#3](https://github.com/D-NguyenKien/AdaptOSOP/issues/3)): topology runs (except frequency objectives) write the von Mises stress of the solid material in the design to `results.vtu` (`von_mises_solid`, cell and nodal) and its maximum and 99th percentile to `results.json` (`max_von_mises_solid`, `von_mises_solid_p99`).
- **Load resultants** ([#5](https://github.com/D-NguyenKien/AdaptOSOP/issues/5)): `validate`, the run log and `results.json` (`load_resultants`) give the total force of every load. The documentation and the MCP schema state that in 2D a traction or pressure resultant is value × edge length × thickness.

## 0.22.1 – 2026-12-19

Fixes after the first release on PyPI, from users' first runs.

### Fixed
- **Missing system libraries of Gmsh** (Linux servers, containers, CI): instead of a traceback ending in `OSError: libGLU.so.1: cannot open shared object file`, every command prints which libraries are missing and the command that installs them (Ubuntu/Debian, Fedora/RHEL, conda), and exits with code 3. `import adaptosop.mesh` raises an `ImportError` with the same text. README and the installation guide list the libraries (now also `libxfixes3`, `libgl1`) before the first run.
- **Run-time estimate 100 times too long on a cold start.** The pre-flight check timed the import of the solver packages together with the first solve (5 s instead of 5 ms on the bracket example), so the example warned of "at most about 2.1 h" for a 40 s run. The imports are now outside the timed solve, and every solve under 30 s is timed a second time.
- `adaptosop.about()` prints the notice (it returned the text, so a script showed nothing); `adaptosop.about_text()` returns it.

### Packaging
- A test and the publish workflow check that `adaptosop.__version__` equals the version in `pyproject.toml`.
- The publish workflow refuses development versions (`.devN`) for PyPI.

### Documentation
- README and About page: what the licenses of AdaptOSOP (MIT) and Gmsh (GPL; AGPL in the metadata of gmsh 5 on PyPI) mean for users and for anyone who redistributes AdaptOSOP with Gmsh, and the papers to cite with AdaptOSOP (Gmsh, SIMP, MMA, GCMMA, PDE filter, Heaviside projection).

### Changed
- When an optimization ends at its iteration limit (`"converged": false` without a diagnosis), `adaptosop run` says so in plain words: not an error, the design is complete, and which setting to raise (`optimization.max_iter` or `optimization.adaptive.final_iters`).
- `adaptive mesh: ON - requested in the project file` instead of `ON - on`.

## 0.22.0 – 2026-12-18

### Changed
- **New name: AdaptOSOP** (Adaptive Open Structural Optimization Platform), with "Adaptive" for the adaptive mesh refinement inside the optimization loop. The name `osop` is taken on PyPI by an unrelated package; `adaptosop` is free on PyPI, conda-forge and Zenodo (ROADMAP item 10).
  - Python package `adaptosop` (`import adaptosop`), commands `adaptosop` and `adaptosop-mcp`, `python -m adaptosop`.
  - FreeCAD workbench *AdaptOSOP* (folder `Mod/AdaptOSOP`, commands `AdaptOSOP_*`, preference `Mod/AdaptOSOP/Command`); `adaptosop freecad install` removes the old `Mod/OSOP` workbench.
  - Environment variables `ADAPTOSOP_COMMAND`, `ADAPTOSOP_WORKSPACE`, `ADAPTOSOP_MCP_MAX_DOFS`; MCP server name `adaptosop`; default MCP workspace `./adaptosop_workspace`.
  - Result files record `adaptosop_version` (was `osop_version`).
  - Repository `D-NguyenKien/AdaptOSOP` (GitHub forwards the old address).

### Added
- **Ready for PyPI** (ROADMAP item 10): `pip install adaptosop`.
  - The wheel carries the example projects; `adaptosop examples DIR` copies them into a folder (`adaptosop examples` prints where they are). The MCP server and the robustness matrix find them in an installation from PyPI too.
  - Workflow `.github/workflows/publish.yml`: a published GitHub release builds the sdist and wheel, checks them (`twine check`, a clean install that copies and validates an example) and uploads them to PyPI with Trusted Publishing; started by hand it uploads to TestPyPI.
  - The smoke test of the publish workflow installs the system libraries that Gmsh needs (`libGLU`).
  - Package metadata: SPDX license, project links, classifiers; README links are absolute, so they work on PyPI.

### Kept for existing users (to be removed in a later version)
- `import osop` and `import osop.<module>` give the same `adaptosop` modules, with a `FutureWarning`.
- The commands `osop` and `osop-mcp` and `python -m osop` run AdaptOSOP with a notice.
- The old variables `OSOP_COMMAND`, `OSOP_WORKSPACE`, `OSOP_MCP_MAX_DOFS` and the FreeCAD preference `Mod/OSOP/Command` are still read when the new ones are not set.
- Project files are unchanged.

### Fixed
- Point location for the field transfer between adaptive meshes (`locate_points`) searches more candidate elements when a point lies in none of the 12 nearest: with Gmsh 5.0 meshes, a point next to slender tetrahedra was otherwise given a wrong element.
- The buckling NLP gradient test uses the finite-difference step 1e-5, like the benchmark (round-off reached 1e-4 with 1e-6).
- Benchmark `opt_ipopt_stress_lbracket`, quick level: the unconstrained design has to exceed the stress limit by 5 % (10 % at the full level). The coarser quick mesh of Gmsh 5.0 gives 8 %.
- `pardiso_available()` is cached: where pypardiso is installed but MKL is not found, every solve searched for MKL again (seconds per solve).


## 0.21.0 – 2026-12-17

### Changed
- **Faster buckling constraint** (ROADMAP item 2). In gradient-based topology optimization with buckling responses:
  - from the second design on, the load factors come from ARPACK's shift-invert buckling mode with the shift 0.8 λ1 of the previous design (PARDISO general LU or SuperLU of the shifted matrix, analysis kept), warm-started from the previous modes: 36–55 solves per eigenvalue problem instead of 105–155. The unshifted iteration remains the fallback;
  - the load factors are the Rayleigh quotients of the converged modes, consistent with the modes used in the gradients;
  - the compliance analysis shares its factorization of K with the eigenvalue and adjoint solves;
  - in 3D optimization loops the direct solver uses PARDISO from 1 500 free DOF (was 4 000).

  A 40-iteration MMA run on the 3D box (3 087 DOF) takes 93 s instead of 206 s; one buckling evaluation with 10 000 DOF 0.82 s instead of 1.41 s. Robustness matrix, compliance + buckling: 2 of 4 parts ok within 600 s (L-bracket 288 s, bracket plate 319 s), 0 of 4 in 0.13.0.
- An MMA run with buckling responses stops when its last 60 iterations (of at least 120) stay infeasible without progress, and reports the stall.
- `nlp_gradient_check` computes the eigenvalues to machine precision, so that solver noise does not enter the finite differences.
- Benchmark `opt_ipopt_buckling_column` checks the NLP gradients with the step 1e-5 (was 1e-6, where round-off reached 1e-4 of the gradient): 9e-6.

## 0.20.0 – 2026-12-17

### Added
- **MFEM as the FEM core** (`osop/mfem_core`, ROADMAP item 9). With `"distributed": {"backend": "mfem"}` in a topology optimization, `mpiexec -n N osop run project.json` optimizes on an **unstructured** mesh of any OSOP geometry (CAD, L-bracket, 2D shapes with holes):
  - rank 0 meshes with Gmsh as usual; MFEM (PyMFEM, BSD-3-Clause) partitions the mesh with METIS, and `refine` uniform refinements are done in parallel;
  - elasticity with H1 elements of order 1 or 2 (`order`), assembled by MFEM and solved with CG and hypre BoomerAMG (systems options; rigid-body modes for quadratic 2D elements), warm-started from the last displacements;
  - PDE (Helmholtz) density filter, sensitivities from precomputed element matrices, MMA with global sums (shared with `osop.dist`).

  Minimum compliance with a volume constraint, SIMP, optional Heaviside projection, passive element sets; supports and loads on boundary (facet) groups, `force` (total) or `traction` loads. Output: `design/design.pvd` (ParaView, one piece per rank), `results.json` with times per phase, mean CG iterations and memory per rank; `design.png` and STL/STEP export when the mesh was not refined in parallel. Options under `"distributed"`: `backend`, `refine`, `order`, `rtol`, `gather_limit`.
- Measured (3D L-bracket, 200 913 DOF after two parallel refinements, 20 iterations, 4 cores): 628 s on 1 rank, 346 s on 2 and 214 s on 4; memory of the largest rank 1.65 GB → 0.63 GB.
- Benchmark `opt_mfem` (2D bracket: the serial solver reproduces the MFEM design's compliance to 4e-13, 5.5 % above OSOP's serial MMA optimizer with its density filter, 2 ranks equal 1 rank to 5e-9); examples `lbracket3d_mfem.json`, `bracket_mfem.json`; 7 tests in `tests/test_mfem_core.py` (skipped without PyMFEM); documentation page *MFEM as the FEM core*; extra `mfem`.

### Changed
- `osop run` under `mpiexec` decides whether a project is distributed before it initialises PETSc, so the MFEM backend runs in an environment without petsc4py.

## 0.19.0 – 2026-12-17

### Added
- **Fully distributed topology optimization** (`osop/dist`, ROADMAP item 8), following TopOpt_in_PETSc. With `"optimization": {"type": "topology", "distributed": true}` on a `box` (hex8) or `rectangle` (quad4) structured grid, `mpiexec -n N osop run project.json` runs with every rank holding only its block:
  - grid and element ownership on a PETSc DMDA;
  - the density filter as a distributed matrix;
  - the stiffness matrix assembled by each rank and solved with CG and geometric multigrid (Galerkin coarse operators, symmetric SOR smoothing, direct coarse solve; GAMG when the grid cannot be coarsened; GMRES when CG meets an indefinite preconditioner);
  - sensitivities from the local displacements;
  - MMA on each rank's densities with global sums.
  
  Minimum compliance with a volume constraint, SIMP, optional Heaviside projection, passive regions; supports and loads on faces or bbox groups (a load is a total force spread like a traction). Output: `design.pvtr` (one VTK piece per rank, density and displacement), `results.json` with times per phase, CG iterations and memory per rank; `design.png` and STL/STEP export for designs up to `gather_limit` elements. Options under `"distributed"`: `grid`, `pc`, `smoother`, `smooth_its`, `rtol`, `levels`, `low_memory`, `gather_limit`.
- Measured (3D cantilever, 8 iterations, 4 cores): 1.64M DOF in 306 s on 1 rank and 98 s on 4 ranks; the largest rank needs 1.3 GB instead of 2.9 GB.
- Benchmark `opt_distributed` (MBB beam: the serial solver reproduces the distributed design's compliance to 3e-13, 2.2% from OSOP's serial MMA optimizer, 2 ranks equal 1 rank to 7e-10); examples `mbb_distributed.json`, `cantilever3d_distributed.json`, figure script `make_distributed_figure.py`; 9 tests in `tests/test_distributed.py`; documentation page *Distributed optimization (MPI)*.

### Changed
- `osop.opt.mma`: `MMA(..., allsum=, n_global=)` and `solve_subproblem(..., allsum=)` for variables split over processes; the sums of one dual evaluation are reduced together.
- Under `mpiexec`, `osop run` with a distributed project runs on all ranks (other projects keep the rank-0 workflow with the parallel linear solver).

## 0.18.0 – 2026-12-17

### Added
- **Topology optimization coupled with heat conduction, thermal stress and large deformation** (`osop/opt/coupled.py`, ROADMAP item 7). With `analysis.type` `"heat"`, `"thermal_stress"` or `"nonlinear"` (`"model": "hyperelastic"`), the gradient-based topology optimization (MMA by default; GCMMA, IPOPT) designs for that analysis:
  - `heat`: conductivity k (kmin + (1 - kmin) x^p) (`kmin`, default 0.001), new response `thermal_compliance` (objective by default, or a constraint);
  - `thermal_stress`: compliance under the mechanical load plus the design-dependent thermal load; uniform temperature (`analysis.temperature`) or conduction on the same design (coupling included in the adjoint, `thermal_compliance` available as a constraint); `penal_th` for the thermal stress coefficient;
  - `nonlinear` hyperelastic: end compliance of the neo-Hookean analysis with the energy interpolation of Wang et al. (2014) (`analysis.x0` 0.1, `beta0` 500) and automatic load continuation (`load_factor` in the results).
  Adjoint sensitivities in 2D and 3D, checked against finite differences; adaptive mesh supported; the final temperature / displacement is written to `results.vtu` (`max_temperature`, `max_displacement`).
- `analysis.temperature` (uniform temperature) for thermal-stress analyses, with or without optimization.
- `rectangle` geometry: `split` segments on its edges become separate boundary pieces (heat sinks, load patches in the middle of an edge).
- Benchmarks `opt_heat_conduction`, `opt_thermoelastic`, `opt_hyperelastic_snap` (the linear design of a clamped beam snaps through at 0.86 of the load, the nonlinear design carries it); examples `heat_sink_topology.json`, `beam_thermoelastic_topology.json`, `beam_nonlinear_topology.json`; 7 tests in `tests/test_coupled_opt.py`; documentation page *Coupled optimization*.
- Plain-language diagnosis of a nonlinear analysis that does not converge.

### Changed
- The optimizer's outer loop continues until the load continuation of a nonlinear analysis reaches the full load (at most 15 extra loops).
- `viz.plot_density` can draw the deformed mesh (`deformed`, `scale`).

## 0.17.0 – 2026-12-17

### Added
- **FreeCAD workbench** (`osop/freecad_workbench/OSOP`, ROADMAP item 6). Commands *New study* (select a solid), *Support* and *Load* (select faces), *Check study*, *Run* (OSOP in the background, output in the report view, summary at the end), *Import design* and *Settings* (the command that starts OSOP). Study properties: problem (`compliance`, `compliance_stress`, `volume_stress`), volume fraction, stress limit, material, mesh size, filter radius, method, iterations, adaptive mesh. Supports and loads are drawn as green and red outlines of their faces. A total force is applied as a traction over the selected faces. The study folder holds `part.step`, `project.json` (runs without FreeCAD too), `osop.log` and `result/`.
- `osop freecad install [--mod-dir DIR] [--copy]` and `osop freecad path`: install the workbench into FreeCAD's user Mod folders (also the versioned ones of FreeCAD 1.1+).
- **`points` group selector**: `"groups": {"bolts": {"points": [[x, y, z], ...]}}` selects the face (2D: edge) containing each point, independent of the face numbering of the CAD file; a point near no face is an error.
- `python -m osop` works like the `osop` command.
- 6 tests in `tests/test_freecad_workbench.py` (one runs a study inside `freecadcmd` when FreeCAD is installed); documentation page *FreeCAD workbench*.

### Changed
- Smooth 3D STEP: small patches (below 0.1 × the target patch area) are merged into a neighbour, and a patch whose face OpenCASCADE cannot build is merged and the faces are built again (up to 10 times; `step_info.n_merged`). A cantilever block exported from FreeCAD, which fell back to the faceted STEP in 0.16.0, now gets a smooth solid; the L-bracket has 140 faces instead of 161.

## 0.16.0 – 2026-12-17

### Added
- **Smooth 3D STEP export** (`osop/export_smooth.py`, ROADMAP item 5). The 3D `design.step` is a solid with smooth faces: the triangle surface is cut into disk-shaped patches (about 8 edge lengths across; sharp edges above 40° always separate patches), patch boundaries become interpolating B-splines, every patch becomes an OpenCASCADE filling surface or a plane, and the faces of each closed surface are sewn (tolerance 5% of the edge length) into a shell. Inner closed surfaces become cavities, separate parts separate solids. `lbracket3d_adaptive`: 161 faces (107 B-spline, 54 planar) instead of 14 942 triangles, volume within 0.2%, vertices within 0.62 edge lengths of their face, 5 s.
- Checks with automatic fallback: solid volume within 3% of the triangle surface, vertex-to-face distance within 1.5 edge lengths, and the written file must read back as the same closed solids. The construction runs in a child process with a time limit (`smooth_timeout`, 300 s) and is retried with patch sizes 6 and 11 edge lengths; if all attempts fail, the faceted STEP is written and `step_info.fallback` says why.
- Export options `step_surfaces` (`"smooth"` default, `"faceted"`) and `smooth_timeout`; `osop export --faceted`; result fields `curves` (`"smooth"` / `"faceted"` in 3D) and `step_info` (faces, volume difference, distance to the surface, attempts).
- 3 tests (smooth STEP of a hollow sphere, two parts with a cavity, fallback); documentation section *Smooth 3D STEP*; figure `step_files.png` with the faceted and the smooth STEP.

### Changed
- `cad_export_reanalysis`: the 3D STEP check accepts the smooth solid within 2% of the exported volume (faceted: exact).

### Known limits
- The faces are a fit of the triangle surface (within about one edge length), not CAD features.
- Gmsh can stall when meshing the smooth STEP finer than about the design's edge length (cusps where the iso-surface meets the domain boundary at a grazing angle); use the STL or the faceted STEP for re-analysis.

## 0.15.0 – 2026-12-17

### Added
- **Advice for infeasible runs** (`optimization.on_infeasible`, `osop/remedy.py`). When a gradient-based run with a volume limit and a stress or compliance limit ends infeasible, OSOP solves the companion problem *minimum volume subject to the same limits* (uniform mesh, MMA; 17–25 s on the robustness parts) and reports the volume the limits need, with concrete advice: raise the volume limit to about 1.05 × that volume, or keep the volume and raise the violated limit to about the value the best design reached. `results.json`: `remedy` (`volume_needed`, `suggested_volume_limit`, `infeasible_by_construction`, `companion`, `options`); the advice also replaces the general text of `diagnosis.advice`.
  - `"suggest"` (default): advice only; when the companion needs more than 1.1 × the volume limit, the retries with other optimizers or meshes are skipped, because they cannot help.
  - `"relax_volume"`: also reruns with the raised volume limit and returns that design (`relaxed_volume_limit`). When the pre-flight check already shows a stress reduction of more than 50% against the minimum-compliance design, the doomed attempt is skipped.
  - `"none"`: no companion solve.
- Robustness matrix: configuration `mma_compliance_stress_tight` (infeasible on purpose, outcome `expected` when OSOP recognises it and suggests a volume) and the reference `stress_compliance_design` (peak stress of the quick minimum-compliance design at V = 0.3).
- 5 tests in `tests/test_remedy.py`; documentation section *When the limits need more material*.

### Changed
- **Robustness matrix: attainable stress limits** for the compliance + stress problems: 0.9 × the peak stress of the minimum-compliance design at V = 0.3, instead of 2.5 × the 99th-percentile stress of the solid part, which needed V = 0.47–0.63. Result: 12/12 ok (before 3/12 ok, 9 infeasible); the three `_tight` cases that are infeasible by design are recognised, with suggested volume limits 0.454–0.471, and run 53–75 s faster because the retries are skipped.
- The log line about protected regions gives the number of protected elements, or says that there is no point-like load or support.

### Known limits
- The suggested volume is a lower bound: the companion runs on a uniform mesh, and minimum-volume runs on the adaptive mesh needed 2–20% more material.
- A stress limit derived on the uniform mesh is often missed by the adaptive attempt (5–75%), because the refined mesh finds higher peak stresses; the retry on the uniform mesh then meets it.

## 0.14.0 – 2026-12-15

### Added
- **Protected regions at loads and supports** (`optimization.protect`, `osop/opt/protect.py`). With a stress objective or constraint (`"protect": "auto"`, the default), every point-like load and support (a loaded face smaller than 4 h², a loaded edge shorter than 4 h in 2D, or a node set that spans less than 2 h) gets a region of radius 1.5 h that stays solid and is left out of the stress measure (p-norm, constraint and reported maximum). The radius is a length, so it does not shrink when the adaptive mesh is refined. The protected volume is capped at 30% of the volume limit. Options: `radius`, `factor`, `anchors` (`"point"` or `"all"`), `loads`, `supports`, `exclude_stress`, `max_fraction`; `false` switches it off. Works with MMA, GCMMA, IPOPT, SLSQP (uniform and adaptive meshes) and with the BESO stress objective.
- Results: `max_von_mises_all` (including the protected elements) and `protected_regions` (radius, number of elements, volume fraction).
- `TopologyProblem.stress_exclude`: elements left out of the stress measure (Python API).
- 8 tests in `tests/test_protect.py`; documentation section *Protected regions at loads and supports*.

### Changed
- The pre-flight warnings about point loads and stress peaks at loads or supports now point to `protect`. The warning for peaks next to large supports explains that protection only helps if the peak is a local effect.

### Measured
- 2D L-bracket with the force on a 1 mm edge (minimum volume, stress limit 60): without protection the run is infeasible on both meshes (peak 111 at the load); with the default protection it is feasible (V = 0.46 at h = 2.5, 0.76 at h = 1.25), close to a hand-made 8 mm solid pad (0.44 and 0.73).
- The robustness matrix is unchanged: its loads and supports act on large faces and bolt holes. Its nine infeasible compliance + stress cases are infeasible by construction (the same stress limits need a volume fraction of 0.47–0.63, the volume limit is 0.3); protecting the large supports (`"anchors": "all"`) only moved the peak to the edge of the protected band and raised it (box: 65 to 97).

## 0.13.0 – 2026-12-08

### Changed
- **Faster constrained 3D topology optimization.** On the robustness matrix with the default mesh, 32 of 48 cases now end ok (0.11.0: 15) and 7 exceed 10 minutes (0.11.0: 30); the whole matrix takes 181 min instead of 334 min. The minimum-volume problem with a stress constraint on the 3D box runs in 161 s instead of 1 085 s, with the same result.
- **PARDISO keeps its symbolic analysis** across the iterations of a run: each new matrix is only factorized numerically. 12 SIMP-like iterations at 63 285 DOF take 10.2 s (0.12.0: 74 s; PETSc GAMG: 42.8 s). In the optimization loops PARDISO is used from 4 000 free DOF (a single analysis: 20 000).
- **Assembly into a fixed sparsity pattern:** the CSR structure and the position of every element-matrix entry are computed once; each assembly is one weighted sum. All matrices of a run share their index arrays, and the free-DOF submatrix is extracted with a precomputed gather.
- **Eigenvalue solves (frequency, buckling) reuse the factorization** of K held by the run's solver and start from the modes of the previous design; buckling uses a Lanczos tolerance of 1e-10. A buckling evaluation of the 3D L-bracket (26 592 DOF) takes 1.6 s instead of 7.6 s, a frequency evaluation of the box 0.47 s instead of 2.1 s.
- Element quadratic forms (u_e^T K_e v_e) and the stress adjoint loads use two-step contractions and `bincount` instead of three-operand `einsum` and `np.add.at` (4-6 times faster).
- When PARDISO is used, NumPy's OpenBLAS runs on one thread (threadpoolctl): its idle threads slowed MKL's solves by up to ten times. The robustness matrix gives each parallel job its share of the cores.
- **Pre-flight run-time estimate recalibrated:** for the gradient-based methods it times one evaluation of the run's own responses; on the robustness matrix the estimate is within 0.45-1.4 times the measured time for SIMP and the gradient-based methods (0.12.0: 2-3 times too high), and the range shown is ×/÷ 2.

### Added
- A pre-flight note for buckling problems with linear elements: the load factors fall as the mesh is refined (L-bracket, solid part: 1082 at h = 4, 708 at h = 1.5), so a design that meets the limit on a coarse mesh may not on a finer one.
- `ROADMAP.md` with the planned work; release notes `docs/release-notes/v0.13.0.md`.
- Tests: pattern assembly against COO assembly, PARDISO with new matrices of one pattern, eigenvalue solves with a borrowed factor and a warm start.

### Known limits
- The frequency objective (bound formulation) and the buckling constraint on adaptive 3D meshes still take more than 10 minutes on the robustness parts.

## 0.12.0 – 2026-12-07

### Added
- **Pre-flight checks** (`osop/preflight.py`) before every topology optimization: rigid-body motions left free by the supports (per piece of the part; the run stops with the free motions named), stress limit below the stress of the solid part or far below the stress of a quick minimum-compliance design, stress peaks at re-entrant corners/edges or at point loads and supports, and an estimate of the run time and direct-solver memory. Stored in `results.json` (`preflight`); `osop validate --preflight` shows them without running; `"preflight": false` skips them.
- **Automatic retries** with fallbacks after a failed or infeasible attempt: a coarser mesh (after memory or time problems), MMA instead of IPOPT/SLSQP, a uniform mesh instead of the adaptive one, GCMMA for infeasible results (`"retry"`, default 2). The best attempt is returned; every attempt is listed in `results.json` (`attempts`, `returned_attempt`).
- **Plain-language diagnosis** (`osop/diagnose.py`): solver errors and infeasible results are explained with advice; `osop run` prints it and exits with code 2 when every attempt fails. The MCP server returns `warnings`, `attempts` and `diagnosis`.
- **Mesh quality of adaptive remeshing:** a size-gradation limit (`adaptive.gradation`, default 1.4), Gmsh and Netgen tetrahedron optimisation with a repair pass for slivers, and the element quality (`q_min`, `q_mean`, `n_poor`) of every adaptive cycle.
- **Robustness test matrix** `python -m osop.benchmarks.robustness`: four 3D parts (one from a STEP file, `examples/cad/angle_bracket.step`) × twelve method/constraint combinations, run as separate processes with a time limit; success rate and run time.
- **Linear solvers for the optimization loops** (`osop/fem/linsolve.py`): one solver object per run keeps the factorization for the adjoint solves of an iteration (stress, buckling, exact Hessian) and the multigrid hierarchy across iterations (PETSc GAMG reuses its prolongators; pyamg reuses the whole hierarchy; rebuilt when the CG iteration count grows by 60 %), and starts CG from the previous solution. If CG fails, the hierarchy is rebuilt, then a direct factorization is used. `solver.method` now also applies to topology optimization, default `"auto"`: SuperLU below 20 000 free DOF, **Intel MKL PARDISO** (multithreaded, optional `pypardiso`) up to 300 000 free DOF in 3D, PETSc GAMG (or pyamg) above. New methods `superlu` and `pardiso`, options `rtol` and `pc` (`gamg` or `hypre`). `results.json` reports the solver use (`linear_solver`). Measured on a 3D SIMP sequence: 63 285 DOF, 481 s with SuperLU, 74 s with PARDISO, 49 s with PETSc GAMG.
- **Parallel assembly and solve with MPI and PETSc** (`osop/fem/mpi_solver.py`): `mpiexec -n N osop run project.json` with `"solver": {"method": "petsc"}`. Elements are partitioned along a Morton curve, each rank assembles its elements into a distributed matrix (COO preallocation; only one scale factor per element is sent each iteration), and PETSc CG with GAMG (rigid body modes, symmetric SOR smoothing) or hypre BoomerAMG solves in parallel. Two ranks halve the time of a 174 060-DOF sequence. The optimizer, filter and sensitivities stay on rank 0 (documented limits).
- Pre-flight checks solve with the solver the run will use and report its memory (PARDISO's own count, or the multigrid estimate), instead of always factorizing with SuperLU, which was out of reach for large models; the estimate names the solver (`linear_solver`).
- A pre-flight warning when the estimated run time exceeds 15 minutes, with advice (coarser mesh, uniform mesh, fewer outer loops).
- Extras `pardiso` (pypardiso) and `mpi` (mpi4py). Documentation page *Linear solvers and large models*, with measured performance and the roadmap for very large models (fully distributed PETSc topology optimization, or FEniCSx/MFEM as FEM core).
- `python -m osop.benchmarks.robustness ... --coarse F` multiplies the mesh size of every case (quick matrix).
- Technical report section 6.1 (robustness matrix: 0.11.0 against 0.12.0) and 6.2 (linear solvers); release notes `docs/release-notes/v0.12.0.md`.
- 18 tests in `tests/test_reliability.py`, 12 in `tests/test_linsolve.py` (including a two-rank `mpiexec` run that must match the serial result); documentation page *Reliability (checks and retries)*.

### Fixed
- `LICENSE` is the standard MIT text (the affiliation lines after the copyright line kept GitHub from recognizing the license; they remain in README, CITATION.cff and the documentation).
- The NLopt cross-check test (`tests/test_mma.py`) never ended when NLopt was installed: with `xtol_rel = 1e-10` alone, rounding near the optimum kept x moving by more than the tolerance. It now stops on `xtol_rel = 1e-8`, `ftol_rel = 1e-12` or 500 evaluations (184 evaluations, f = 1.33996), and CI installs NLopt so the cross-check runs.
- Stress-based BESO keeps the elements under the applied loads solid. Before, it could remove them (their stress is low), cutting the load off the part: on a 3D cantilever it stopped at volume 0.50 instead of 0.30 after 300 iterations; it now reaches 0.30 in 128 iterations.

## 0.11.0 – 2026-12-07

### Added
- **Method of Moving Asymptotes of OSOP's own** (`osop/opt/mma.py`, MIT): MMA (Svanberg 1987) and the globally convergent GCMMA (Svanberg 2002), written from the published descriptions. Dual subproblem solver (closed-form minimizer per variable), elastic variables, linearized equality constraints with free-sign multipliers, `mma_minimize` for general problems.
- Topology methods `"mma"` and `"gcmma"` for every objective and constraint of the gradient-based path (compliance, volume, stress, frequency, buckling), in 2D and 3D, on the default adaptive mesh. No extra dependency.
- **IPOPT falls back to MMA**: an outer loop in which IPOPT fails (restoration failure, error, exception) is repeated with MMA, which continues the run; option `fallback` (`"mma"`, `"gcmma"` or `null`).
- Benchmarks `opt_mma_svanberg` (Svanberg's cantilever and toy problem) and `opt_mma_comparison` (MMA, GCMMA, IPOPT and OC on four topology problems: objective, feasibility, iterations, run time). 15 tests in `tests/test_mma.py`, including an NLopt cross-check that runs when NLopt is installed.
- Robustness study: on the 3D stress-constrained L-bracket with deep adaptive refinement (20 000 DOF), IPOPT alone ends infeasible (restoration failure); with the fallback, or with `method: "mma"`, the run ends feasible (documented in the technical report, section 3.14).
- Example `lbracket_stress_mma` (hard stress constraint, adaptive mesh, no extra dependency).

### Changed
- **Default method for constrained problems:** a topology project with a list of `constraints`, or with the volume or buckling objective, uses `"mma"` unless `method` is given (before, such projects needed `"ipopt"` or `"slsqp"`). A single `volfrac` still uses SIMP-OC, and the stress objective BESO.

## 0.10.0 – 2026-12-07

### Changed
- **Adaptive mesh on by default.** Topology optimization (SIMP, frequency objective, IPOPT / SLSQP) runs on an adaptive mesh unless `optimization.adaptive` is `false`. `mesh.h` is then the design resolution: the mesh starts at 2h, is refined to h/2 along the design boundary and coarsened to 4h in the void (3 cycles). Where the adaptive mesh is not available (BESO and the stress objective, `mesh.quad`, `mesh.order: 2`) the run uses a uniform mesh and says why. `true` or a dict of options requires it (`h0` sets the first mesh size).
- The choice is shown in the run log (`adaptive mesh: ON/OFF - reason`), in `results.json` and in `osop validate` (`adaptive_mesh`).
- `osop run --no-adaptive` / `--adaptive` switch it without editing the project file.
- IPOPT starts a given initial design (for example a design transferred to a new mesh) strictly inside the bounds (0.01 … 0.99): the relaxed stress has an unbounded derivative at zero density.

### Added
- Examples `lbracket3d_adaptive` (3D, default adaptive mesh, export) and `lbracket3d_uniform` (same on a uniform mesh): compliance 2.887 with 20 922 DOF against 2.895 with 26 592 DOF.
- Example `lbracket3d_stress_ipopt` (3D stress-constrained IPOPT on an adaptive mesh). It meets the constraints, but is not better than a uniform mesh; deeper refinement makes IPOPT fail (documented as an open problem).
- Documentation: what the exported STEP files contain (figure), the 3D adaptive comparisons, `adaptive` defaults; scripts `examples/make_step_figure.py`, `examples/make_lbracket3d_figure.py`.
- `bracket_topology_uniform` sets `"adaptive": false`.

## 0.9.0 – 2026-12-07

### Added
- **Design export to STEP and STL** (`osop.export`): the density design of any topology optimization is turned into geometry.
  - 2D: iso-contour by marching triangles; B-spline iso-lines and straight domain-boundary edges; planar OpenCASCADE faces with holes (`design_2d.step`), extruded to the thickness (`design.step`, `design.stl`).
  - 3D: watertight iso-surface by marching tetrahedra (hexahedra split about face and body centres), closed by the clipped domain boundary; binary STL and a faceted STEP solid written directly (`FACETED_BREP`).
  - Volume-preserving threshold (exact region volume of the piecewise-linear density), Taubin smoothing with every point kept on its mesh edge (no self-intersections) and a volume-restoring shift of the points along their edges, removal of small pieces, consistently oriented STL.
- Project option `optimization.export` (`true` or `{formats, iso, smooth, min_part, thickness, mesh_size, splines}`) and the command `osop export RESULT_DIR`, which exports a finished run.
- Geometry type `stl_file`: meshes a closed STL surface, for example an exported design, keeping internal cavities.
- `osop.io.read_vtu` reads the VTU files written by OSOP.
- The examples `bracket_topology_heaviside`, `bracket_topology_adaptive` and `lbracket3d_stress` export their designs; `examples/make_export_figure.py` draws the export from an adaptive mesh.
- Benchmark `cad_export_reanalysis`: exported cantilevers (2D and 3D) are meshed again from the STEP/STL files and re-analysed (exported volume 1.000 / 0.999 of the design, compliance ratio 0.98 in 2D and 0.95 in 3D). Twelve tests in `tests/test_export.py`.

### Changed
- The MCP server also confines `stl_file` paths to the workspace.

## 0.8.0 – 2026-12-06

### Added
- **Linear buckling analysis** (`osop.fem.buckling`, analysis type `buckling`): geometric stiffness of the prebuckling stresses for all continuum elements, load factors and modes, output `load_factors`, `critical_load_factor`, VTU modes and `buckling_mode_1.png`. New benchmark `fem_buckling_euler` (cantilever column: quad8 −0.17%, hex20 −0.15%).
- **Buckling in topology optimization** (`osop.opt.buckling`): `buckling` objective (bound formulation) and constraint (λ_i ≥ limit for the `n_modes` lowest load factors) for `method: "ipopt"` / `"slsqp"`, with the Ferrari–Sigmund–Guest interpolation and adjoint sensitivities. New benchmark `opt_ipopt_buckling_column`.
- **3D stress and frequency topology optimization:** the BESO stress, OC frequency and all IPOPT responses are verified on tetrahedral and hexahedral meshes. New geometry `l_bracket_3d`; new benchmarks `opt_stress_lbracket_3d` and `opt_frequency_3d`.
- **Adaptive topology optimization with other methods:** `adaptive` now works with the frequency objective (error indicator from the first mode shape) and with `method: "ipopt"` / `"slsqp"` (for example with stress constraints). `AdaptiveTopologyOptions.method` (`simp`, `frequency`, `nlp`). New benchmarks `amr_topology_frequency` and `amr_topology_stress`.
- **Exact Hessian for IPOPT:** `hessian: "exact"` (compliance and volume responses) passes the exact Hessian of the nested Lagrangian, through the filter and projection. New benchmark `opt_ipopt_exact_hessian`. It is verified against finite differences but is **slower** than the default L-BFGS approximation beyond a few hundred elements (dense Hessian); see the technical report.
- `run_nlp_topology` and `run_frequency` accept an initial design `x0`.
- Four new examples: `column_buckling`, `column_buckling_ipopt`, `lbracket3d_stress`, `beam_frequency_adaptive`.

### Changed
- Project validation: `adaptive` is allowed with the frequency objective and with `ipopt` / `slsqp` (an error with BESO); NLP keys `hessian` and `move` are recognized.

## 0.7.0 – 2026-12-06

### Added
- **Quadrilateral and hexahedral elements:** quad8 (serendipity) and quad9 (Lagrange) quadrilaterals, hex8 and hex20 (serendipity) bricks, with full Gauss integration, consistent mass, traction loads on quad4/quad8/quad9 faces, VTU export and CalculiX export (CPS8, C3D8, C3D20).
- Gmsh meshing: `quad=True` in 3D gives all-hexahedral meshes; `order=2` with `quad` gives quad8/hex20, and `serendipity=False` gives quad9. Project files accept `mesh.serendipity`.
- `osop.mesh.structured_hex` (structured brick grid) and `osop.mesh.quadratic` (linear → quadratic mesh conversion).
- Benchmarks extended: patch tests (12 cases), Timoshenko cantilever convergence for quad8/quad9, 3D cantilever with hex8/hex20, CalculiX cross-check with C3D8, C3D20 and CPS8.
- **AMR with quadratic elements:** superconvergent patch recovery (SPR) for the ZZ estimator on tri6, quad8, quad9, tet10 and hex20; `AMROptions.order` and adaptive FEM projects with `mesh.order = 2` (size exponent 1/(p + d/2)). New benchmark `amr_kirsch_quadratic` (tri6 2D, tet10 3D).
- **Solvers for large models:** `solver.method` = `auto`, `direct`, `cg`, `amg` (CG with smoothed-aggregation AMG from pyamg, rigid body modes as near-null space) or `petsc` (petsc4py, CG + GAMG). Optional extras `amg` and `petsc`. New benchmark `fem_large_model_solvers` (107 163 DOF).
- **Heat transfer** (`osop.fem.thermal`): steady and transient conduction (θ-method) with fixed temperatures, heat flux, convection and volumetric sources; analysis types `heat` and `transient_heat`.
- **Thermal stress** (`thermal_stress`): one-way coupling with plane-strain out-of-plane expansion.
- **Structural dynamics** (`osop.fem.dynamics`): Newmark average acceleration (`dynamic`) and harmonic response (`harmonic`), Rayleigh damping and structural loss factor, load amplitudes step/ramp/sine/pulse.
- **Nonlinear statics** (`osop.fem.nonlinear`, `nonlinear`): total Lagrangian neo-Hookean hyperelasticity and small-strain J2 plasticity with isotropic hardening, consistent tangents, Newton–Raphson with load stepping and step halving.
- Pressure loads (`{"type": "pressure"}`) on any boundary; `ring` geometry (quarter annulus).
- `Material` fields `k`, `cp`, `alpha`, `sigma_y`, `H`.
- Six physics benchmarks (`fem_heat_conduction`, `fem_transient_heat`, `fem_thermal_stress`, `fem_dynamics`, `fem_hyperelastic`, `fem_plasticity`), a physics user guide and seven new examples.

### Changed
- The sparse stiffness pattern uses 32-bit indices.
- Modal mass matrices always use the accurate quadrature rule.
- `run_nlp_topology` returns the best feasible design of the final projection stage when the outer loops do not converge, instead of the last iterate. The IPOPT frequency benchmark failed on some CPUs (BLAS kernels) because the last iterate had switched to a poorer mode shape; it now gives ω1/ω1,OC = 1.07 on all tested kernels.

### Fixed
- CalculiX export splits element records longer than 16 entries (needed for C3D20).

## 0.6.0 – 2026-12-06

### Added
- **Gradient-based topology optimization with several constraints** (`osop.opt.gradient`, `method: "ipopt"` or `"slsqp"`):
  - objective `compliance`, `volume`, `stress` or `frequency`, and any list of `volume`, `compliance`, `stress` and `frequency` constraints;
  - solved by the open-source interior-point optimizer **IPOPT** (optional dependency through `cyipopt`, extra `ipopt`) or SciPy's SLSQP for small meshes;
  - hard von Mises stress constraints: p-norm with the adaptive normalisation of Le et al. (2010);
  - frequency maximisation by the bound formulation, with the volume constraint as an equality;
  - outer loops with projection continuation, warm starts, move limits and automatic scaling;
  - `nlp_gradient_check` verifies all sensitivities against finite differences.
- New benchmarks `opt_ipopt_mbb`, `opt_ipopt_stress_lbracket` and `opt_ipopt_frequency_beam`; they are skipped when IPOPT is not installed.
- New example `lbracket_stress_ipopt.json`.
- CI installs the Ipopt library and cyipopt.

### Changed
- `StressModel` takes `Emin` and returns the gradient of each load case separately (`grads`).

## 0.5.0 – 2026-12-06

### Added
- **Multiple load cases** for topology optimization (`load_cases` in project files, `TopologyProblem(loadcase=[...], weights=[...])`): weighted sum of compliances, for SIMP (with projection and adaptive refinement) and BESO; each case may have its own supports.
- **Stress-based topology optimization** (`osop.opt.stress`, `objective: "stress"`): BESO with a weighted compliance / p-norm von Mises objective, qp-relaxed element stresses and adjoint sensitivities.
- **Modal analysis** (`osop.fem.modal`, `analysis: {"type": "modal"}`): consistent mass matrices, shift-invert Lanczos eigensolver, mass-normalized modes, VTU mode shapes.
- **Frequency topology optimization** (`osop.opt.frequency`, `objective: "frequency"`):
  - maximizes the fundamental eigenfrequency with SIMP;
  - uses the Du–Olhoff mass interpolation and handles repeated eigenvalues;
  - damped OC update, with a safeguard that rejects steps that cut a load path;
  - optional Heaviside projection and non-structural point masses.
- **Plane frames** (`osop.fem.frame`, geometry `frame`): Euler–Bernoulli beam-columns with rectangular or circular sections, end forces and extreme-fibre stresses.
- **Frame sizing** (`osop.opt.frame_sizing`, `type: "frame_sizing"`): minimum weight under stress and drift limits, SLSQP with analytic direct-differentiation sensitivities.
- **Adjoint shape sensitivities** for RBF shape optimization (`gradient: "adjoint"`, the new default): one solve per iteration, checked against finite differences (`gradient_check`).
- New geometry `l_bracket` (optional load pad).
- New benchmarks: `fem_modal_cantilever`, `fem_frame_beams`, `opt_frame_sizing`, `opt_stress_lbracket`, `opt_frequency_beam`, `opt_multiload_symmetry`; `opt_rbf_hole_shape` also checks the adjoint gradient.
- New examples: `bracket_multiload.json`, `lbracket_stress.json`, `beam_frequency.json`, `beam_modal.json`, `portal_frame_sizing.json`.
- Validation of the new project options; MCP capabilities updated; new documentation sections.

### Changed
- `beso_evolve` is the generic BESO loop, shared by the compliance and stress objectives.
- Eigen-solutions use a fixed start vector, so runs are reproducible.

## 0.4.0 – 2026-12-06

### Added
- **Quadratic elements** `tri6` and `tet10`:
  - isoparametric, with mid-nodes placed on the curved CAD geometry (`mesh.order = 2`);
  - Gmsh high-order optimization untangles folded elements;
  - consistent traction loads on curved quadratic facets;
  - VTK and CalculiX (CPS6, C3D10) export.
- **BESO** (`osop.opt.beso`, soft-kill, Huang & Xie 2007): bi-directional evolutionary topology optimization on any mesh; `method: "beso"` in project files.
- **Heaviside projection** with β-continuation for crisp 0/1 topology designs (`projection`, `beta`, `beta_max`, `beta_interval`, `eta`, `ctol`).
- **3D adaptive mesh refinement**:
  - ZZ estimator for tet4;
  - 3D size update and robust 3D remeshing through a Gmsh size callback;
  - dimension-independent P1 field transfer;
  - adaptive topology optimization in 3D.
- Error-driven **adaptive analysis** in project files (`mesh.adaptive`).
- New geometry `plate_with_hole_3d`.
- New benchmarks:
  - `opt_mbb_beso_heaviside` and `amr_kirsch_3d`;
  - extended `fem_patch_test` (quadratic pure-bending patch test for tri6/tet10), `fem_cantilever_timoshenko` (tri6, rate 2), `fem_crosscheck_calculix` (tet10) and `fem_3d_cantilever` (tet10).
- New examples: `bracket_topology_heaviside.json`, `bracket_topology_beso.json`, `bracket3d_quadratic.json`, `plate_hole_3d_adaptive.json`.
- Validation of the new project options; MCP capabilities updated.

### Changed
- Simplex elements are oriented positively at import (required by CalculiX).
- `Mesh.element_size()` for tetrahedra now matches the Gmsh target size (edge of the regular tetrahedron of equal volume).

## 0.3.0 – 2026-12-06

- Continuous integration (GitHub Actions), MCP server for AI agents, `osop validate`, and the MkDocs user documentation.
- CAD → mesh → FEM → optimization → adaptive refinement workflow, Benchmark Hub, command-line interface and Python API.
