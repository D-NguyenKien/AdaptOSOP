# Exporting designs (STEP, STL)

A topology optimization result is a density per element. AdaptOSOP turns it into geometry that CAD systems and 3D printers read:

| File | Content | Use |
|---|---|---|
| `design.step` | 2D: the design extruded to the thickness, as a solid with B-spline edges. 3D: a solid with smooth B-spline faces (or, on request or as fallback, a faceted solid, one planar face per triangle) | CAD (FreeCAD, other STEP readers), further design work |
| `design_2d.step` | 2D only: the planar face of the design | 2D CAD, re-analysis in AdaptOSOP (`cad_file` geometry) |
| `design.stl` | closed, consistently oriented triangle surface (binary) | 3D printing (slicers), re-meshing (`stl_file` geometry) |

## What the STEP file contains

`design.step` is a text file in the ISO 10303-21 format (AP214, millimetres) with **one solid**, not a finite element mesh. CAD systems (FreeCAD, SolidWorks, CATIA, Fusion 360, …) open it directly.

![Exported STEP files read back](../figures/step_files.png)

| | 2D design (left: `bracket_topology_adaptive`) | 3D design, faceted (middle) | 3D design, smooth (right, default; figure made with 0.16.0) |
|---|---|---|---|
| Shape | the design extruded to the thickness | the iso-surface of the density design | the same surface, fitted |
| Edges and faces | B-spline curves along the optimized boundary, straight lines on the domain boundary; planar and ruled faces | planar triangles (`FACETED_BREP`), the same surface as `design.stl`; 14 942 faces | B-spline faces on the iso-surface, planar faces on the design-domain boundary; 161 faces |
| In CAD | an ordinary solid: holes, fillets, cuts and dimensions can be added | opens, measures and meshes; feature-based editing needs re-modelling | an ordinary solid of a few hundred faces: cuts, holes, shells and Boolean operations work; the faces follow the iso-surface within about one mesh edge length |
| For 3D printing | use `design.stl` | use `design.stl` | use `design.stl` |

The figure is made by `python examples/make_step_figure.py` from the example runs (the faceted file with `adaptosop export ... --faceted`).

## In a project file

Add `export` to a topology optimization:

```json
"optimization": {"type": "topology", "volfrac": 0.4, "rmin": 3.0, "projection": true,
                 "export": true}
```

or with options:

```json
"export": {"formats": ["step", "stl"], "iso": "volume", "smooth": 10, "min_part": 0.01, "thickness": 8.0}
```

| Key | Default | Description |
|---|---|---|
| `formats` | `["step", "stl"]` | files to write |
| `iso` | `"volume"` | density threshold of the solid region: a number in (0, 1), or `"volume"` for the threshold that keeps the volume of the density design |
| `smooth` | 10 | smoothing passes of the boundary |
| `min_part` | 0.01 | pieces smaller than this fraction of the total area or volume are removed |
| `thickness` | `material.thickness` | 2D: extrusion thickness of the solid |
| `mesh_size` | element size | 2D: triangle size of the STL |
| `splines` | true | 2D: B-spline iso-lines (false: straight segments) |
| `step_surfaces` | `"smooth"` | 3D STEP: `"smooth"` (B-spline faces; faceted when a check fails) or `"faceted"` |
| `smooth_timeout` | 300 | 3D: time limit in seconds for the smooth STEP; after it the faceted STEP is written |
| `fillet` | none | 2D: radius of fillets at sharp corners where the design meets a support or a load (`"auto"`: 2 element sizes); see [Corners at supports and loads](#corners-at-supports-and-loads) |
| `step_mesh_check` | 300 | 3D: every smooth STEP attempt is meshed once with Gmsh within this time (seconds, and half the RAM); an attempt that fails counts as failed, and when all fail the faceted STEP is written. 0 skips the check |
| `refine` | 1 | 3D: Loop subdivision levels of the surface before the STL and STEP are written (0–3; each level gives 4 times the triangles) |
| `very_smooth` | false | also write the very smooth design `design_smooth.step` / `.stl` for 3D printing and assembly CAD: `true` (blending radius 2.5 element sizes) or a radius from 0 to 10; see [Very smooth design](#very-smooth-design-3d-printing-assembly-cad) |
| `smooth_radius` | 0 | the same blending for the main `design` files themselves (0: off) |

The files are written to the result folder, and `results.json` gets an `export` entry (and `export_smooth` for the very smooth design): files, exported area or volume, volume fraction, threshold, number of parts and holes, and whether the STL surface is closed and consistently oriented. In 3D, `curves` is `"smooth"` or `"faceted"`, and `step_info` gives the number of faces, the volume difference and the largest and mean distance of the triangle surface to the smooth faces (in mesh edge lengths), or, under `fallback`, why the faceted STEP was written. Export works with every topology method (SIMP, BESO, frequency, stress, IPOPT) and with adaptive meshes.

## From a finished run

```bash
adaptosop export results/bracket_topology_heaviside               # design.step, design_2d.step, design.stl
adaptosop export results/run1 -f stl --iso 0.5 --smooth 20 -o part  # part.stl
adaptosop export results/lbracket3d --faceted -o faceted            # 3D: faceted STEP instead of smooth
```

`adaptosop export` reads `results.vtu` (the `density` field) and, for 2D, takes the thickness from the `project.json` in the same folder.

```bash
adaptosop export results/bracket --very-smooth        # design_smooth.step, design_smooth.stl
adaptosop export results/bracket --very-smooth 3      # blending radius 3 element sizes
```

After a topology run with `export` in a terminal, `adaptosop run` asks whether to write the very smooth design as well (`--very-smooth` writes it without asking, `--no-ask` skips the question). In the FreeCAD workbench, set the study's **Very Smooth** property (group Result) before the run: the very smooth design is written and imported instead of `design.step`.

## In Python

```python
from adaptosop.export import ExportOptions, export_design
r = export_design(mesh, result.xphys, "out/design", ExportOptions(formats=("step", "stl")), thickness=8.0)
print(r.files, r.volume_fraction, r.watertight)

from adaptosop.export import export_very_smooth
r = export_very_smooth(mesh, result.xphys, "out/design")     # out/design_smooth.step, .stl
print(r.smoothing)            # {"radius": 2.5, "n_parts": [1, 1], "holes": [3, 3], "changed": False}
```

## How it works

1. **Nodal densities.** The element densities are averaged to the mesh vertices (weighted by element size). Quadratic elements use their corner nodes.
2. **Threshold.** With `iso: "volume"` the threshold is chosen so that the exported region has the volume of the density design. The region volume is computed exactly for the piecewise-linear field: for a linear function on a simplex with vertex values \(f_i\), the fraction where \(f \ge s\) is \(\sum_i (f_i - s)_+^d / \prod_{j\ne i}(f_i - f_j)\).
3. **Extraction.**
    - 2D: marching triangles; quadrilaterals are split into four triangles about their centre. The boundary of the region is chained into closed rings: outer boundaries counter-clockwise, holes clockwise.
    - 3D: marching tetrahedra. Hexahedra are split into 24 tetrahedra about their face and body centres, so neighbouring elements cut their shared face in the same way. The iso-surface is closed by the clipped faces of the design-domain boundary, which gives a watertight surface. Material that reaches the domain boundary only as a skin thinner than a quarter of an element (a node above the threshold whose edges into the domain all leave the material within a quarter of their length) is removed first: such a skin would become a sliver parallel to the domain face, which CAD systems and mesh generators reject.
4. **Smoothing.** Taubin smoothing, which does not shrink the shape. In 2D every boundary point stays on the mesh edge it was found on, so the smoothed curve cannot cross itself. In 3D (since 0.23.0) the points inside the design domain move freely, each by at most half the length of its mesh edge, and the points on the domain boundary slide along their edges, so they stay on the boundary; moves that would fold a facet are undone. Up to 0.22 the 3D points were also kept on their edges, which removed most of the smoothing and made the surface rougher ([#16](https://github.com/D-NguyenKien/AdaptOSOP/issues/16)): on a cylinder meshed with h = 1, the median angle between neighbouring facets is now 3.8° after the default 10 passes (9.5° without smoothing). Smoothing changes the volume by up to a few percent; it is restored by a common offset distance, found by regula falsi (the volume is continuous and monotone in this distance): along the mesh edges in 2D and on the domain boundary, along the surface normal elsewhere in 3D.
5. **Clean-up.** Small disconnected pieces (`min_part`) are removed.
6. **Refinement** (3D, `refine`, since 0.23.1). The surface is refined by Loop subdivision, which keeps the sharp edges where the iso-surface meets a face of the design domain (crease rules); the crease curves are smoothed first and the volume is restored afterwards by a normal offset. This removes most of the facet look of the STL, and the smooth STEP is fitted to the refined surface.
7. **Geometry.**
    - 2D: iso-line runs become cubic B-splines; runs on the domain boundary stay straight lines. OpenCASCADE (through Gmsh) builds planar faces with holes and extrudes them.
    - 3D: the STL is written as binary STL. The STEP solid gets smooth faces (next section); with `step_surfaces: "faceted"`, or when the smooth solid fails a check, it is written directly as a faceted B-rep (`FACETED_BREP` of planar faces).

## Smooth 3D STEP

The triangle surface is turned into a solid with a few hundred smooth faces (`adaptosop.export_smooth`). Since 0.23.1 ([#20](https://github.com/D-NguyenKien/AdaptOSOP/issues/20)) the curved faces are fitted B-spline surfaces; 0.23.0 used OpenCASCADE filling surfaces for the curved patches, which matched their boundary curves only approximately: the solid looked lumpy, and Gmsh could not mesh some designs ([#17](https://github.com/D-NguyenKien/AdaptOSOP/issues/17)).

1. **Patches.** The surface is cut into disk-shaped patches of about 8 mesh edge lengths across. Sharp edges (dihedral angle above 40°, such as where the iso-surface meets a face of the design domain) always separate patches. Seeds are spread by farthest-point sampling and triangles go to the nearest seed along the surface; a patch that is not a disk, or whose normals turn by more than 70°, is split. Patches smaller than a tenth of the target area are then merged into a neighbour where the result is still a valid patch, and triangles with two neighbours in another patch are moved to it, which removes the zigzag of the patch boundaries. A flat region on a face of the design domain stays one patch, holes included.
2. **Curves.** The boundary between two patches is cut at the vertices shared by three or more patches, and each piece becomes a cubic B-spline fitted by least squares (through its end points, with a small bending penalty). The surface vertices on the boundary are then moved onto their curve, and their neighbours by a decreasing part of that move, so that the faces fitted next meet the curves exactly.
3. **Faces.** A flat patch becomes a plane face, with holes where it has them (since 0.24.0 only a patch that is flat: triangles on a curved face of the design domain, such as a bolt hole, are patches like the others; 0.23.1 could build a plane face across a curved strip with a hole, which gave an invalid solid). Every other patch becomes a bicubic B-spline surface fitted by least squares as a height field over the mean plane of the patch (knot spacing about one mesh edge length, more where the patch is steep), with the curve points weighted 100 times, and is trimmed by its boundary curves (in 3D, or, where OpenCASCADE cannot do that, as with every face in Gmsh 5, by their images in the parameter plane). A patch that cannot be written as a height field (its normals turn too far from the mean plane), or whose fitted face OpenCASCADE cannot trim, gets an OpenCASCADE filling surface instead.
4. **Solid.** All faces are sewn (tolerance 5% of the mean edge length) into closed shells; an inner closed surface becomes a cavity of the solid around it, and separate parts become separate solids.
5. **Checks.** The solid volume must agree with the triangle surface within 3%, the triangle vertices must lie within 1.5 edge lengths of their face, the written file must read back as the same number of closed solids with the same volume, and Gmsh must mesh it into tetrahedra (`step_mesh_check`). Otherwise the construction is repeated with other patch sizes (6 and 11 edge lengths), and if all fail, the faceted STEP is written.

OpenCASCADE can fail, crash or stall on an unlucky patch, so the construction runs in a separate process with a time limit (`smooth_timeout`); a failure never stops the export.

The mesh check was added in 0.23.0 ([#17](https://github.com/D-NguyenKien/AdaptOSOP/issues/17)): with filling surfaces, Gmsh could not mesh some designs (no volume mesh, a stall of an hour, or more than 13 GB of memory). The meshing is limited to `step_mesh_check` seconds and half the RAM, and `step_info` gives the result (`mesh_check`, `fallback`). For re-analysing a 3D design in AdaptOSOP, the STL file remains the quicker route.

| Design | Triangles | Faces (B-spline + planar) | Volume difference | Distance to the surface, max / mean | Mesh check | Time |
|---|---|---|---|---|---|---|
| FreeCAD bracket of [#20](https://github.com/D-NguyenKien/AdaptOSOP/issues/20) (tet4, h = 5 mm) | 61 352 | 193 + 22 | 0.05% | 0.14 / 0.006 edge lengths | 19 821 tetrahedra, 7 s | 41 s |
| plate with a hole and two struts (24 × 12 × 12 hex8, as in `tests/test_issue_20.py`) | 48 800 | 124 + 6 | 0.01% | 0.09 / 0.008 | 9 121 tetrahedra, 4 s | 44 s |

The distances are in edge lengths of the surface before refinement.

![The STEP file of the bracket of #20 in FreeCAD, 0.23.0 and 0.23.1](../figures/step_issue20.png)

## Very smooth design (3D printing, assembly CAD)

The smooth STEP follows the iso-surface of the element densities, which still shows the element size of the optimization mesh as small bumps and creases. For a part to be printed, drawn or used in an assembly, the very smooth design (since 0.24.0) removes them: `export.very_smooth`, `adaptosop export --very-smooth`, the question after `adaptosop run`, or the study's **Very Smooth** property in FreeCAD. It writes `design_smooth.step` and `design_smooth.stl` next to the normal design files, which stay as they are.

1. **Blended density.** The element densities \(\rho_e\) (at the centroids \(c_e\), volumes \(v_e\)) are blended by moving least squares with a linear basis and the Wendland C2 weight \(w\) of radius \(R\) (2.5 element sizes by default): at each point \(x\), \(\varphi(x) = a\) where \((a, b)\) minimize \(\sum_e w(|x - c_e|/R)\, v_e\, (a + b\cdot(c_e - x)/R - \rho_e)^2\). \(\varphi\) is twice continuously differentiable, and it reproduces linear fields exactly, also at the boundary of the design domain.
2. **Level set.** The design surface is the level set \(\varphi = s\). The iso-surface of \(\varphi\) sampled at the mesh points is extracted as usual; its vertices are moved onto the level set by Newton steps along the gradient (vertices on a plane of the design domain stay in it), alternated with a tangential relaxation that keeps the triangles even. With `iso: "volume"` the level \(s\) is adjusted until the surface encloses the volume of the density design. The surface is refined (`refine`) and moved onto the level set again.
3. **STEP.** The smooth STEP is built as in the previous section, with patches of 12 edge lengths across and B-spline knots every 0.75 edge lengths (the level set has no element-size bumps to follow).
4. **Topology.** The numbers of parts and through-holes are compared with the normal export (`smoothing` in the export entry). If the blending closed a hole or cut a thin member, the run prints a note; a smaller radius keeps more of the design.

Details smaller than about \(R\) are blended away, so the radius is a trade-off between smoothness and faithfulness: 2–3 element sizes is usually right.

The linear basis matters. A plain kernel average of the densities (Shepard) lowers the density where the kernel reaches past the boundary of the design domain, and the design pulls away from the supports and the loaded faces: on the bracket below, the loaded face shrank from 20 to 14 mm wide, and the compliance of the shape (analysed on a fine mesh of the design domain with the project's loads) rose by 1.6 times with a radius of 2.3 element sizes and 2.6 times with 3.9. With the linear basis the design keeps its contact with the domain boundary.

![The STEP files of the bracket of #20 in FreeCAD: design.step and design_smooth.step](../figures/very_smooth.png)

Bracket of [#20](https://github.com/D-NguyenKien/AdaptOSOP/issues/20) (tet4, h = 5 mm, volume fraction 0.29), both STEP files meshed again with quadratic tetrahedra (h = 3 mm) and analysed with the supports on the bolt holes and a 1 kN load on the end face:

| File | Faces (B-spline + planar) | Volume | Tip displacement | Time |
|---|---|---|---|---|
| `design.step` | 193 + 22 | 54 795 mm³ | 0.449 µm per N | 41 s |
| `design_smooth.step` (radius 2.5) | 117 + 11 | 54 842 mm³ | 0.349 µm per N | 93 s |

The very smooth design is 22% stiffer here: it touches the bolt holes over a larger area (59 mesh nodes on the hole surfaces against 18), because the blended field keeps its value up to the domain boundary, where the nodal averaging of the normal export lowers it. Re-analyse the file you use, as for any exported design.

### 2D designs

Since 0.24.2 the very smooth design is also written for 2D runs: `design_smooth.step` (the smooth shape extruded by the thickness, as `design.step`), `design_smooth_2d.step` (the planar face) and `design_smooth.stl`. The shape is the one drawn on the right of `design_smoothed.png` (see [Strongly smoothed design figure](#strongly-smoothed-design-figure)): smooth closed spline curves, cut to the design domain, so the edges and corners of the domain stay straight and sharp. Its area is measured exactly and kept within 0.2% of the design area. If `optimization.smoothed_figure` and `export.very_smooth` use the same radius, the shape is computed once.

!!! note "Meshing the smooth STEP"
    The smooth faces are a fit of the exported triangle surface, not a new shape: they are as smooth as the iso-surface allows and follow it within about one mesh edge length. Where the iso-surface meets a face of the design domain at a grazing angle, two face boundaries meet at a sharp cusp. CAD systems accept this, but Gmsh can stall when it meshes such a face finer than about the design's mesh edge length (on `lbracket3d_adaptive`: meshing at element size 3 takes 1 s, at size 2 it did not finish). To mesh an exported design for analysis, use `design.stl` (`stl_file` geometry) or the faceted STEP.

## Adaptive meshes

Export works on any mesh the optimization ends with, also the adaptive triangle meshes of `adaptive` runs. The example `examples/bracket_topology_adaptive.json` exports its design (about a minute in total):

```bash
adaptosop run examples/bracket_topology_adaptive.json -o results/bracket_adaptive
```

![Export from an adaptive mesh](../figures/export_adaptive.png)

The adaptive mesh is fine along the material boundary, where the contour is extracted, so the exported edges are smooth although the mesh is coarse in the void. The figure is produced by `python examples/make_export_figure.py`.

## Accuracy

The `cad_export_reanalysis` benchmark exports SIMP cantilevers (with `refine: 0`, see below) and analyses the exported files again with a new mesh, using the same supports and load:

| Case | Exported volume / design | Re-analysis compliance / design compliance |
|---|---|---|
| 2D, 80 × 40 quad4 → STEP face meshed with tri6 | 1.000 | **0.98** |
| 3D, 32 × 8 × 8 hex8 → STL filled with tet10 | 0.999 | **0.93** (0.95 against the thresholded design on hex20) |
| 3D, the same → STEP solid filled with tet10 | 0.999 | **0.93** |

The exported design is slightly stiffer than the density design, because the density design still contains some intermediate densities, which SIMP penalizes. The files read back with the exported geometry: the re-meshed 2D STEP face within 0.1% of the exported area, the STL of the extruded 2D solid within 0.3% of its volume, and the 3D STEP solid exactly. For this design the smooth 3D STEP solid could not be meshed by Gmsh, so the export wrote the faceted solid (see `step_mesh_check`).

!!! note "Re-analysing an STL"
    The volume mesh of an `stl_file` keeps the triangles of the STL surface. The default `refine: 1` gives the STL 4 times the triangles of the iso-surface, so a model meshed from it can be large: about 150 000 nodes of tet10 for the 3D cantilever above on 24 × 6 × 6 elements, too much for a direct solver on a small computer. For a re-analysis, export with `"refine": 0`, or mesh the STEP solid (`cad_file`), whose element size is set by `mesh.h`.

!!! warning "Resolution"
    The exported shape is only as good as the density field. Members must be **about three elements thick or more**. In a coarse 3D study, 24 × 6 × 6 elements with members one or two elements thick, the exported design was 54% more compliant than the density design, because the averaging to nodes thins these members; on 32 × 8 × 8 elements the difference was within 5%. Check the exported design: re-analyse it (below), and inspect thin members.

!!! warning "One-node hinges"
    With a small filter radius (about 2 elements or less), SIMP designs can contain diagonal members that are one element thick and joined only at element corners. The finite element model transfers load through such a shared node, but the shape has no material there, so the exported members are cut apart. In a 40 × 20 cantilever with `rmin` = 2 elements this made the exported design 13 times more compliant. Use `rmin` of 3 elements or more for designs you want to export.

## Corners at supports and loads

Where the density iso-line meets the edge of the design domain at a support or a load, the exported shape has a corner, often a sharp one ([#8](https://github.com/D-NguyenKien/AdaptOSOP/issues/8)). In the real part the support or load is usually a mounting face or another part, so such a corner is a notch. Since 0.23.0, in 2D:

- `results.json` lists the corners where the iso-line meets the domain boundary (`export.corners`: position, angle on the void side, `at` the support or load next to it, `fillet`), and `export.sharp_corners` counts those below 120° at a support or load. The run log names them and suggests `export.fillet` or `optimization.protect`.
- With `"fillet": r` (or `"auto"`, 2 element sizes) these corners are rounded on the void side: the boundary is continued along the support or load face and joined to the iso-line by a circular arc of radius r. Corners on free edges are left as they are; a fillet there would only add a flange. The volume is matched afterwards as usual, so the members become slightly thinner.

```json
"export": {"formats": ["step", "stl"], "fillet": "auto"}
```

A fillet does not remove the stress peak at an ideal clamp: the linear-elastic stress at the end of a clamped edge is singular, and grows with mesh refinement whatever the shape next to it. On a 160 × 50 cantilever (volume fraction 0.4, clamped left edge, exported and analysed again with h = 0.5), fillets of radius 2.5, 5 and 10 changed the largest stress at the clamp by +0%, −0.2% and −2.6%, and raised the compliance by 0.3%, 1.0% and 2.4%. Use fillets for a shape that can be made and drawn; to give the design more material where it meets the support, keep a region there solid during the optimization with `"protect": {"anchors": "all", "radius": ...}`, which works for compliance problems as well.

Every topology run (except frequency objectives) also reports the **stress hot spots** of the density design (`stress_hot_spots` in `results.json`): up to five places where the von Mises stress of the solid material is at least twice its median, each with its position, stress, ratio to the median and `near`: the support or load next to it, or `"free"`. Hot spots at supports and loads are usually the singular stress of the idealised support; a free hot spot is a real stress concentration of the design. The hot spots come from the analysis of the density design, not of the exported shape. 3D exports do not get fillets yet.

## Re-analysing an exported design

```json
"geometry": {"type": "cad_file", "path": "results/run/design_2d.step", "groups": {...}}
```

A 2D STEP face is meshed like any CAD file, and boundary groups are selected by bounding boxes. A 3D design is re-meshed from its STL:

```python
from adaptosop import mesh as M
m = M.generate({"type": "stl_file", "path": "results/run/design.stl"}, h=0.1, order=2)
clamp = m.nodes_where(lambda X: X[:, 0] < 1e-6)
```

The `stl_file` surface is one boundary entity, so select supports and loads by node coordinates. With `"angle": 40` it is split at sharp edges into patches that bounding-box groups can select; this can be slow for large surfaces.

!!! note "Units and limits"
    - STEP files declare millimetres; the coordinates are those of the model.
    - The smooth 3D STEP is a fitted surface: good for further CAD work (cuts, holes, Boolean operations), but its faces are not features such as cylinders or fillets. The faceted 3D STEP (planar triangles) opens in CAD, but feature-based editing needs re-modelling.
    - Importing a STEP with tens of thousands of faces takes a minute in OpenCASCADE.
    - OpenCASCADE's own mass properties of faces and solids bounded by B-splines are approximate (errors of several percent were seen). The geometry itself is accurate: the meshed face and the STL agree with the exported area and volume.

## Strongly smoothed design figure

Every topology run (since 0.24.2, GitHub issue #23) writes `design_smoothed.png`: the design as it comes out of the optimizer, labelled **After AdaptOSOP run**, next to the same design drawn as a smooth shape, labelled **Strongly smoothed**, at the same scale and view, with the supports (blue triangles) and the loads (red) on both. `design.png` stays as it is. In `results.html` the picture is a second view (**Design view**: interactive / strongly smoothed).

![design_smoothed.png of examples/bracket_topology_adaptive.json](../figures/smoothed_bracket.png)

How the smooth shape is made:

1. The element densities are blended into a smooth field \(\varphi\) by moving least squares with a linear basis over `smoothed_figure` element sizes (2.5 by default, as `very_smooth`); see step 1 of [Very smooth design](#very-smooth-design-3d-printing-assembly-cad). The design stays attached to supports and loads.
2. The shape is the level set of \(\varphi\) that keeps the design volume.
3. 2D: \(\varphi\) is sampled on a grid of 4 points per element size; the outline and every hole are fitted with smooth periodic splines (rms deviation 0.35 element sizes). Each curve is then **faired** (since the fix of GitHub issue #24): among the curves close to it, the one with the least total variation of the tangent angle is taken, that is, the sum of the absolute turning angles is penalized (weight 60 element sizes, less for curves shorter than 60 element sizes). Turning back and forth costs, turning steadily in one direction does not cost more than the turn itself, so a member that is straight in the design comes out as a straight line instead of a wave, an arch stays a smooth arc, and the corners where members meet stay. The problem is convex and is solved by ADMM (alternating direction method of multipliers) with an FFT step in a few hundredths of a second per curve; the corners are then rounded to a radius of at least about 3.6 element sizes. Within 2 element sizes of the domain boundary the curve blends back into the spline, so members meet supports and loads over the same width as in the design. Dead-end spikes inside the domain are cut off (see [Criteria](#criteria-of-the-smoothed-2d-design)). Holes smaller than a circle of diameter equal to the radius and parts below 1% of the area are dropped, and the shape is cut to the design domain. Every curve keeps the area it encloses. The area of the cut shape is measured exactly with OpenCASCADE and the level is corrected until it is within 0.2% of the design area.
4. 3D: the right-hand picture is the iso-surface of the very smooth export (the surface of `design_smooth.stl`), next to the surface of `design.stl`.

![design_smoothed.png of examples/lbracket_stress.json](../figures/smoothed_lbracket.png)

![design_smoothed.png of the 3D cantilever examples/cantilever3d_smoothed.json (tet4)](../figures/smoothed_cantilever3d.png)

`results.json` gets a `smoothed_figure` entry: the radius, the volume ratio of the smoothed design to the design, its numbers of parts and holes and those of the design, and `changed`. If the blending closed a hole or cut a thin member, the run prints a note (here in 3D: 10 through-holes of the design, 6 of the smoothed one); a smaller radius keeps more of the design. Holes smaller than a quarter of an element (pinholes of the iso-line) are not counted.

| Design | Elements | Volume of the smoothed design | Parts, holes (design → smoothed) | Time |
|---|---|---|---|---|
| MBB beam, 90 × 30 quad4 | 2 700 | 100.1% | 1, 8 → 1, 8 | 1.4 s |
| L-bracket, `examples/lbracket_stress.json` | 6 400 | 100.0% | 1, 3 → 1, 3 | 1.7 s |
| bracket, `examples/bracket_topology_adaptive.json` (adaptive tri3) | 19 337 | 100.0% | 1, 6 → 1, 6 | 2.5 s |
| truss of 10 240 quad4 (`tests/test_smooth_design.py`) | 10 240 | 99.9% | 1, 13 → 1, 13 | 3.0 s |
| cantilever, `examples/cantilever3d_smoothed.json` (tet4) | 14 523 | 100.8% | 1, 10 → 1, 6 | 11 s |

Set the radius, or switch the figure off, in the optimization block:

```json
"optimization": {"type": "topology", "volfrac": 0.4, "smoothed_figure": 3.0}
```

`true` (the default) uses 2.5 element sizes, `false` writes no figure. In Python:

```python
from adaptosop.smooth_design import smooth_design_2d, smoothed_figure
s = smooth_design_2d(mesh, result.xphys)            # 2D: s.curves, s.area_ratio, s.n_parts, s.n_holes
smoothed_figure(mesh, result.xphys, "out/design_smoothed.png", smooth=s)
```

### Criteria of the smoothed 2D design

The smoothing blends the densities over 2.5 element sizes, so it can only keep what is wider than that: it does not invent members and it cannot make a thin member thick. A design that is black and white with members at least 2.5 element sizes wide comes out right; a design with thinner or grey members does not, and the run says so. Every 2D run measures these criteria (`smoothed_figure.criteria` in `results.json`), prints a note for each one that is not met and writes it in red under the picture; the places are circled.

| # | Criterion | Limit | When it is not met |
|---|---|---|---|
| 1 | grayness of the design (mean of 4x(1−x)) | ≤ 0.15 (a filtered SIMP design has about 0.1) | note: use projection (Heaviside) |
| 2 | thinnest member of the design (x ≥ 0.5), along its centre line, at least 4 element sizes long | ≥ 2.5 element sizes | note: use a larger filter radius `rmin` |
| 3 | pieces of the design more than one element size away from the smoothed shape (lost members) | none of 4 square element sizes or more | note with the place of the largest: larger `rmin` or projection |
| 4 | dead-end spikes inside the domain thinner than 2.5 element sizes (the ends of a lost member) | — | **cut off** (a dead end carries no load) and counted; this is the only change to the shape besides blending and fairing |
| 5 | thinnest member of the smoothed design | ≥ 2 element sizes | note with the place |
| 6 | area of the smoothed design | design area ± 0.2% | note |
| 7 | supports and loads reached by the smoothed design | all | stress check not made, with the name of the set |
| 8 | compliance and 99th-percentile von Mises stress of the smoothed design ([stress check](#stress-check-of-the-smoothed-design)) | at most 10% above the design after the run | note |

Criteria 2, 3 and 5 are measured at least 1.5 element sizes inside the domain (the cut to the domain boundary makes members look thin there). Thinner members are reported, not thickened: a member that the optimizer made thin, or grey, is a weak spot of the design itself, and the cure is in the optimization, not in the drawing.

![Criteria not met: a pliers half optimized with rmin = 2.5 element sizes; its crossing braces are one element wide and grey](../figures/smoothed_criteria_pliers.png)

The picture shows a design that does not meet them: the crossing braces of this pliers half (filter radius 2.5 element sizes, projection on) are one element wide and grey where they cross. The blending loses them (criterion 3, circled on the design: 47 square element sizes in 3 pieces) and their ends would be left as thin spikes standing on the chords (criterion 4: 2 cut off); the stress check gives 30% more 99th-percentile stress than after the run (criterion 8). Run again with `"rmin": 4.0`, the same design meets criteria 1, 2, 4–8 (two small grey pieces, 20 square element sizes, are still lost), with compliance −2.5% and 99th-percentile stress −17% after smoothing. The other designs of this guide meet all criteria.

The strongly smoothed design is a new shape, not the optimized design. For 2D runs AdaptOSOP therefore re-analyses it (next section); a 3D smooth design should be re-analysed from `design_smooth.stl` before it is used, as any exported design.

### Stress check of the smoothed design

Since the fix of GitHub issue #25, every 2D topology run with a static analysis (compliance and stress objectives, SIMP, BESO, MMA, IPOPT, adaptive and MFEM runs) also writes `smoothed_check.png`: the strongly smoothed shape is meshed with triangles of the element size of the run, gets the supports and loads of the project, and is analysed again. The picture shows the von Mises stress of three states on one colour scale, with the numbers under each:

- **Initial design domain**: the full domain, solid everywhere, before the optimization;
- **After AdaptOSOP run**: the design as the run analysed it (element densities with the SIMP stiffness of the run); the stress is that of the solid material in the elements with density above 0.5, as `max_von_mises_solid` in `results.json`;
- **Strongly smoothed (re-meshed)**: the smoothed shape as a solid part.

![smoothed_check.png of examples/lbracket_stress.json](../figures/smoothed_check_lbracket.png)

`results.json` gets a `smoothed_check` entry with, for each state, the area and its fraction of the domain, the compliance (load cases weighted as in the run), the mean displacement of the loaded nodes, the largest displacement, the largest and the 99th-percentile von Mises stress and the number of elements, and `change_smoothed_vs_optimized` (relative changes of the smoothed design against the design after the run). If the compliance or the 99th-percentile stress of the smoothed design is more than 10% higher, the run prints a note (listed under `worse`), and `results.html` shows the picture as a third **Design view**.

Supports and loads are found on the new mesh by position: a boundary node of the smoothed part belongs to a set when it lies on a boundary edge of that set in the run's mesh. Forces are totals spread over the nodes of their set, so the smoothed part carries the same load. If the smoothed part does not reach a support or a load (the blending cut the member that stood on it), the check stops with a message that names the set.

How to read it:

- The smoothed part is usually a little stiffer than the design after the run (lower compliance), because the intermediate densities at the member edges, which SIMP penalizes, become solid material. On the L-bracket above the compliance is 1.2% lower and the 99th-percentile stress 1.1% higher; on the new test problems of #25 (deep beam, shelf bracket, portal frame, ring spanner) the compliance changed by −15% to +2% and the 99th-percentile stress by −6% to +2%.
- The **largest** stress sits at a support, a point load or a re-entrant corner, where it is singular: it grows as the mesh is refined, and its value on two different meshes is not comparable. Compare the 99th percentile.
- A clearly worse smoothed design has lost members: thin members (about two element sizes or less) are blended away by the radius. On a pair of pliers with thin cross-bracing the 99th-percentile stress of the smoothed design was 36% higher. A smaller `smoothed_figure` radius keeps more of the design; a finer mesh or a larger `rmin` in the optimization gives members that survive the smoothing.

Switch the check off with `"smoothed_check": false` in the optimization block. It takes a few seconds (L-bracket, 6 400 elements: about 1 s for the mesh and the three analyses). In Python:

```python
from adaptosop.smooth_check import check_smoothed_2d, figure
ch = check_smoothed_2d(project, mesh, result.xphys, s)     # s: smooth_design_2d(mesh, result.xphys)
print(ch["table"]["change_smoothed_vs_optimized"])
figure(ch, "out/smoothed_check.png")
```
