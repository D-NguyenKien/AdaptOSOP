# Viewing results

Every run writes its fields to `results.vtu`. There are four ways to look at them, from no installation at all to full post-processing:

| Where | What you need | Best for |
|---|---|---|
| [`results.html`](#resultshtml-in-a-browser) | a web browser | a quick look, sharing a result by e-mail, results on a machine without AdaptOSOP |
| [`adaptosop view`](#adaptosop-view) | AdaptOSOP (PyVista is installed with it) | sections, thresholds, pictures and animations from the command line |
| [FreeCAD workbench](#in-freecad) | FreeCAD 1.0 or later with the FEM workbench | results next to the CAD part, after a run started from FreeCAD |
| ParaView | [ParaView](https://www.paraview.org) | everything else: plots over lines, calculators, scripted post-processing |

## The fields

| Field | Where | Meaning |
|---|---|---|
| `density` | cells | physical (filtered) density of each element, 0 = void, 1 = solid |
| `density_nodal` | points | density averaged at the nodes (the smooth design surface in all the views below) |
| `design_variable` | cells | the optimizer's variable before filtering and projection |
| `displacement` | points | displacement vector of the final analysis |
| `von_mises_solid` | cells | von Mises stress of the **solid material** in the elements with density > 0.5, zero elsewhere |
| `von_mises_solid_nodal` | points | the same, averaged at the nodes over the solid elements (smooth colours) |
| `von_mises`, `von_mises_nodal` | cells, points | stress of the analysed (penalized) model: analysis runs, stress-constrained designs. Cells: the stress at the element centroid. Points, in a static analysis (since 0.24.0): the stress recovered at the nodes by superconvergent patch recovery, which keeps the stress gradient inside quadratic elements ([#22](https://github.com/D-NguyenKien/AdaptOSOP/issues/22)); `max_von_mises` in `results.json` is its largest value and `max_von_mises_centroid` the largest centroid value (what `max_von_mises` was up to 0.23) |
| `mode_1`, `temperature`, … | points | mode shapes, temperatures of the other analysis types |

All views show the same thing in the same way: the region where the nodal density is at least the threshold (0.5), cut smoothly through the elements, coloured by the nodal values with FreeCAD's blue–cyan–green–yellow–red colour map, from the smallest to the largest value of the shown design. A stress of 1.97–52.0 MPa in FreeCAD is 1.97–52.0 MPa in `results.html` and in `adaptosop view`.

**Units.** AdaptOSOP itself has no units; the views label the results in the unit system of the project, `"units"` in the [project file](project-file.md): `"N-mm-MPa"` (the default, as in FreeCAD and the STEP export: lengths and displacements in mm, stresses in MPa, compliance in N·mm), `"N-m-Pa"`, `"none"` or your own, e.g. `{"length": "in", "stress": "psi", "temperature": "°F"}`.

The von Mises stress of the solid material is the stress the manufactured part will see: in a SIMP model, the stress of an element with density 0.5 is meaningless, so it is left out. The maximum is often a singular peak at a corner of a support or load (see [Corners at supports and loads](export.md#corners-at-supports-and-loads)); `results.json` also gives the 99th percentile (`von_mises_solid_p99`) and up to five `stress_hot_spots`, each with the nearest support or load.

## results.html in a browser

![results.html](../figures/results_html.png)

`adaptosop run` writes `results.html` next to `results.vtu`: a single file with the mesh, the fields and a small WebGL viewer, no internet connection or installation needed. Open it in any recent browser (Firefox, Chrome, Edge, Safari).

| Control | What it does |
|---|---|
| Field, min / max | colour by a field (with its unit); *full range* is the range of the shown design, *up to 99th percentile* hides a singular peak |
| Density threshold | shows the material with nodal density at least the threshold (0.5 by default): a smooth surface through the elements, as in FreeCAD |
| Section | cuts with a plane normal to x, y or z, with a flat, coloured cut face; the slider moves it, *keep the other side* flips it |
| Deformed shape | moves the nodes by the displacement, times the scale factor (*auto*: the largest displacement becomes 10 % of the model size) |
| View | iso, x, y, z; triangle edges; *save picture* writes a PNG |
| Mouse | drag: rotate · right-drag or shift-drag: pan · wheel: zoom · hover: the value under the cursor |

The summary table lists the project, the AdaptOSOP version, compliance, volume fraction, the stress maximum and 99th percentile and the largest displacement, with units.

The page splits quadrilaterals into four triangles and hexahedra into 24 tetrahedra (around face and body centres), draws the surface of the region where the interpolated nodal density is above the threshold (marching tetrahedra, then a light Taubin smoothing of that surface) and clips it, the outer faces of the mesh and the section face against each other, so all values on the surface are interpolated from the nodes.

Large 3D models: the page holds the whole mesh up to about 40 MB of data. Above that it keeps only the smooth surface of the design (density ≥ 0.5, as in `design.stl`) with the values of the nearest node, and a note in the page says that the threshold and section controls are off; use `adaptosop view` for the full model. Switch the page off with `"report_html": false` in the [project file](project-file.md), and write it again later with `adaptosop view RESULT_DIR --html`.

## adaptosop view

![adaptosop view](../figures/viewer_pyvista.png)

```bash
adaptosop view results/bracket                      # window: rotate, slice, threshold
adaptosop view results/bracket --screenshot design.png --view iso
adaptosop view results/bracket --screenshot cut.png --section y --section-pos 0.5
adaptosop view results/bracket --field displacement --screenshot u.png --scale auto
adaptosop view results/bracket --gif deformation.gif   # deformation animation
adaptosop view results/bracket --html                  # (re)write results.html
```

`adaptosop view` opens `results.vtu` (of a result folder, or any `.vtu` file) in a [PyVista](https://pyvista.org) window. It is coloured by the von Mises stress of the design if there is one, over the range of the shown design, and shows the material with nodal density ≥ 0.5 (a smooth cut through the elements; whole elements for results without `density_nodal`).

| In the window | |
|---|---|
| sliders | density threshold and deformation scale |
| `f` | next field |
| `c` | section on / off: a plane widget you can drag and turn |
| `l` | plot along a line: pick two points on the model, the values along the line are plotted with Matplotlib |
| `i` | save a picture of the window (`adaptosop_view_N.png` in the current folder) |

| Option | |
|---|---|
| `--field NAME` | field to colour by |
| `--threshold T` | density threshold (default 0.5; pictures and window) |
| `--scale S \| auto` | deformation scale (pictures) |
| `--section x\|y\|z`, `--section-pos F` | cut at the fraction F of the model size (pictures) |
| `--view iso\|x\|y\|z`, `--size W H`, `--transparent` | pictures |
| `--screenshot PNG` | write a picture without opening a window |
| `--gif GIF` | write an animation of the deformation (0 → full → 0) |

The window needs a display. On a server, pictures and animations work with a virtual display: `xvfb-run -a adaptosop view RESULT --screenshot out.png`.

The animation shows the deformation of the final design. An animation of the design during the optimization would need the density of every iteration, which AdaptOSOP does not store; the convergence history is in `results.json` (`history`) and in the PNG figures of 2D runs.

## In FreeCAD

![Results in FreeCAD](../figures/freecad_results.png)

After *Run*, the workbench loads `results.vtu` into a FEM results pipeline (`<study> results`), next to the imported design. The *AdaptOSOP results* toolbar shows ready-made views:

| Button | View |
|---|---|
| **Stress** | the design (nodal density > 0.5) coloured by the von Mises stress of the solid material |
| **Deformed shape** | the design on its displaced nodes, magnified so the largest displacement is 10 % of the part size (change `Factor` of the *Deformed* filter) |
| **Section** | the design cut by a plane through the middle of the part (move or turn the plane in the task panel) |
| **Density threshold** | the task panel of the threshold, to show more or less material |
| **Plot along line** | the task panel of a line through the part: set its two points, then *Show plot* |
| **Advanced view** | starts `adaptosop view` on the result folder in its own window |

The summary of the study lists the stress maximum, its 99th percentile and the largest displacement. Switch the pipeline off with the study property `ImportResults`. The views use FreeCAD's FEM workbench with VTK (part of the usual FreeCAD builds); without it the study says so in its summary and `results.vtu` can still be opened in ParaView or `results.html` in a browser.

## ParaView

Open `results.vtu`. For the design, apply *Threshold* on `density` (cells, 0.5 to 1) or *Contour* on `density_nodal` at 0.5 for a smooth surface; colour by `von_mises_solid_nodal`. *Warp By Vector* with `displacement` shows the deformed shape, *Clip* a section and *Plot Over Line* the values along a line.

**Stress of a static analysis.** Up to 0.23, `von_mises_nodal` was the average of the element-centroid stresses at each node. With quadratic elements this loses the stress gradient inside the elements, and the stress on a surface in bending came out low ([#22](https://github.com/D-NguyenKien/AdaptOSOP/issues/22)). Since 0.24.0 the nodal stress is recovered by superconvergent patch recovery (Zienkiewicz–Zhu: quadratic least-squares fits of the strains at the superconvergent points of the elements around each vertex). Steel beam 1000 × 50 × 100 mm, both ends clamped, 1 MPa on the top face, tet10 (beam theory: 25 MPa at mid-span on the bottom face; Ansys Mechanical 2023 R1 with quadratic tetrahedra of 16 mm: 24.998 MPa at mid-span, 60.75 MPa at the clamped end):

| Element size | Mid-span, bottom face: centroid average (0.23) | patch recovery (0.24) | Largest value (clamped end): centroid (0.23) | patch recovery (0.24) |
|---|---|---|---|---|
| 40 mm | 20.10 MPa | 25.04 MPa | 41.9 MPa | 48.6 MPa |
| 25 mm | 19.93 MPa | 25.04 MPa | – | – |
| 16 mm | 22.07 MPa | 25.08 MPa | 48.2 MPa | 61.0 MPa |

The value at the clamped end is a stress concentration that grows with mesh refinement; compare stresses away from supports and loads.
