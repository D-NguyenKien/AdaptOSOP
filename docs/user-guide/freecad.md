# FreeCAD workbench

The **AdaptOSOP workbench** runs topology optimization from FreeCAD. You pick the part, its supports and its loads in the 3D view, set the material and the problem in the property view, and press *Run*. AdaptOSOP meshes and optimizes the part in the background, and the optimized design comes back into the document as a solid with smooth faces.

![The AdaptOSOP workbench in FreeCAD](../figures/freecad_workbench.png)

## Installation

1. Install AdaptOSOP (in any Python environment, see [Installation](../installation.md)).
2. Install the workbench into FreeCAD:

    ```bash
    adaptosop freecad install
    ```

    This links the workbench folder into FreeCAD's user `Mod` folders (`~/.local/share/FreeCAD/Mod` and the versioned `~/.local/share/FreeCAD/v*/Mod` on Linux, `%APPDATA%\FreeCAD\Mod` on Windows, `~/Library/Application Support/FreeCAD/Mod` on macOS). Use `--copy` to copy the files instead of a link, and `--mod-dir DIR` for another folder. `adaptosop freecad path` prints where the workbench is.

3. Restart FreeCAD and choose **AdaptOSOP** in the workbench list.
4. If FreeCAD does not find the `adaptosop` command (for example when AdaptOSOP is installed in a virtual environment), set it in **AdaptOSOP → Settings**, e.g. `/home/me/venv/bin/adaptosop` or `python3 -m adaptosop`. The environment variable `ADAPTOSOP_COMMAND` works too. On Windows the path can be typed as it is, with backslashes (e.g. `C:\Users\me\venv\Scripts\adaptosop.exe`); put it in double quotes if it contains spaces.

FreeCAD 1.0 or later is needed. AdaptOSOP runs as a separate program with its own Python, so it does not need to be installed into FreeCAD's Python, and FreeCAD's Python version does not matter.

## Workflow

| Step | Toolbar | What to do |
|---|---|---|
| 1 | ![](../figures/freecad_icons/study.svg){ width=20 } **New study** | Select a solid (a Part, PartDesign or imported STEP solid). The whole solid is the design space. |
| 2 | ![](../figures/freecad_icons/support.svg){ width=20 } **Support** | Select one or more faces (Ctrl+click), then press *Support*. All directions are held; untick `FixX`, `FixY` or `FixZ` for a sliding support. |
| 3 | ![](../figures/freecad_icons/load.svg){ width=20 } **Load** | Select faces, press *Load*, and set `Force` (total force in N, spread over the faces by area) or `LoadType` = Pressure and `Pressure` (MPa, positive into the part). |
| 4 | property view | Set the material (`YoungsModulus` in MPa, `PoissonRatio`), the `Problem`, `VolumeFraction` or `StressLimit`, and the `MeshSize`. |
| 5 | ![](../figures/freecad_icons/check.svg){ width=20 } **Check study** | Lists what is missing, or writes the AdaptOSOP project file. |
| 6 | ![](../figures/freecad_icons/run.svg){ width=20 } **Run** | Runs AdaptOSOP in the background. Its output appears in the report view (View → Panels → Report view); FreeCAD stays usable. At the end a summary is shown and the design is imported. |
| 7 | ![](../figures/freecad_icons/design.svg){ width=20 } **Import design** | Imports the design of the last run again (e.g. after `ImportDesign` was switched off). |
| 8 | ![](../figures/freecad_icons/stress.svg){ width=20 } **Stress**, **Deformed shape**, **Section**, **Density threshold**, **Plot along line**, ![](../figures/freecad_icons/view.svg){ width=20 } **Advanced view** | Look at the stress and displacement of the design (toolbar *AdaptOSOP results*, see [Results in FreeCAD](#results-in-freecad)). |

Supports are drawn as green outlines of their faces, loads as red outlines. Units are FreeCAD's: mm, N and MPa.

### Study properties

| Property | Default | Meaning |
|---|---|---|
| `Problem` | `compliance` | `compliance`: stiffest design for a volume fraction. `compliance_stress`: the same, with a von Mises stress limit. `volume_stress`: lightest design with a stress limit |
| `VolumeFraction` | 0.3 | allowed fraction of the part's volume |
| `StressLimit` | – | von Mises stress limit in MPa (stress problems) |
| `YoungsModulus`, `PoissonRatio`, `Density` | 210000, 0.3, 0 | material (MPa, –, t/mm³) |
| `MeshSize` | diagonal / 30 | element size; the adaptive mesh starts at twice this size and refines to half of it along the design boundary |
| `FilterRadius` | 0 (= 2 × mesh size) | smallest member scale |
| `Method` | `auto` | `auto` (SIMP for compliance, MMA with a stress limit), `simp`, `mma`, `gcmma`, `ipopt` |
| `MaxIterations` | 100 | iterations of SIMP |
| `AdaptiveMesh` | true | adaptive mesh (see [Adaptive mesh refinement](adaptive.md)) |
| `ImportDesign` | true | import `design.step` after the run |
| `ImportResults` | true | load `results.vtu` into a FEM results pipeline after the run |
| `WorkingDirectory` | next to the document | folder of the run |
| `Status`, `Summary`, `Design`, `Results` | – | results of the last run (read-only) |

## What is written

The study folder (`WorkingDirectory`, by default `adaptosop_<document>_<study>` next to the saved document) holds:

| File | Content |
|---|---|
| `part.step` | the solid, exported from FreeCAD |
| `project.json` | the AdaptOSOP project; it can also be run without FreeCAD: `adaptosop run project.json -o result` |
| `adaptosop.log` | the output of AdaptOSOP |
| `result/` | `results.json`, `results.vtu` (densities, stresses, for ParaView), `results.html` (open in a browser), `design.step` (smooth solid), `design.stl` |

Faces are passed to AdaptOSOP as **one point on each face** (the `points` group selector, see [Geometry and meshing](geometry-and-meshing.md#named-groups-bounding-boxes-and-points)): AdaptOSOP picks the face of the STEP file that contains the point. This does not depend on how FreeCAD and OpenCASCADE number the faces, and it survives editing the part as long as the selected faces stay where they are. If a face moved, the run stops with *no boundary entity within … of the point*: select the faces again.

A total force is converted to a traction (force / area of the selected faces), so it is spread over the faces in proportion to their area.

## Results in FreeCAD

![Results in FreeCAD](../figures/freecad_results.png)

After the run, the study's summary lists the compliance, the volume fraction, the maximum and 99th percentile von Mises stress of the design and the largest displacement, and `results.vtu` is loaded into a FEM results pipeline (`<study> results`) with four filters: *Design* (nodal density > 0.5), and, in the branch *Views of the design*, *Deformed*, *Section* and *Line*. The *AdaptOSOP results* toolbar switches between them:

| Button | View |
|---|---|
| ![](../figures/freecad_icons/stress.svg){ width=20 } **Stress** | the design coloured by the von Mises stress of the solid material (above) |
| ![](../figures/freecad_icons/deformed.svg){ width=20 } **Deformed shape** | the design on its displaced nodes, the largest displacement magnified to 10 % of the part size (`Factor` of *Deformed*) |
| ![](../figures/freecad_icons/section.svg){ width=20 } **Section** | the design cut by a plane through the middle of the part; move or turn it in the task panel |
| ![](../figures/freecad_icons/threshold.svg){ width=20 } **Density threshold** | the task panel of the threshold (0.5) |
| ![](../figures/freecad_icons/line.svg){ width=20 } **Plot along line** | the task panel of a line through the part: set its points, then *Show plot* |
| ![](../figures/freecad_icons/view.svg){ width=20 } **Advanced view** | opens `adaptosop view` on the result folder in its own window (see [Viewing results](viewing-results.md#adaptosop-view)) |

The figure: the bracket of the example below with mesh size 5 mm and 40 iterations on the final mesh. The views need FreeCAD's FEM workbench with VTK, which the usual FreeCAD builds include; without it, the summary says so, and `results.vtu` (ParaView) and `results.html` (any browser) are still there.

## Example

The figure above: a bracket plate 160 × 20 × 60 mm (aluminium, E = 70 000 MPa, ν = 0.33) held at its two bolt holes (green) and loaded with 1 000 N downwards on its right end face (red), volume fraction 0.3, mesh size 4 mm with the default adaptive mesh (69 000 tetrahedra in the last cycle). The study was created, run and imported with the workbench commands; the run took 6.5 minutes on a shared 4-core machine. The part is shown transparent and the imported design in the *Shaded* display mode.

## Limits

- One solid per study; the whole solid is the design space (no keep-out or keep-in regions yet).
- One load case per study.
- The design is a solid fitted to the optimized density field (see [Smooth 3D STEP](export.md#smooth-3d-step)); to analyse it again, mesh `design.stl`.
- The workbench is tested with FreeCAD 26.3 (conda-forge build) on Linux, with the commands run in FreeCAD's GUI and in `freecadcmd`.
