# Geometry and meshing

AdaptOSOP builds geometry with the Gmsh OpenCASCADE kernel and meshes it with Gmsh. Every geometry has **named boundaries** (node and facet sets) and **named regions** (element sets). Boundary conditions, loads, refinement and passive regions refer to these names.

## Built-in geometries

| `type` | Parameters | Boundaries | Regions |
|---|---|---|---|
| `rectangle` | `L`, `H` | `left`, `right`, `bottom`, `top` | `domain` |
| `plate_with_hole` | `W`, `H`, `R`, `quarter` (default true) | `hole`, `left`, `bottom`, `right`, `top` | `domain` |
| `bracket` | `L`=120, `H`=60, `r_hole`=5, `edge`=12, `ring`=4 | `bolt1`, `bolt2`, `load`, `outer` | `design`, `rings` |
| `box` | `L`, `W`, `H` | `xmin`, `xmax`, `ymin`, `ymax`, `zmin`, `zmax` | `domain` |
| `bracket3d` | as `bracket`, plus `T`=8 | `bolt1`, `bolt2`, `load` | `domain` |
| `plate_with_hole_3d` | `W`, `H`, `R`, `T`=1 (quarter plate, cylindrical hole) | `hole`, `left`, `bottom`, `right`, `top`, `front` (z = 0), `back` (z = T) | `domain` |
| `cad_file` | `path`, `groups`, `split` (2D), `mesh_timeout` | from `groups` | `domain` |
| `stl_file` | `path` (closed STL surface, e.g. an exported design), `angle` (optional: split at sharp edges) | – (one surface; with `angle`, patches for `groups`) | `domain` (internal cavities kept) |
| `l_bracket` | `L` (outer size), `a` (arm width), `pad`=0 (square load pad at the tip of the horizontal arm) | `top`, `right`, `left`, `bottom`, `inner_h`, `inner_v`, `load` (pad > 0) | `domain`; `pad`, `design` (pad > 0) |
| `l_bracket_3d` | as `l_bracket`, plus `T`=10 (extruded in z) | as `l_bracket`, plus `front` (z = 0), `back` (z = T) | `domain`; `pad`, `design` (pad > 0) |
| `truss` | `nodes`, `bars`, `node_sets` | from `node_sets` | – |
| `frame` | `nodes`, `members`, `node_sets`, `section`, `sizes` | from `node_sets` | – |

The quarter `plate_with_hole` puts the hole centre at the origin, so `left` and `bottom` are symmetry edges.

Gmsh meshes an imported `cad_file` in a separate process with a time limit of `mesh_timeout` seconds (default 600). Some surfaces, for example the B-spline faces of a smoothed STEP export, can make Gmsh stall or use a lot of memory; the run then stops with an error message instead of hanging. Raise the limit for very large models, or set `"mesh_timeout": 0` to mesh in the same process without a limit. If Gmsh produces no volume elements, the error says so: the solid is usually not closed. For re-analysing an exported 3D design, the STL file (`stl_file`) meshes more reliably than the smoothed STEP file.

A `rectangle` or a 2D `cad_file` can split its edges with `"split": [[x0, y0, x1, y1], ...]`: each segment on an edge becomes a separate boundary piece, which a bounding-box group then names. This puts a support, a load patch or a heat sink in the middle of an edge:

```json
"geometry": {"type": "rectangle", "L": 200, "H": 100, "split": [[95, 0, 105, 0]],
             "groups": {"load": {"bbox": [95, 0, 0, 105, 0, 0]}}}
```

## Named groups (bounding boxes and points)

Any geometry, not only `cad_file`, can take extra groups:

```json
"groups": {"clamp": {"bbox": [0, 0, 0, 0, 60, 0], "tol": 1e-3}}
```

An entity of the boundary dimension (edges in 2D, faces in 3D) joins the group when its bounding box lies inside `[xmin, ymin, zmin, xmax, ymax, zmax]`, enlarged by `tol`. A box over part of an edge selects nothing; cut the edge with `split` first. A group that selects nothing is an error that names the group, and `adaptosop validate` warns about geometry keys that the geometry type does not use.

To re-analyse an exported 2D design (`design_2d.step`) with the load of the original problem, split its edge in the same way:

```json
"geometry": {"type": "cad_file", "path": "result/design_2d.step", "split": [[150, 50, 160, 50]],
             "groups": {"fixed": {"bbox": [0, 0, 0, 0, 50, 0]}, "load": {"bbox": [150, 50, 0, 160, 50, 0]}}}
```

A group can also name **points on its faces** (or edges in 2D): for each point, the face that contains it is selected. The FreeCAD workbench uses this; it does not depend on the face numbering of the CAD file:

```json
"groups": {"bolts": {"points": [[15, 0, 15], [15, 0, 45]]}}
```

A point farther than `tol` (default 1e-4 × the model size) from every face is an error, so a selection that no longer matches the geometry is not silently ignored. `bbox` and `points` can be combined in one group.

## Element types

| Element | When |
|---|---|
| `tri3` | 2D (default) |
| `quad4` | 2D with `"quad": true` (recombined, all quadrilaterals) |
| `tet4` | 3D geometries (default) |
| `tri6` | 2D with `"order": 2` (quadratic triangle) |
| `tet10` | 3D with `"order": 2` (quadratic tetrahedron) |
| `hex8` | 3D with `"quad": true` (all-hexahedral mesh: each tetrahedron is split into four hexahedra) |
| `quad8`, `hex20` | `"quad": true, "order": 2` (serendipity quadrilateral / brick) |
| `quad9` | 2D with `"quad": true, "order": 2, "serendipity": false` (Lagrange quadrilateral) |
| `bar2` | `truss` |
| `beam2` | `frame` |

### Quadratic elements

`"order": 2` asks Gmsh for second-order elements:
- the mid-edge nodes are placed **on the CAD geometry**, so holes and fillets are represented by curved edges;
- Gmsh's high-order optimizer then untangles any element that the curved edges would fold.

Quadratic elements are far more accurate per DOF in bending and around stress concentrations. On the 3D cantilever benchmark, tet10 on the coarsest mesh has a 0.9% error, while tet4 on a mesh with about 6× more DOF still has 5.6%.

Node ordering follows VTK and CalculiX (CPS6, CPS8, C3D8, C3D10, C3D20), so `results.vtu` opens directly in ParaView and the CalculiX cross-check works unchanged.

### Hexahedral meshes

For general 3D geometry, Gmsh builds an all-hexahedral mesh by splitting every tetrahedron into four hexahedra; AdaptOSOP enlarges the internal tetrahedron size so that the hexahedron edges are about `h`. These hexahedra are valid but less regular than a structured grid. For prismatic domains, `adaptosop.mesh.structured_hex(nx, ny, nz, L, H, W)` gives a structured hex8 grid with node and facet sets `left/right` (x), `bottom/top` (y) and `back/front` (z).

`adaptosop.mesh.quadratic(mesh, serendipity=True)` converts a linear mesh with straight edges into a quadratic one: tri3 → tri6, tet4 → tet10, quad4 → quad8 (or quad9 with `serendipity=False`) and hex8 → hex20. Facet and node sets receive their mid-nodes.

Adaptive refinement uses triangle or tetrahedron meshes.

## Mesh size control

```json
"mesh": {"h": 4.0, "h_min": 0.5,
         "refine": [{"near": "hole", "size": 0.5, "dist": 10, "dist_min": 1}]}
```

From Python, `adaptosop.mesh.generate(spec, h, quad=..., refine=..., size_field=(background_mesh, node_sizes))` accepts a size field given at the nodes of an existing mesh. The adaptive loops use this.

## Command line

```bash
adaptosop mesh '{"type": "plate_with_hole", "W": 10, "H": 10, "R": 1}' -s 0.5 -o plate.png  # picture
adaptosop mesh '{"type": "box", "L": 100, "W": 10, "H": 10}' -s 2 -o box.vtu          # VTU for ParaView
adaptosop cad '{"type": "bracket3d", "T": 10}' -o bracket.step                          # STEP export
```

![2D mesh](../figures/cad_mesh_2d.png)
![3D mesh](../figures/cad_mesh_3d.png)
