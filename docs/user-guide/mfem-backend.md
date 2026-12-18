# MFEM as the FEM core

AdaptOSOP can hand the finite element work of a topology optimization to [MFEM](https://mfem.org) (BSD-3-Clause), through its Python bindings PyMFEM. MFEM partitions an **unstructured** mesh over the MPI ranks, refines it in parallel, assembles and solves the elasticity problem with hypre. AdaptOSOP keeps the geometry, the meshing, the optimization (filter, SIMP, MMA), the project file and the output.

This is the second route to very large models in the [roadmap](solvers.md#roadmap-very-large-models). The [distributed optimizer](distributed-optimization.md) (`adaptosop.dist`) needs a box or a rectangle on a structured grid. The MFEM backend runs on any AdaptOSOP geometry with linear elements: CAD parts, the L-bracket, the 2D bracket with holes, extrusions.

![2D bracket optimized with the MFEM core and with AdaptOSOP's serial MMA](../figures/mfem_bracket.png)

## Installation

PyMFEM's parallel build comes as wheels for Linux and macOS:

```bash
pip install mfem mfem-mpich      # PyMFEM with MPI (brings MPICH and its own mpi4py)
pip install -e ".[mfem]"         # the same, from the AdaptOSOP source tree
```

`mfem-mpich` brings MPICH and an mpi4py built for it. Do not install it in the same environment as an Open MPI build of petsc4py (the `petsc` extra): the two MPI libraries conflict. Use a separate virtual environment for the MFEM backend. `adaptosop validate` warns when PyMFEM is missing.

## Usage

Set `"backend": "mfem"` in the `distributed` object of a topology optimization and run under MPI:

```json
{
  "name": "lbracket3d_mfem",
  "geometry": {"type": "l_bracket_3d", "L": 100, "a": 40, "pad": 8, "T": 10},
  "mesh": {"h": 4.0},
  "material": {"E": 70000, "nu": 0.3},
  "boundary_conditions": [{"set": "top", "components": [0, 1, 2]}],
  "loads": [{"type": "force", "set": "load", "vector": [0, -100, 0]}],
  "optimization": {"type": "topology", "distributed": {"backend": "mfem", "refine": 1}, "volfrac": 0.4,
                   "rmin": 5.0, "projection": true, "max_iter": 100, "passive_solid": ["pad"]}
}
```

```bash
mpiexec -n 4 adaptosop run examples/lbracket3d_mfem.json
mpiexec -n 2 adaptosop run examples/bracket_mfem.json      # 2D, quadratic elements, STEP/STL export
```

Without `mpiexec` the same project runs on one process.

**How the model is built.**

1. Rank 0 meshes the geometry as in any AdaptOSOP run (`mesh.h`, `mesh.quad`, `mesh.refine`).
2. Rank 0 writes the mesh in MFEM's format; every rank reads it and MFEM partitions it with METIS. Each rank then keeps only its part.
3. `refine` uniform refinements are done in parallel. Each one multiplies the element count by 4 (2D) or 8 (3D), without a larger serial mesh. Curved boundaries stay as meshed, with straight element faces.

**Problem.** Minimum compliance with a volume constraint, as in the distributed optimizer: SIMP (`penal`, void stiffness 10⁻⁹ E), optional Heaviside projection (`projection`, `beta_max`, `eta`), passive regions, MMA with global sums. Stopping: `tol` on the largest density change, or `ftol` on the mean relative change of the compliance over the last 5 iterations.

**Filter.** The densities are filtered with the PDE (Helmholtz) filter of Lazarov and Sigmund (2011): −r² ∇²ρ̃ + ρ̃ = ρ, with r = `rmin` / (2√3), solved with CG and BoomerAMG. Its cost does not grow with the radius, and it needs no neighbour search across ranks. Designs are close to those of AdaptOSOP's density filter of the same `rmin`, with slightly smoother edges.

**Supports, loads and passive regions.**

- Supports and loads name **boundary (facet) groups** of the mesh, for example `top`, `load`, `bolt1` or a CAD face group. Point and node groups are not available, because MFEM applies them through the faces.
- A `force` load is the total force on the group, spread as a uniform traction. A `traction` load is a force per area (in 2D per length and thickness, as elsewhere in AdaptOSOP).
- `passive_solid` and `passive_void` name element sets of the mesh.

**Options** in `"distributed": {...}`:

| Key | Default | Meaning |
|---|---|---|
| `backend` | `"petsc"` | `"mfem"` selects this backend |
| `refine` | 0 | uniform refinements done in parallel after the partitioning |
| `order` | 1 | order of the displacement elements (1 or 2). The densities stay constant per element |
| `rtol` | 1e-6 | tolerance of the CG solve, relative to the preconditioned norm of the load |
| `gather_limit` | 2 000 000 | the largest design (elements) gathered on rank 0 for `design.png` (2D) and the STL/STEP export |

**Linear solver.** CG with hypre BoomerAMG. The AMG uses the systems options (one unknown per component), except for quadratic elements in 2D, where the elasticity options with the rigid-body modes cut the CG iterations from several hundred to about 20 on the 2D bracket. Each solve starts from the displacements of the previous iteration.

**Element order.** In 2D, `order: 2` is cheap and gives accurate bending. In 3D, quadratic tetrahedra make the AMG much slower (a 24 000 DOF L-bracket solve took 13 s on 4 ranks, against well under a second for linear elements of the same DOF count); prefer `order: 1` with `refine` there.

## Output

- `design/design.pvd` with `design/Cycle000000/`: one VTK piece per rank with the density and the displacement, for ParaView.
- `results.json`: compliance, volume, history and, under `distributed`: ranks, elements and DOF, mean CG iterations, times per phase (filter, solve, sensitivities, MMA) and memory per rank.
- Without `refine`: the design is gathered on rank 0 for `design.png` (2D) and the export (`"export": true`: STEP and STL as in serial runs). After a parallel refinement the refined mesh exists only in pieces, so the export is skipped and `results.json` says so.

## Verification

Benchmark `opt_mfem` and the tests in `tests/test_mfem_core.py`:

- **Elasticity.** On the 3D L-bracket, MFEM gives AdaptOSOP's serial compliance to 1e-8 for linear tetrahedra and for quadratic tetrahedra (AdaptOSOP's tet10). On the 2D bracket with thickness, the same holds for plane stress.
- **Gradient.** The filtered compliance gradient matches central finite differences to 1e-7. The PDE filter keeps constants and its chain rule is its transpose (to 1e-14).
- **Optimization.** On the 2D bracket (7 375 triangles), AdaptOSOP's serial direct solver reproduces the compliance of the MFEM design to 4e-13. The design has the topology of AdaptOSOP's serial MMA design, and its compliance is 5.5 % higher (97.6 against 92.6), because the PDE filter leaves slightly wider gray edges than the density filter.
- **Ranks.** 2 ranks reproduce 1 rank to 5e-9 (30 iterations of the bracket); on the L-bracket, 2 and 3 ranks give the 1-rank elasticity solution.

## Performance

3D L-bracket (`examples/lbracket3d_mfem.json` with `refine: 2`): 5 279 tetrahedra from Gmsh, refined twice in parallel to 337 856 tetrahedra and 200 913 DOF; 20 iterations without projection, on an otherwise idle 4-core machine:

| Ranks | Total | Solves | Mean CG iterations | Memory of the largest rank |
|---|---|---|---|---|
| 1 | 628 s | 578 s | 88 | 1 654 MB |
| 2 | 346 s | 314 s | 89 | 960 MB |
| 4 | **214 s** | 189 s | 89 | 627 MB |

Four ranks are 2.9 times faster than one, and each needs 38 % of the memory. The solves take 90 % of the time; the PDE filter, the sensitivities and MMA together take less than 5 %. The CG iteration count does not grow with the number of ranks. The compliance agrees between the runs to 2e-6, the CG tolerance.

## Limits

- Minimum compliance with a volume constraint and one load case. Stress, frequency, buckling and coupled responses need the serial optimizers.
- Linear elements in the AdaptOSOP mesh (tri3, quad4, tet4, hex8); `order` raises the order of the displacement field only.
- Adaptive mesh refinement between optimization cycles is not used with this backend yet; the parallel uniform refinement makes the mesh finer everywhere.
- Needs PyMFEM in an MPI environment of its own (see Installation).
