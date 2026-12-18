# Distributed optimization (MPI)

For models with millions of degrees of freedom (DOF), AdaptOSOP has a fully distributed topology optimizer, `adaptosop.dist`. Every MPI rank holds only its own block of the model: its nodes and elements, its densities, its rows of the filter, its part of the stiffness matrix and its share of the optimizer update. No rank holds the whole model, so the model can grow with the number of ranks. The design follows TopOpt_in_PETSc (Aage, Andreassen and Lazarov, 2015).

![Designs of the distributed optimizer](../figures/distributed_designs.png)

The parallel solver of [Linear solvers and large models](solvers.md#parallel-runs-with-mpi-and-petsc) works differently: there, rank 0 keeps the mesh, the densities and the optimizer, and the other ranks only help with the linear solves. That solver runs every AdaptOSOP problem (any geometry, constraint and method). The distributed optimizer runs one problem type, on a structured grid, but at any size.

## Usage

Set `"distributed": true` in a topology optimization and run under MPI:

```json
{
  "name": "cantilever3d_distributed",
  "geometry": {"type": "box", "L": 96, "W": 48, "H": 48,
               "groups": {"tip": {"bbox": [96, 0, 0, 96, 48, 0]}}},
  "mesh": {"h": 2.0},
  "material": {"E": 1.0, "nu": 0.3},
  "boundary_conditions": [{"set": "xmin", "components": [0, 1, 2]}],
  "loads": [{"type": "force", "set": "tip", "vector": [0, 0, -1]}],
  "optimization": {"type": "topology", "distributed": true, "volfrac": 0.12, "rmin": 3.0,
                   "projection": true, "max_iter": 150, "export": {"formats": ["stl"]}}
}
```

```bash
mpiexec -n 4 adaptosop run examples/cantilever3d_distributed.json
```

Without `mpiexec` the same project runs on one process. With Open MPI inside containers, add `--allow-run-as-root`.

**Problem.** Minimum compliance with a volume constraint. The densities use SIMP (`penal`, default 3; void stiffness 10⁻⁹ E) and a density filter of radius `rmin` (default 1.5 element sizes). Heaviside projection (`projection`, `beta_max`, `eta`) is optional. Passive regions can be set with `passive_solid` and `passive_void`. The optimizer is MMA.

**Geometry and grid.**

- The geometry is a `box` (3D, hex8 elements) or a `rectangle` (2D, quad4 elements). It is meshed as a structured grid with element size `mesh.h`, or with the element counts given in `"distributed": {"grid": [nx, ny, nz]}`.
- From `mesh.h`, counts above 32 are rounded to multiples of 8, so the grid has multigrid levels.
- Axes: x along `L`. In 3D, y runs along `W` and z along `H`; in 2D, y runs along `H`.

**Supports, loads and passive regions** name one of the following:

- A face of the box (`xmin`, `xmax`, `ymin`, `ymax`, `zmin`, `zmax`) or of the rectangle (`left`, `right`, `bottom`, `top`).
- A group with a `bbox`. A bbox can be a face patch, an edge or a single point.

A load's `vector` is the **total force** on the selected nodes. It is spread like a uniform traction: each node gets its tributary length or area, and nodes on the patch boundary get half.

**Options** in `"distributed": {...}`:

| Key | Default | Meaning |
|---|---|---|
| `grid` | from `mesh.h` | element counts `[nx, ny(, nz)]` |
| `pc` | `"mg"` | `"mg"`: geometric multigrid on the grid hierarchy. `"gamg"`: PETSc's algebraic multigrid (used automatically when the grid cannot be coarsened) |
| `smoother` | `"sor"` | multigrid smoother: `"sor"` (symmetric SOR sweeps) or `"chebyshev"` (Chebyshev with Jacobi) |
| `smooth_its` | 1 | smoothing iterations per level |
| `rtol` | 1e-6 | relative tolerance of the Krylov solver |
| `levels` | automatic | multigrid levels |
| `low_memory` | false | compute the coarse operators with PETSc's all-at-once triple product: about 30 % less memory per rank, about 35 % slower solves |
| `gather_limit` | 2 000 000 | the largest design (elements) that is gathered on rank 0 for `design.png` (2D) and the STL/STEP export |

Stopping: the largest density change is below `tol` (default 0.01), or the compliance changes by less than `ftol` (default 10⁻⁴) per iteration on average over the last 5 iterations with the volume constraint met. The run also stops after `max_iter` iterations. With projection, both criteria apply only once β has reached `beta_max`.

**Output.**

- `design.pvtr`, which ParaView opens: density as cell data and displacement as point data. Each rank writes its own piece to `design_pieces/design_<rank>.vtr`.
- `results.json` contains:
  - the compliance, volume, iterations and history;
  - under `distributed`: the grid, ranks, elements per rank, peak memory per rank, multigrid levels, CG iterations, and the time per phase (assembly, solve, sensitivities, filter, MMA).
- Designs up to `gather_limit` elements also get `design.png` (2D) and, with `export`, `design.stl` / `design.step`. To build these, rank 0 gathers one density per element.

## How it works

1. **Grid.** The nodes form a PETSc DMDA (structured grid) with `dim` DOF per node, partitioned into blocks by PETSc. A rank owns the elements whose first corner is one of its nodes. The densities live on a second, cell-centred DMDA with the same blocks.
2. **Assembly.** Each rank adds the matrices of its elements, scaled by E(x), into the distributed matrix in chunks of 4 096 elements. Supports are imposed by zeroing rows and columns.
3. **Solve.** The Krylov solver is conjugate gradients (CG), preconditioned by geometric multigrid.
    - The hierarchy has up to 6 levels. It is built by refining a coarse grid, so the blocks of all levels nest.
    - The coarse operators are Galerkin products, the smoother is symmetric SOR, and the coarsest grid is solved directly.
    - With a stiffness contrast of 10⁹, round-off can make the preconditioner look indefinite to CG. The solver then continues with GMRES, which does not need a symmetric positive definite preconditioner; TopOpt_in_PETSc uses GMRES throughout. Such switches are counted in `krylov_fallbacks`.
    - The previous displacement is the initial guess.
4. **Filter.** The filter is a distributed matrix built from the ghost cells of each block. The filtered densities and the chain rule of the sensitivities are each one matrix-vector product (the transpose for the chain rule).
5. **MMA.** Each rank updates its own densities.
    - The dual problem of the MMA subproblem has one multiplier per constraint. Its sums over the elements are global sums.
    - All sums of one dual evaluation go through one reduction to rank 0 and one broadcast. Every rank then follows exactly the same dual iterations (`adaptosop.opt.mma` with `allsum`).

Only PETSc's own messages (ghost values in matrix products and the solver), a few scalars and the dual sums cross the ranks.

## Verification

- **Distributed solve against the serial solver.** On the same grid, densities and load, the compliance of the distributed solve matches AdaptOSOP's serial direct solver to 10⁻⁸ in 2D and 3D, with geometric and with algebraic multigrid (`tests/test_distributed.py`).
- **Filter.** The filtered densities of a uniform design are 1. The chain rule is the exact transpose of the filter.
- **MMA with distributed variables.** On a vector split between two "ranks", MMA takes the same step as on the whole vector.
- **2 ranks against 1.** The same project on 2 MPI ranks and on one process gives the same compliance to 10⁻⁹ after 30 iterations, with CG tolerance 10⁻¹⁰.
- **Benchmark `opt_distributed`** (half MBB beam, 120 × 40 grid, 50 % material):
    - The serial direct solver re-analyses the distributed design and gets the same compliance to 3·10⁻¹³.
    - The distributed optimizer stops after 56 iterations with compliance 205.1. AdaptOSOP's serial MMA optimizer on the same grid reaches 200.6 after 305 iterations, 2.2 % lower. The two designs differ in a few thin members (see the [Benchmark Hub](../benchmarks.md)).

## Measured performance

The test is a 3D cantilever (clamped at x = 0, line load at the bottom edge of the free end, 12 % material) with 8 optimization iterations. Times include the set-up. Memory is the largest peak resident memory of one rank (each rank also holds about 130 MB of Python and libraries). The machine had 4 cores and was otherwise idle.

| Grid (elements, DOF) | Ranks | Time | Memory per rank | `low_memory` |
|---|---|---|---|---|
| 96 × 48 × 48 (221 184, 0.70 M) | 1 | 192 s | 1 357 MB | – |
| | 2 | 105 s | 1 104 MB | 135 s, 791 MB |
| | 4 | **58 s** | **681 MB** | 79 s, 520 MB |
| 128 × 64 × 64 (524 288, 1.64 M) | 1 | 306 s | 2 917 MB | – |
| | 2 | 165 s | 2 334 MB | – |
| | 4 | **98 s** | **1 339 MB** | 123 s, 971 MB |

- **Speed-up.** Four ranks are 3.3 times faster than one at 0.7 M DOF and 3.1 times faster at 1.6 M DOF. The linear solves take 65–75 % of the time and the assembly 10–20 %. The filter, the sensitivities and MMA take less than 5 % together.
- **Iterations.** The CG iteration counts are the same on every number of ranks: 12–20 per solve at 1.6 M DOF, with 6 multigrid levels.
- **Agreement between rank counts.** The compliances agree to 2·10⁻⁶, which is the CG tolerance.
- **Memory.** On 4 ranks, the largest rank needs about half the memory of a single process. The total over all ranks is larger than for one process: 2.7 GB against 1.4 GB at 0.7 M DOF. Each rank holds its own copy of the libraries, its ghost layers and its share of the parallel coarse-grid products; `low_memory` reduces the last part. On a cluster, the model size is limited by the total memory of the nodes, not by the memory of one of them.

## Limits

- **Problem.** Compliance with a volume constraint only, with one load case. Stress, frequency, buckling and coupled responses use the serial optimizers.
- **Geometry.** Box and rectangle geometries on a structured grid only. Other shapes need passive void regions made of boxes. For CAD geometry and other shapes on unstructured meshes, use [MFEM as the FEM core](mfem-backend.md) (`"backend": "mfem"`).
- **Export.** The STL/STEP export and `design.png` gather the densities on rank 0 (8 bytes per element), so they are limited by `gather_limit`. Larger designs are post-processed from `design.pvtr`, for example with a ParaView contour at density 0.5.
- **Pre-flight.** The pre-flight checks and automatic retries of the serial workflow are not used.

**Reference.** N. Aage, E. Andreassen, B. S. Lazarov, Topology optimization using PETSc: An easy-to-use, fully parallel, open source topology optimization framework, *Struct. Multidisc. Optim.* 51 (2015) 565–572.
