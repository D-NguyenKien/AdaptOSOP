# Reliability: checks, retries and diagnosis

A topology optimization can fail for reasons the user cannot see in the project file: a stress limit that no design with the allowed volume can meet, a stress singularity at a sharp corner, supports that leave the part free to move, or a run that needs more time or memory than expected. AdaptOSOP checks for these before it starts, retries automatically when a run fails, and explains the outcome in plain words.

## Pre-flight checks

Before every topology optimization, `adaptosop run` analyses the solid part once (one factorization of the stiffness matrix) and, with a stress constraint, a short minimum-compliance design (30 SIMP iterations). It reports:

| Check | What it finds | Message |
|---|---|---|
| Rigid-body motion | translations or rotations that the supports leave free, for each separate piece of the part | the run stops before it starts, with the free motions named |
| Stress limit attainable? | the limit is below the 99th-percentile von Mises stress of the **solid** part | warning; removing material can only raise the stress, so retries are skipped |
| Stress limit vs. compliance design | the stress of the minimum-compliance design at the allowed volume | warning if a large reduction is needed, a note if the constraint will be active or inactive |
| Stress singularities | the stress peak sits at a sharp re-entrant corner or edge, or next to a point load or point support | warning: the peak grows with mesh refinement and makes a stress limit mesh-dependent |
| Time and memory | gradient-based methods: one evaluation of the run's own responses is timed, × the expected iterations, with the growth of the adaptive mesh; OC and BESO: solve time × solves per iteration × iterations (an upper bound, they usually stop early); solver memory from the factor size or the multigrid estimate. On the robustness matrix the estimate was within a factor of 1.5 of the measured time for SIMP and the gradient-based methods | the estimate (with a range) in the log and in `results.json`; a warning above 15 minutes (with advice) or near the free memory |

The checks never stop a run, except when the part is not held (the stiffness matrix would be singular). They are stored in `results.json` under `preflight`. To see them without running the optimization:

```bash
adaptosop validate project.json --preflight
```

To skip them, set `"preflight": false` in `optimization`.

## Automatic retries

When an attempt fails with an error, or ends with a violated constraint, AdaptOSOP tries a modified project, most promising first:

1. a 1.5× coarser mesh (`mesh.h`), after a memory or time problem;
2. method `mma`, if the method was `ipopt` or `slsqp`;
3. a uniform mesh, if the adaptive mesh was used;
4. method `gcmma` (globally convergent MMA), if the result is infeasible.

The number of retries is set by `"retry"` in `optimization` (default 2; `0` disables them). Retries are skipped when the pre-flight checks show that the stress limit is below the stress of the solid part, and when the limits need clearly more material than allowed (see the next section). The first attempt writes to the output directory, later attempts to `attempts/2`, `attempts/3`, …; the best attempt (feasible, or with the smallest constraint violation) is copied to the output directory. `results.json` lists every attempt (`attempts`) and the one returned (`returned_attempt`).

## When the limits need more material

A problem can be infeasible by construction: with a volume limit of 0.3, no design meets a stress limit that needs half of the material. Other optimizers or meshes cannot help, and "the design does not meet every constraint" is not enough to act on. When an attempt of a gradient-based run (`mma`, `gcmma`, `ipopt`, `slsqp`) with a volume limit and a stress or compliance limit ends infeasible, AdaptOSOP solves the companion problem

> minimise the volume, subject to the same stress / compliance limits

on a uniform mesh with MMA (a fraction of the time of the main run). Its volume is the material the limits need. What happens next is set by `"on_infeasible"` in `optimization`:

| Value | Effect |
|---|---|
| `"suggest"` (default) | the advice is reported (log, `results.json` → `remedy` and `diagnosis.advice`); if the companion volume is more than 1.1× the volume limit, the retries with other optimizers or meshes are skipped |
| `"relax_volume"` | as `"suggest"`, then the problem is solved again with the volume limit raised to 1.05× the companion volume, and that design is returned (`relaxed_volume_limit` in `results.json`). If the pre-flight check already shows a stress reduction of more than 50% against the minimum-compliance design, the companion problem is solved first and the doomed attempt is skipped |
| `"none"` | no companion solve; only the general diagnosis |

Example (3D box, compliance at V = 0.3 with a stress limit of 32.2):

```text
attempt 1 (as specified): infeasible (largest violation 146.6%)
infeasible: solving the minimum-volume problem with the same limits to find the material needed
the limits need more material than allowed: other optimizers or meshes cannot help, no further retries
advice: Raise the volume limit from 0.3 to about 0.466: the lightest design that meets the stress limit(s) uses 0.444 of the volume (...). Set "on_infeasible": "relax_volume" to let AdaptOSOP do this.
advice: Or keep the volume limit 0.3 and raise the stress limit from 32.15 to about 83.26 (the best design found for this volume reaches 79.29).
```

With `"relax_volume"` the same project ends feasible at V = 0.466 (stress 33.0, within the 5% tolerance of the p-norm), and the attempt that could not succeed is not run. `remedy` in `results.json` holds `volume_needed`, `suggested_volume_limit`, `infeasible_by_construction`, the companion run (`companion`) and the advice (`options`). If even the minimum-volume design misses the limit, the advice says that the limit is below what the geometry, load and mesh allow (often a singular stress at a sharp corner or a point load).

## Plain-language diagnosis

Solver messages such as *"Restoration phase failed"* or *"Factor is exactly singular"* are translated into an explanation and advice. If every attempt fails, `adaptosop run` prints, for example:

```text
AdaptOSOP could not complete the run.
The stiffness matrix is singular: the part can move without deforming.
What to do: Check that the supports fix every rigid-body motion ...
```

and exits with code 2. An infeasible result gets a `diagnosis` in `results.json`, such as *"stress 72.4 exceeds the limit 60 by 20.7%"*, with advice. The MCP server returns the same fields (`warnings`, `attempts`, `diagnosis`) to AI agents.

## Mesh quality of adaptive 3D remeshing

Each remesh of the adaptive loop:

- **limits the size gradation**: the nodal target size may grow by at most `gradation − 1` (default 0.4) times the edge length between neighbouring nodes, so element sizes change smoothly from refined to coarse regions (`adaptive.gradation`, `null` to disable);
- **optimises the tetrahedra**: Gmsh's optimiser (threshold 0.3) and the Netgen optimiser run on every graded mesh, and run again while elements with a scaled Jacobian below 0.1 remain;
- **records the quality**: `q_min`, `q_mean` and `n_poor` (elements below 0.1) of the normalised mean-ratio quality (1 for a regular tetrahedron) for every cycle in `results.json` (`cycles`).

On the 3D L-bracket with a typical refinement pattern (a band refined 4×, the far end coarsened 2×), the Netgen optimiser raises the mean quality from 0.81 to 0.86 and the minimum from 0.32 to 0.35, and the gradation limit lowers the largest size jump between elements sharing a node from 3.65 to 3.2.

## Robustness test matrix

`python -m adaptosop.benchmarks.robustness OUTDIR` runs a matrix of 3D parts × methods × constraints, each case as a separate `adaptosop run` with a time limit, and writes `robustness.json` and a table `robustness.md` (success rate and time). See the [technical report](../TECHNICAL_REPORT.md#robustness-test-matrix) for the results.
