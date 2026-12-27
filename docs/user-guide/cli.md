# Command-line interface

After installation the `adaptosop` command is on your PATH. `adaptosop --help` lists the sub-commands, and `adaptosop CMD --help` shows the options of each.

| Command | Purpose |
|---|---|
| `adaptosop run PROJECT.json [-o OUTDIR] [-q] [--no-adaptive \| --adaptive]` | run a project (analysis or optimization) and write the results. Topology optimization uses an adaptive mesh by default; `--no-adaptive` runs it on a uniform mesh, `--adaptive` requires the adaptive mesh |
| `adaptosop validate PROJECT.json [--preflight]` | check a project without solving it; exits with code 1 if it is invalid. `--preflight` adds the [pre-flight checks](reliability.md) of a topology optimization |
| `adaptosop mesh SPEC [-s SIZE] [--quad] [-o FILE]` | mesh a geometry spec (a JSON string or file); `FILE` ending in `.vtu` or `.png` |
| `adaptosop cad SPEC -o part.step` | export a parametric geometry to STEP or BREP |
| `adaptosop export RESULT_DIR [-f step stl] [--iso V] [--smooth N] [--faceted] [-o BASE]` | export the topology design of a finished run to STEP / STL (see [Exporting designs](export.md)) |
| `adaptosop view RESULT_DIR [--screenshot PNG] [--gif GIF] [--html] [--field F] [--section x\|y\|z] …` | look at the results: a PyVista window, a picture, a deformation animation, or `results.html` again (see [Viewing results](viewing-results.md)) |
| `adaptosop freecad install [--mod-dir DIR] [--copy]` / `adaptosop freecad path` | install the FreeCAD workbench (see [FreeCAD workbench](freecad.md)) |
| `adaptosop examples [DIR]` | copy the example projects (and their CAD files) into `DIR`; without `DIR`, print the folder of the examples. An installation from PyPI carries them in the package |
| `adaptosop bench list` | list the verification benchmarks |
| `adaptosop bench run [NAMES…] [--level full\|quick] [--group G] [-o DIR]` | run benchmarks (all, by name, or one group: FEM, NAFEMS, Cross-code, OPT, AMR, CAD) and write the JSON and figures; `--quick` = `--level quick` |
| `adaptosop mcp` | start the MCP server for AI agents (see [AI agents](../ai-agents-mcp.md)) |
| `adaptosop about` / `adaptosop --version` | author, license and version |

## Examples

```bash
adaptosop validate examples/bracket_topology_adaptive.json
adaptosop run examples/bracket_topology_adaptive.json -o results/adaptive
adaptosop mesh '{"type": "bracket"}' -s 2 -o bracket.png
adaptosop cad '{"type": "bracket3d"}' -o bracket.step
adaptosop export results/adaptive -f stl    # printable STL of the optimized design
adaptosop view results/adaptive             # rotate, slice and threshold the result
adaptosop view results/adaptive --screenshot design.png --section y
adaptosop run examples/bracket_topology_adaptive.json --no-adaptive   # same project on a uniform mesh
adaptosop bench run fem_patch_test opt_sizing_10bar -o bench
adaptosop bench run --quick          # all benchmarks, reduced sizes (as in CI)
adaptosop bench run --level full --group NAFEMS -o nafems   # one group of the verification report
```

Under MPI, `mpiexec -n N adaptosop run PROJECT.json` runs a project with `"distributed": true` on all ranks ([Distributed optimization](distributed-optimization.md)); for other projects, rank 0 runs AdaptOSOP and the other ranks join the PETSc linear solves ([Linear solvers](solvers.md#parallel-runs-with-mpi-and-petsc)).

The default output directory of `adaptosop run` is `results/<project name>`. When a topology optimization fails, `adaptosop run` retries with fallbacks and, if every attempt fails, prints a plain-language explanation and exits with code 2 (see [Reliability](reliability.md)). The exit code is non-zero when a run fails or a benchmark does not pass, so the commands can be used in scripts and CI.
