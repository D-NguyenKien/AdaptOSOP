# Next release (draft)

**Not released yet.** These changes are on `main` and will go out together in the next patch release (0.22.x), with any further fixes. To try them now: `pip install "adaptosop @ git+https://github.com/D-NguyenKien/AdaptOSOP"`.

**License:** MIT · **Author:** D. Nguyen Kien

The next release fixes what a user met on the first run of the PyPI package. Results of the computations are unchanged.

## Fixes

- **Linux without Gmsh's system libraries.** The Gmsh package from PyPI needs graphics libraries of the operating system, which pip does not install; on servers, in containers and on CI machines they are usually missing. AdaptOSOP now says so instead of showing a traceback:

    ```text
    Gmsh (used by AdaptOSOP for geometry and meshing) cannot be loaded: libGLU.so.1: cannot open shared object file
    ...
      Ubuntu/Debian:  sudo apt-get install -y libglu1-mesa libxcursor1 libxinerama1 libxft2 libxrender1 libxfixes3 libgl1
    ```

    The README and the installation guide list this step before the first run.
- **Realistic run-time estimate.** On a cold start the pre-flight check counted the import of the solver packages as solver time and warned of "at most about 2.1 h" for the bracket example, which runs in about 40 s. The estimate is now about a minute.
- **`adaptosop.about()`** prints the author and copyright notice from Python; `adaptosop.about_text()` returns it as a string.

## Clearer output

- An optimization that ends at its iteration limit reports `"converged": false`. `adaptosop run` now explains this: it is not an error, the design is complete and saved, and the note names the setting to raise for a more settled design.

## Fixes from the first GitHub issues

- **Fewer runs ending with `"converged": false`.** SIMP runs also stop when the compliance has been stationary over 10 iterations (`ctol`), not only with projection; on fine adaptive meshes a few oscillating boundary elements kept the density change above `tol` until the iteration limit. `results.json` gives `stop_reason`.
- **Full history of adaptive runs.** `history` covers every mesh cycle (with `cycle` and `n_elements`); `iterations` is the total and `iterations_final_cycle` the count on the final mesh.
- **Stress of the optimized design.** `results.vtu` has `von_mises_solid`, and `results.json` its maximum and 99th percentile.
- **`split` for 2D `cad_file` models**, to load a patch of an edge, for example when re-analysing an exported design. A group that selects nothing is reported by name, and `validate` warns about unused geometry keys.
- **Load resultants** in `validate`, the run log and `results.json`; in 2D a pressure or traction resultant is value × edge length × thickness.

## Licenses and citation

- The README and the About page explain what the licenses mean in practice. AdaptOSOP is MIT-licensed and contains no Gmsh code; pip installs Gmsh as a separate package. Using AdaptOSOP, including commercially, places no conditions on you, and your results are yours. Only someone who distributes AdaptOSOP bundled with Gmsh as one product must follow Gmsh's license (GPL; the gmsh 5 package on PyPI declares AGPL-3.0-or-later) for it.
- The README lists the papers to cite with AdaptOSOP: Gmsh (Geuzaine & Remacle 2009), SIMP, MMA, GCMMA, the PDE filter and the Heaviside projection.

## Upgrade

```bash
pip install --upgrade adaptosop
```

The full list of changes is in [CHANGELOG.md](https://github.com/D-NguyenKien/AdaptOSOP/blob/main/CHANGELOG.md).
