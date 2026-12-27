# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Write docs/verification.md from the full Benchmark Hub results stored in docs/benchmarks/.

    adaptosop bench run -o docs/benchmarks          # full level, every benchmark
    python examples/make_verification_report.py

docs/benchmarks/run_resources.json (optional) holds the machine and the peak memory of each
benchmark, sampled while the run was going.
"""
from __future__ import annotations

import glob
import json
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
DOCS = os.path.join(HERE, "..", "docs")
BENCH = os.path.join(DOCS, "benchmarks")
TESTS = os.path.join(HERE, "..", "tests")
ISSUE = "https://github.com/D-NguyenKien/AdaptOSOP/issues/"

# regression set: feature -> (test files, benchmarks)
FEATURES = [
    ("Elements (tri3, tri6, quad4, quad8, quad9, tet4, tet10, hex8, hex20), static solution",
     ["test_fem.py", "test_elements_quad_hex.py"],
     ["fem_patch_test", "fem_cantilever_timoshenko", "fem_3d_cantilever", "fem_kirsch_plate", "nafems_le1",
      "nafems_le10", "fem_crosscheck_calculix"]),
    ("Nodal stress recovery (SPR) and reported von Mises stress", ["test_issue_22.py"],
     ["nafems_le1", "nafems_le10", "nafems_le11", "xcode_calculix_export"]),
    ("Linear solvers (SuperLU, PARDISO, AMG-CG, PETSc)", ["test_linsolve.py", "test_physics.py"],
     ["fem_large_model_solvers"]),
    ("Natural frequencies", ["test_eigen_reuse.py", "test_physics.py"],
     ["fem_modal_cantilever", "nafems_fv32", "xcode_calculix_physics"]),
    ("Linear buckling", ["test_opt_extended.py", "test_eigen_reuse.py"],
     ["fem_buckling_euler", "xcode_calculix_physics"]),
    ("Heat conduction (steady, transient), thermal stress", ["test_physics.py"],
     ["fem_heat_conduction", "fem_transient_heat", "fem_thermal_stress", "nafems_le11", "xcode_calculix_physics"]),
    ("Dynamics, hyperelasticity, plasticity", ["test_physics.py"],
     ["fem_dynamics", "fem_hyperelastic", "fem_plasticity"]),
    ("Frames and trusses", ["test_optimization.py"], ["fem_frame_beams", "opt_frame_sizing", "opt_sizing_10bar"]),
    ("Error estimation and adaptive refinement", ["test_amr_quadratic.py", "test_adaptive_default.py",
                                                   "test_quadratic_beso_amr3d.py"],
     ["amr_kirsch", "amr_kirsch_3d", "amr_kirsch_quadratic", "amr_topology_bracket", "amr_topology_frequency",
      "amr_topology_stress"]),
    ("SIMP, density and sensitivity filters, OC update", ["test_optimization.py", "test_issue_21.py",
                                                         "test_issues_1_5.py"],
     ["opt_mbb_simp", "xcode_top88", "xcode_top3d"]),
    ("Heaviside projection, BESO, several load cases", ["test_optimization.py", "test_quadratic_beso_amr3d.py"],
     ["opt_mbb_beso_heaviside", "opt_multiload_symmetry"]),
    ("Gradient-based optimizers (IPOPT, MMA, GCMMA, exact Hessian)", ["test_gradient_nlp.py", "test_mma.py",
                                                                    "test_opt_extended.py"],
     ["opt_ipopt_mbb", "opt_mma_svanberg", "opt_mma_comparison", "opt_ipopt_exact_hessian"]),
    ("Stress-based design, protected regions", ["test_opt_extended.py", "test_gradient_nlp.py", "test_protect.py"],
     ["opt_stress_lbracket", "opt_ipopt_stress_lbracket", "opt_stress_lbracket_3d", "amr_topology_stress"]),
    ("Frequency and buckling design", ["test_opt_extended.py"],
     ["opt_frequency_beam", "opt_ipopt_frequency_beam", "opt_frequency_3d", "opt_ipopt_buckling_column"]),
    ("Coupled design (heat, thermoelastic, geometrically nonlinear)", ["test_coupled_opt.py"],
     ["opt_heat_conduction", "opt_thermoelastic", "opt_hyperelastic_snap"]),
    ("Shape optimization (RBF morphing, adjoint)", ["test_optimization.py"], ["opt_rbf_hole_shape"]),
    ("Distributed optimization (MPI), MFEM core", ["test_distributed.py", "test_mfem_core.py"],
     ["opt_distributed", "opt_mfem"]),
    ("Geometry, CAD import, meshing in a child process", ["test_cad_mesh.py", "test_issues_0_22_3.py",
                                                          "test_issues_1_5.py"], []),
    ("Design export (STEP, STL, very smooth), re-analysis", ["test_export.py", "test_issue_20.py",
                                                             "test_very_smooth.py"],
     ["cad_export_reanalysis", "xcode_calculix_export"]),
    ("Project files, CLI, pre-flight checks, retries", ["test_workflow_cli.py", "test_first_run.py",
                                                        "test_reliability.py", "test_remedy.py"], []),
    ("Results viewers, FreeCAD workbench, MCP server", ["test_issues_0_23_0.py", "test_freecad_workbench.py",
                                                        "test_mcp_server.py"], []),
    ("Packaging, former name `osop`", ["test_packaging.py", "test_rename_compat.py"], []),
]


def load():
    res = {}
    for p in glob.glob(os.path.join(BENCH, "*.json")):
        name = os.path.basename(p)[:-5]
        if name in ("summary", "run_resources"):
            continue
        with open(p) as f:
            res[name] = json.load(f)
    return res


def pct(v, nd=2):
    return "–" if v is None else f"{100 * v:+.{nd}f}"


def sci(v):
    return "–" if v is None else f"{v:.1e}"


def status(r):
    return "SKIP" if r.get("skipped") else ("PASS" if r.get("passed") else "**FAIL**")


def n_tests(fname):
    with open(os.path.join(TESTS, fname)) as f:
        return len(re.findall(r"^def test_", f.read(), flags=re.M))


def nafems_table(r, unit, fmt="{:.4g}"):
    rows = ["| Element | Mesh n | Elements | DOF | Value | Error % (SPR, reported) | Error % (direct average) | Time (s) |",
            "|---|---|---|---|---|---|---|---|"]
    for et, lst in r["metrics"]["results"].items():
        for x in lst:
            rows.append(f"| {et} | {x['n']} | {x['elements']} | {x['dofs']} | {fmt.format(x['value'])} {unit} | "
                        f"{pct(x['error'])} | {pct(x.get('error_direct'))} | {x['time_s']:.2f} |")
    return "\n".join(rows)


def fv32_table(r):
    t = r["metrics"]["target"]
    rows = ["| Element | Mesh n | DOF | " + " | ".join(f"f{i + 1} (target {v:g} Hz)" for i, v in enumerate(t))
            + " | Largest error % |", "|---|---|---|" + "---|" * len(t) + "---|"]
    for et, lst in r["metrics"]["results"].items():
        for x in lst:
            rows.append(f"| {et} | {x['n']} | {x['dofs']} | " + " | ".join(f"{v:.2f}" for v in x["value"])
                        + f" | {100 * x['error']:.2f} |")
    return "\n".join(rows)


def fig(r, alt):
    out = []
    for p in r.get("figures") or []:
        out.append(f"![{alt}](benchmarks/{os.path.basename(p)})")
    return "\n\n".join(out)


def main():
    R = load()
    res_path = os.path.join(BENCH, "run_resources.json")
    resources = json.load(open(res_path)) if os.path.exists(res_path) else {}
    prov = next(iter(R.values()))["provenance"]
    total = sum(r["runtime_s"] for r in R.values())
    n_pass = sum(1 for r in R.values() if r.get("passed") and not r.get("skipped"))
    n_skip = sum(1 for r in R.values() if r.get("skipped"))
    n_fail = len(R) - n_pass - n_skip
    hw = resources.get("machine", {})
    L = []
    w = L.append
    w("# Verification report\n")
    w(f"This report records the verification of AdaptOSOP {prov['adaptosop_version']} "
      f"([#21]({ISSUE}21)): every benchmark of the Benchmark Hub run at full level on one machine, with the "
      "reference, the criterion, the result and the software versions. It follows the structure of the "
      "verification manuals of commercial and open codes: NAFEMS standard benchmarks over element types and "
      "mesh refinements, analytical and published solutions, a regression set of tests per feature, and "
      "comparison with other codes only where no analytical or NAFEMS reference exists.\n")
    w("## Run\n")
    w("| | |\n|---|---|")
    w(f"| AdaptOSOP | {prov['adaptosop_version']} (commit `{prov.get('git_commit')}`) |")
    w(f"| Date | {min(r['provenance']['timestamp'] for r in R.values())[:10]} |")
    w(f"| Python, NumPy, SciPy, Gmsh | {prov['python']}, {prov['numpy']}, {prov['scipy']}, {prov['gmsh']} |")
    for k, v in resources.get("software", {}).items():
        if k not in ("Python", "NumPy", "SciPy", "Gmsh"):
            w(f"| {k} | {v} |")
    w(f"| Platform | {prov['platform']} |")
    if hw:
        w(f"| Machine | {hw.get('cpu')}, {hw.get('cores')} cores, {hw.get('memory_gb')} GB RAM |")
    w(f"| Benchmarks | {len(R)}: {n_pass} passed, {n_fail} failed, {n_skip} skipped |")
    w(f"| Run time | {total / 60:.0f} min, the sum of the benchmark run times (one process at a time, benchmarks "
      f"one after the other){'; ' + hw['wall_clock'] if hw.get('wall_clock') else ''} |\n")
    w("Reproduce the whole record, or one group, with one command (each benchmark writes `<name>.json` with its "
      "metrics, criterion, result and provenance, and its figures):\n")
    w("```bash\nadaptosop bench run --level full -o results                 # everything\n"
      "adaptosop bench run --level full --group NAFEMS -o results  # one group: FEM, NAFEMS, Cross-code, OPT, AMR, CAD\n"
      "python examples/make_verification_report.py                 # this page, from docs/benchmarks/\n```\n")
    w("The results of this run are stored in `docs/benchmarks/` (JSON and figures). The cross-code references "
      "of top88 and top3d need GNU Octave only to be produced again; the CalculiX comparisons need `ccx` and "
      "are skipped without it.\n")

    groups = {}
    for r in R.values():
        g = groups.setdefault(r["group"], [0, 0, 0.0])
        g[0] += 1
        g[1] += 1 if (r.get("passed") or r.get("skipped")) else 0
        g[2] += r["runtime_s"]
    w("| Group | Benchmarks | Passed or skipped | Run time (min) |\n|---|---|---|---|")
    for g, (n, p, t) in sorted(groups.items()):
        w(f"| {g} | {n} | {p} | {t / 60:.1f} |")
    w("")

    # ------------------------------------------------------------------ NAFEMS
    w("## 1. NAFEMS standard benchmarks\n")
    w("NAFEMS publication TNSB Rev. 3, *The Standard NAFEMS Benchmarks* (1990). The geometries are meshed "
      "directly with Gmsh: mapped meshes of quadrilaterals or triangles in 2D, swept hexahedra and unstructured "
      "tetrahedra in 3D; *n* is the mesh parameter of each case (elements across the width, or the refinement "
      "level). The stress at the target point is the nodal value of superconvergent patch recovery, the stress "
      "AdaptOSOP reports (`von_mises_nodal`, since 0.24.0); the direct nodal average of the element stresses "
      "(the stress at the node evaluated in each element and averaged, as most commercial codes print it) is "
      "given for comparison.\n")
    cases = [("nafems_le1", "LE1 elliptic membrane", "MPa",
              "Quarter elliptic membrane (inner ellipse 2000 × 1000 mm, outer 3250 × 2750 mm, 100 mm thick, plane "
              "stress), 10 MPa outward on the outer edge. Target σyy at D (2000, 0) = 92.7 MPa."),
             ("nafems_le10", "LE10 thick plate under pressure", "MPa",
              "Thick elliptic plate (same ellipses, 600 mm thick), 1 MPa on the upper face, outer face held in x "
              "and y and its mid-plane in z. Target σyy at D (2000, 0, 300) = −5.38 MPa."),
             ("nafems_le11", "LE11 solid cylinder, taper and sphere under temperature", "MPa",
              "Axisymmetric solid revolved over 90°, temperature T = r + z (α = 2.3e-4, E = 210 GPa, ν = 0.3). "
              "Target σzz at A (1, 0, 0) m = −105 MPa.")]
    for key, title, unit, text in cases:
        if key not in R:
            continue
        r = R[key]
        w(f"### {title}\n\n{text}\n\nCriterion: {r['criterion']}. Result: **{status(r)}** "
          f"({r['runtime_s']:.0f} s).\n")
        w(nafems_table(r, unit) + "\n")
        w(fig(r, title) + "\n")
    if "nafems_fv32" in R:
        r = R["nafems_fv32"]
        w("### FV32 cantilevered tapered membrane\n\nTrapezoid 10 m long, 5 m to 1 m high, clamped at x = 0, "
          "plane stress (E = 200 GPa, ν = 0.3, ρ = 8000 kg/m³). Targets: the first six natural frequencies.\n\n"
          f"Criterion: {r['criterion']}. Result: **{status(r)}** ({r['runtime_s']:.0f} s).\n")
        w(fv32_table(r) + "\n")
        w(fig(r, "FV32") + "\n")
    w("**Patch recovery and direct averaging.** Neither is better everywhere. Patch recovery is much more "
      "accurate on linear triangles and tetrahedra, on tri6 and in LE11; the direct average is closer on coarse "
      "quad8 and hex20 meshes and for tet10 in LE10. Both converge to the target on fine meshes. AdaptOSOP keeps "
      "patch recovery as the reported nodal stress and the benchmarks record both.\n")

    # ------------------------------------------------------------------ cross-code
    w("## 2. Comparison with other codes\n")
    w("Only where no analytical or NAFEMS reference exists.\n")
    if "xcode_top88" in R:
        w("### 2.1 Topology optimization: top88 and top3d\n")
        w("The published reference codes of Andreassen et al. (2011, `top88.m`, half MBB beam) and Liu & Tovar "
          "(2014, `top3d.m`, 3D cantilever) were run unmodified in GNU Octave; their iteration histories and final "
          "densities are stored in `adaptosop/benchmarks/data/topopt_reference.json`. AdaptOSOP solves the same "
          "problems (same mesh, loads, penalization, filter and stopping rule) once with the bisection of the OC "
          "update of the reference codes (`oc_bisection='top88'`) and once with its own finer bisection.\n")
        w("| Case | Reference: iterations, compliance | AdaptOSOP, top88 bisection: iterations, identical iterations, "
          "compliance difference, largest density difference | AdaptOSOP, own bisection: iterations, compliance "
          "difference |\n|---|---|---|---|")
        rows = list(R["xcode_top88"]["metrics"]["cases"].items())
        if "xcode_top3d" in R:
            m = R["xcode_top3d"]["metrics"]
            rows.append((m["case"], {"reference_call": m["reference_call"], "top88_bisection": m["top88_bisection"],
                                     "default_bisection": m["default_bisection"]}))
        for nm, c in rows:
            e, f = c["top88_bisection"], c["default_bisection"]
            md = e.get("max_density_diff")
            w(f"| `{c['reference_call']}` | {e['iterations_reference']}, {e['compliance_reference']:.6g} | "
              f"{e['iterations']}, {e['identical_iterations']}, {sci(abs(e['compliance_rel_diff']))}, "
              f"{sci(md) if md is not None else '–'} | {f['iterations']}, {f['compliance_rel_diff']:+.1e} |")
        w("")
        w("Identical iterations: relative compliance difference below 1e-6 in every iteration up to that one. "
          "In 2D every iteration is identical to round-off (about 1e-11) and the final densities agree within "
          "1e-8. In 3D the first iterations are identical; later, round-off differences of the two linear "
          "solvers grow through the OC bisection, and the designs drift apart while the final compliances stay "
          "within a fraction of a percent.\n")
        w("**Finding.** This comparison found an error in AdaptOSOP's filter: the weight of an element in its own "
          "filtered value was counted twice (2 rmin instead of rmin), because SciPy returns the zero-distance "
          "pairs that the code then added again. Before the fix, AdaptOSOP's compliance on the 60 × 20 density-"
          "filter case was 3.6% below top88 with a visibly different design; it is fixed in 0.24.1.\n")
        w(fig(R["xcode_top88"], "top88") + "\n")
        if "xcode_top3d" in R:
            w(fig(R["xcode_top3d"], "top3d") + "\n")
    w("### 2.2 CalculiX on the same mesh\n")
    w("The same mesh, loads and constraints are solved by AdaptOSOP and by CalculiX (ccx "
      f"{R.get('xcode_calculix_physics', {}).get('metrics', {}).get('ccx_version', '')}). CalculiX prints "
      "seven significant digits, which limits the agreement that can be seen to about 1e-6.\n")
    if "fem_crosscheck_calculix" in R:
        w("**Static analysis of the bracket** (`fem_crosscheck_calculix`): largest nodal displacement difference, "
          "relative to the largest displacement.\n")
        w("| Case | DOF | Difference |\n|---|---|---|")
        for k, v in R["fem_crosscheck_calculix"]["metrics"].items():
            w(f"| {k} | {v.get('n_dofs', '–')} | {sci(v['rel_max_diff'])} |")
        w("\n2D elements are expanded into 3D bricks and wedges by CalculiX, so their difference is that of two "
          "different models.\n")
    if "xcode_calculix_export" in R:
        r = R["xcode_calculix_export"]
        w("**Exported designs re-analysed** (`xcode_calculix_export`): the STEP and STL files written by "
          "`export_design`, meshed again with quadratic tetrahedra; differences relative to the largest value.\n")
        w("| Design file | DOF | Displacement | Compliance | von Mises at the integration points | "
          "Max von Mises (AdaptOSOP / CalculiX) | Time AdaptOSOP / CalculiX (s) |\n|---|---|---|---|---|---|---|")
        for k, v in r["metrics"]["cases"].items():
            if "skipped" in v:
                w(f"| {k} | – | {v['skipped']} | | | | |")
                continue
            w(f"| {k} | {v['dofs']} | {sci(v['displacement_rel_diff'])} | {sci(abs(v['compliance_rel_diff']))} | "
              f"{sci(v['von_mises_rel_diff'])} | {v['max_von_mises_adaptosop']:.4g} / {v['max_von_mises_ccx']:.4g} | "
              f"{v['time_adaptosop_s']} / {v['time_ccx_s']} |")
        w(f"\nCriterion: {r['criterion']}. Result: **{status(r)}**.\n")
    if "xcode_calculix_physics" in R:
        r = R["xcode_calculix_physics"]
        w("**Natural frequencies, buckling and heat conduction** (`xcode_calculix_physics`): square steel column "
          "(10 × 10 × 200 mm, hex20) and the 3D bracket (tet10). Heat: fixed temperatures, a surface heat flux and "
          "convection on a face (CalculiX `*DFLUX` and `*FILM` on element faces).\n")
        w("| Analysis | Element | DOF | AdaptOSOP | CalculiX | Largest relative difference |\n|---|---|---|---|---|---|")
        for k, v in r["metrics"].items():
            if not isinstance(v, dict):
                continue
            if k.startswith("modal"):
                a, c = v["frequencies_adaptosop"], v["frequencies_ccx"]
                w(f"| frequencies (Hz) | {v['etype']} | {v['dofs']} | {', '.join(f'{x:.6g}' for x in a)} | "
                  f"{', '.join(f'{x:.6g}' for x in c)} | {sci(v['max_rel_diff'])} |")
            elif k.startswith("buckling"):
                a, c = v["load_factors_adaptosop"], v["load_factors_ccx"]
                w(f"| buckling load factors | {v['etype']} | {v['dofs']} | {', '.join(f'{x:.6g}' for x in a)} | "
                  f"{', '.join(f'{x:.6g}' for x in c)} | {sci(v['max_rel_diff'])} |")
            else:
                w(f"| steady temperature (max) | {v['etype']} | {v['nodes']} | {v['T_max_adaptosop']:.6g} | "
                  f"{v['T_max_ccx']:.6g} | {sci(v['max_rel_diff'])} of the range |")
        w(f"\nCriterion: {r['criterion']}. Result: **{status(r)}**.\n")

    # ------------------------------------------------------------------ all benchmarks
    w("## 3. All benchmarks\n")
    w("Analytical solutions, published results and the checks above, with the criterion and the result of this "
      "run. Details and figures: [Benchmark Hub](benchmarks.md) and [technical report](TECHNICAL_REPORT.md).\n")
    w("| Group | Benchmark | What is checked | Criterion | Result | Time (s) | Peak memory (GB) |\n"
      "|---|---|---|---|---|---|---|")
    mem = resources.get("peak_rss_gb", {})
    for name, r in sorted(R.items(), key=lambda kv: (kv[1]["group"], kv[0])):
        desc = r["description"].replace("|", "/")
        crit = r["criterion"].replace("|", "/")
        m = mem.get(name)
        w(f"| {r['group']} | `{name}` | {desc} | {crit} | {status(r)} | {r['runtime_s']:.1f} | "
          f"{'–' if m is None else f'{m:.1f}'} |")
    w("\nPeak memory: largest resident memory of the benchmark process and its child processes (Gmsh, CalculiX, "
      "MPI ranks), sampled every 2 s, each benchmark in a fresh process (`adaptosop bench run NAME`); – : the run "
      "took less than the sampling interval, or ran in another environment (`opt_mfem`).\n")

    # ------------------------------------------------------------------ regression set
    w("## 4. Regression tests per feature\n")
    w("The test suite (`pytest`, run by CI on every push with the quick level of every benchmark) checks each "
      "feature against stored or exact results; the slow tests (`-m slow`) and the quick Benchmark Hub run in a "
      "separate CI job.\n")
    w("| Feature | Test files (test functions) | Benchmarks |\n|---|---|---|")
    for feat, tests, bench in FEATURES:
        t = ", ".join(f"`{f}` ({n_tests(f)})" for f in tests)
        b = ", ".join(f"`{x}`" for x in bench) or "–"
        w(f"| {feat} | {t} | {b} |")
    w("")

    # ------------------------------------------------------------------ findings, limitations
    w("## 5. Findings and limitations\n")
    w(f"- **Filter error found and fixed** (0.24.1): see 2.1. Designs and compliances of SIMP, BESO and the "
      "gradient-based optimizers change slightly against earlier versions; the stored benchmark results are those "
      "of this run.\n"
      f"- **Gradient checks at the noise level** ([#18]({ISSUE}18), fixed in 0.24.1): central differences with a "
      "single step of 1e-6 gave about 1e-4 relative error on p-norm stress functions from round-off alone. Each "
      "derivative is now compared at the steps 1e-6 and 1e-5 and the smaller error counts.\n"
      "- **Maximum fundamental frequency** (`opt_frequency_beam`): on coarse meshes (up to 64 elements along the "
      "beam) the optimizer cuts the clamped–clamped beam in the middle into two clamped stubs, whose fundamental "
      "frequency is higher. That design is admissible for the formulation but is not a beam; the benchmark now "
      "requires every cross-section to keep material and uses 80 elements.\n"
      "- **Point stresses on coarse meshes** (NAFEMS LE10): with hex8 and tet4 the stress at D is within 3% and "
      "9% on the finest meshes only; use quadratic elements for stresses.\n"
      "- **top3d**: identical for the first iterations only; round-off growth through the OC bisection (2.1).\n"
      "- **Exported designs**: a coarse design may fall apart into several parts after thresholding (the quick 3D "
      "cantilever of `cad_export_reanalysis`), and its re-analysis is singular; such cases are reported, not "
      "solved. The smooth STEP of the 3D cantilever takes several minutes to build and check. The volume mesh of an "
      "STL keeps the surface triangles, so a finely subdivided STL gives large models (see the export guide).\n"
      f"- **Gmsh 5**: B-spline faces trimmed by 3D curves are rejected; AdaptOSOP trims them in the parameter plane "
      f"(0.24.0). The STEP file of [#20]({ISSUE}20) meshes with Gmsh 4.15 and 5.0.\n"
      "- **Optional components**: PyMFEM brings its own MPI (MPICH), which conflicts with petsc4py built with Open "
      "MPI; `opt_mfem` was run in a separate environment with PyMFEM, at the same commit. Without an optional "
      "component its benchmarks are skipped (IPOPT, MFEM, CalculiX).\n"
      "- **Performance**: run times are those of one process at a time on the machine above, with the benchmarks one after "
      "the other; they are not tuned and include figure output. PARDISO, when installed, is the direct solver.\n")
    with open(os.path.join(DOCS, "verification.md"), "w") as f:
        f.write("\n".join(L) + "\n")
    print("wrote docs/verification.md:", len(R), "benchmarks")


if __name__ == "__main__":
    main()
