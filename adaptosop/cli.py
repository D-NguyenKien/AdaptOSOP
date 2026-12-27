# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Command line interface:  adaptosop <command> ...

  adaptosop run PROJECT.json [-o OUTDIR]        run an integrated CAD-Mesh-FEM-Optimisation project
  adaptosop mesh SPEC.json -s H [-o mesh.vtu]   mesh a geometry spec and print statistics
  adaptosop cad SPEC.json -o part.step          export a parametric geometry to STEP
  adaptosop bench list                          list benchmarks of the Benchmark Hub
  adaptosop bench run [NAMES...] [--level full|quick] [--group G] [-o DIR]   run benchmarks (JSON + figures)
  adaptosop freecad install [--mod-dir DIR] [--copy]  install the FreeCAD workbench
  adaptosop validate PROJECT.json               check a project without solving it
  adaptosop mcp                                 start the MCP server (stdio) for AI agents
  adaptosop about                               author and copyright notice
"""
from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np


def _json_or_file(s: str) -> dict:
    return json.load(open(s)) if os.path.exists(s) else json.loads(s)


def cmd_run(a):
    from .workflow import load_project, run_project
    p = load_project(a.project)
    if getattr(a, "adaptive", None) is not None and (p.get("optimization") or {}).get("type") == "topology":
        o = p["optimization"]
        if a.adaptive is False:
            o["adaptive"] = False
        elif not isinstance(o.get("adaptive"), dict):
            o["adaptive"] = True
    if getattr(a, "very_smooth", None) is not None:
        o = p.get("optimization") or {}
        if o.get("type") == "topology":
            ex = o.get("export")
            ex = dict(ex) if isinstance(ex, dict) else {}
            ex["very_smooth"] = True if a.very_smooth == "default" else float(a.very_smooth)
            o["export"] = ex
    out = a.output or os.path.join("results", p["name"])
    from .workflow import RunError
    try:
        s = run_project(p, out, verbose=not a.quiet)
    except RunError as exc:
        print(f"\nAdaptOSOP could not complete the run.\n{exc}", file=sys.stderr)
        sys.exit(2)
    r = s["results"]
    for w in (r.get("preflight") or {}).get("warnings", []):
        print(f"warning: {w}")
    if len(r.get("attempts", [])) > 1:
        for i, at in enumerate(r["attempts"], 1):
            print(f"attempt {i} ({at['label']}): {at['outcome']}")
        print(f"returned: attempt {r['returned_attempt']}")
    if r.get("diagnosis"):
        print(f"{r['diagnosis']['message']}\nWhat to do: {r['diagnosis']['advice']}")
    ad = s["results"].get("adaptive_mesh")
    if ad:
        print(f"adaptive mesh: {'ON' if ad['used'] else 'OFF'} - {ad['reason']}")
    from .io import NumpyEncoder
    short = {k: v for k, v in s["results"].items() if not isinstance(v, (list, dict, np.ndarray))}
    print(json.dumps(short, indent=2, cls=NumpyEncoder))
    note = iteration_limit_note(r, ad)
    if note:
        print(note)
    print(f"results written to {out}/")
    if _ask_very_smooth(a, r):
        from .workflow import export_result_very_smooth
        try:
            sm = export_result_very_smooth(out)
            for f in sm["files"].values():
                print(f"written {os.path.join(out, f)}")
        except Exception as exc:                     # noqa: BLE001 - the run itself succeeded
            print(f"the very smooth export failed: {exc}", file=sys.stderr)


def _ask_very_smooth(a, r: dict) -> bool:
    """After a topology run with design files, in a terminal: ask whether to write the very
    smooth design (design_smooth.step / .stl) as well. Not asked with --quiet or --no-ask, when
    not in a terminal, or when the run wrote it already."""
    ex = r.get("export")
    if not ex or ex.get("dim") not in (2, 3) or r.get("export_smooth") or a.quiet or getattr(a, "no_ask", False):
        return False
    if not (sys.stdin.isatty() and sys.stdout.isatty()):
        return False
    try:
        ans = input("Also write a very smooth design (design_smooth.step / .stl) for 3D printing or "
                    "assembly CAD? It takes " + ("a few seconds" if ex.get("dim") == 2 else "a few minutes")
                    + ". [y/N] ")
    except EOFError:
        return False
    return ans.strip().lower() in ("y", "yes")


def iteration_limit_note(r: dict, ad: dict | None = None) -> str:
    """Plain-language note when an optimization ended at its iteration limit (``converged``
    false without a diagnosis): not an error, the design is usable."""
    if r.get("converged") is not False or r.get("diagnosis") or not r.get("iterations"):
        return ""
    if r.get("stop_reason") not in (None, "max_iter"):
        return ""
    hist = r.get("history") or []
    last = hist[-1] if hist and isinstance(hist[-1], dict) else {}
    ch = last.get("change")
    key = "optimization.adaptive.final_iters" if (ad or {}).get("used") else "optimization.max_iter"
    n = r.get("iterations_final_cycle", r["iterations"])
    where = " on the final mesh" if "iterations_final_cycle" in r else ""
    return (f"note: the optimizer stopped at its iteration limit ({n} iterations{where})"
            + (f" while the design still changed by up to {ch:.3g} per iteration" if isinstance(ch, float) else "")
            + ', hence "converged": false. This is not an error: the design is complete and saved. '
            f"For a more settled design, raise {key}.")


def cmd_mesh(a):
    from . import io
    from . import mesh as M
    spec = _json_or_file(a.spec)
    m = M.generate(spec, h=a.size, quad=a.quad, order=a.order)
    print(json.dumps(m.summary(), indent=2))
    if a.output:
        if a.output.endswith(".vtu"):
            io.write_vtu(a.output, m, cell_data={"quality_area": m.measures()})
        else:
            from . import viz
            viz.save(viz.plot_mesh(m), a.output)
        print(f"written {a.output}")


def cmd_validate(a):
    from .workflow import load_project, validate_project
    p = load_project(a.project)
    res = validate_project(p)
    if a.preflight and res["valid"] and (p.get("optimization") or {}).get("type") == "topology":
        from .preflight import preflight
        res["preflight"] = preflight(p)
    print(json.dumps(res, indent=2, default=str))
    if not res["valid"]:
        sys.exit(1)


def cmd_mcp(a):
    try:
        from .mcp_server import main as mcp_main
    except ImportError:
        sys.exit("the MCP server needs the 'mcp' package: pip install 'adaptosop[mcp]'")
    mcp_main()


def cmd_cad(a):
    from .geometry import export_step
    export_step(_json_or_file(a.spec), a.output)
    print(f"written {a.output}")


def cmd_export(a):
    """Export the density design of a finished topology run (results.vtu) as STEP / STL."""
    from .export import ExportOptions, export_design
    from .io import read_vtu
    src = a.source
    vtu = os.path.join(src, "results.vtu") if os.path.isdir(src) else src
    if not os.path.exists(vtu):
        sys.exit(f"no results.vtu in {src}")
    mesh, _, cells = read_vtu(vtu)
    if "density" not in cells:
        sys.exit(f"{vtu} has no 'density' cell field (not a topology optimization result)")
    thickness = a.thickness
    pj = os.path.join(os.path.dirname(vtu), "project.json")
    if thickness is None and os.path.exists(pj):
        thickness = float(json.load(open(pj)).get("material", {}).get("thickness", 1.0))
    if a.very_smooth is not None:
        from .workflow import export_result_very_smooth
        radius = None if a.very_smooth == "default" else float(a.very_smooth)
        try:
            s = export_result_very_smooth(src, radius, formats=tuple(a.formats), output=a.output)
        except (FileNotFoundError, ValueError) as exc:
            sys.exit(str(exc))
        base = a.output or os.path.join(os.path.dirname(os.path.abspath(vtu)), "design")
        for f in s["files"].values():
            print(f"written {os.path.join(os.path.dirname(base) or '.', f)}")
        sm = s.get("smoothing") or {}
        print(f"very smooth design: volume fraction {s['volume_fraction']:.4f} (design "
              f"{s['design_volume_fraction']:.4f}), {s['n_parts']} part(s), blending radius "
              f"{sm.get('radius', radius)} element sizes")
        return
    iso = a.iso if a.iso == "volume" else float(a.iso)
    opts = ExportOptions(iso=iso, smooth=a.smooth, min_part=a.min_part, formats=tuple(a.formats),
                         step_surfaces="faceted" if a.faceted else "smooth")
    base = a.output or os.path.join(os.path.dirname(vtu), "design")
    r = export_design(mesh, cells["density"], base, opts, thickness=thickness)
    for k, f in r.files.items():
        print(f"written {f}")
    print(f"volume fraction {r.volume_fraction:.4f} (design {r.design_volume_fraction:.4f}), threshold "
          f"{r.iso:.3f}, {r.n_parts} part(s), {r.n_holes} hole(s), watertight: {r.watertight}")
    if r.dim == 3 and "fallback" in r.step_info:
        print(r.step_info["fallback"])


def cmd_freecad(a):
    """Install the AdaptOSOP workbench into FreeCAD's user Mod folder."""
    from .freecad_workbench import WORKBENCH, install
    if a.action == "path":
        print(WORKBENCH)
        return
    for p in install(a.mod_dir, copy=a.copy or None):
        print(f"installed {p}")
    print("Restart FreeCAD and choose the AdaptOSOP workbench. If FreeCAD does not find the 'adaptosop' command, set it "
          f"in AdaptOSOP > Settings, e.g. {sys.executable} -m adaptosop")


def cmd_bench(a):
    from .benchmarks import load_all
    reg = load_all()
    if a.action == "list":
        for name, b in reg.items():
            print(f"{b.group:10s}  {name:28s} {b.description[:80]}...")
        return
    names = a.names or [n for n, b in reg.items() if not a.group or b.group.lower() in [g.lower() for g in a.group]]
    if not names:
        sys.exit(f"no benchmark in group(s) {', '.join(a.group)}; groups: {', '.join(sorted({b.group for b in reg.values()}))}")
    quick = a.quick or a.level == "quick"
    out = a.output or "benchmark_results"
    os.makedirs(out, exist_ok=True)
    from .io import write_json
    summary = []
    for n in names:
        if n not in reg:
            sys.exit(f"unknown benchmark {n}")
        print(f"running {n} ...", flush=True)
        r = reg[n].run(level="quick" if quick else "full", outdir=out)
        write_json(os.path.join(out, f"{n}.json"), r)
        status = "SKIP" if r.get("skipped") else ("PASS" if r["passed"] else "FAIL")
        summary.append({"name": n, "group": r["group"], "status": status, "runtime_s": r["runtime_s"],
                        "criterion": r["criterion"]})
        print(f"  {status}  ({r['runtime_s']:.1f}s)  {r['criterion']}")
    # merge with an existing summary so partial re-runs keep the other entries
    spath = os.path.join(out, "summary.json")
    prev = {s["name"]: s for s in json.load(open(spath))} if os.path.exists(spath) else {}
    prev.update({s["name"]: s for s in summary})
    write_json(spath, [prev[n] for n in reg if n in prev])
    failed = [s for s in summary if s["status"] == "FAIL"]
    print(f"\n{len(summary) - len(failed)}/{len(summary)} benchmarks passed or skipped; results in {out}/")
    if failed:
        sys.exit(1)


def _distributed_run(argv) -> bool:
    """Whether the command line runs a project with optimization.distributed (checked on every
    rank before the usual rank-0 / worker split)."""
    args = sys.argv[1:] if argv is None else list(argv)
    if len(args) < 2 or args[0] != "run":
        return False
    try:
        from .dist.project import is_distributed
        from .workflow import load_project
        return is_distributed(load_project(args[1]))
    except Exception:  # noqa: BLE001 - let the normal path report a bad file
        return False


def _run_distributed(argv) -> int:
    from .fem import mpi_solver
    args = sys.argv[1:] if argv is None else list(argv)
    ap = argparse.ArgumentParser(prog="adaptosop run")
    ap.add_argument("project")
    ap.add_argument("-o", "--output")
    ap.add_argument("-q", "--quiet", action="store_true")
    ap.add_argument("--adaptive", action="store_true")
    ap.add_argument("--no-adaptive", action="store_true")
    a = ap.parse_args(args[1:])
    from .workflow import load_project, run_project
    p = load_project(a.project)
    out = a.output or os.path.join("results", p["name"])
    rank0 = mpi_solver.mpi_rank() == 0
    try:
        s = run_project(p, out, verbose=not a.quiet and rank0)
    except Exception as exc:  # noqa: BLE001
        if rank0:
            print(f"\nAdaptOSOP could not complete the distributed run: {exc}", file=sys.stderr)
        mpi_solver.comm().Abort(2)
        return 2
    if rank0:
        r = s["results"]
        short = {k: v for k, v in r.items() if not isinstance(v, (list, dict))}
        print(json.dumps(short, indent=2))
        print(f"results written to {out}/")
    return 0


def cmd_view(a):
    from . import viewer
    sec = a.section
    if a.html:
        from .report_html import write_report
        src = a.source if os.path.isdir(a.source) else os.path.dirname(os.path.abspath(a.source))
        print(f"written: {write_report(src)}")
        return
    if a.screenshot:
        out = viewer.screenshot(a.source, a.screenshot, field=a.field, threshold=a.threshold,
                                scale=None if a.scale == "auto" else float(a.scale), section=sec,
                                section_pos=a.section_pos, size=tuple(a.size), transparent=a.transparent,
                                view=a.view)
        print(f"picture written: {out}")
        return
    if a.gif:
        print(f"animation written: {viewer.animate(a.source, a.gif, field=a.field, threshold=a.threshold)}")
        return
    viewer.show(a.source, field=a.field, threshold=a.threshold)


def cmd_examples(a):
    from .examples import copy_examples, examples_dir
    if not a.dest:
        print(examples_dir())
        return
    done = copy_examples(a.dest)
    print(f"{len(done)} files copied to {os.path.abspath(a.dest)}; run one with, e.g.:\n"
          f"  adaptosop run {os.path.join(a.dest, 'bracket_topology_adaptive.json')}")


def main(argv=None):
    np.set_printoptions(precision=4, suppress=True)
    from .fem import mpi_solver
    if mpi_solver.mpi_size() > 1:
        if _distributed_run(argv):
            # a distributed project: every rank runs the optimization on its own part
            return _run_distributed(argv)
        mpi_solver.init()
        if mpi_solver.mpi_rank() > 0:
            # under mpiexec: ranks > 0 only take part in the distributed linear solves of rank 0
            mpi_solver.serve()
            return 0
    from . import __author__, __copyright__, __version__, about
    ap = argparse.ArgumentParser(prog="adaptosop", description="Adaptive Open Structural Optimization Platform",
                                 epilog=f"Author: {__author__}. {__copyright__}. MIT License.")
    ap.add_argument("--version", action="version", version=f"AdaptOSOP {__version__} - {__copyright__} (MIT License)")
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run", help="run a project file")
    r.add_argument("project")
    r.add_argument("-o", "--output")
    r.add_argument("-q", "--quiet", action="store_true")
    ad = r.add_mutually_exclusive_group()
    ad.add_argument("--no-adaptive", dest="adaptive", action="store_false", default=None,
                    help="topology optimization on a uniform mesh (default: adaptive mesh where available)")
    ad.add_argument("--adaptive", dest="adaptive", action="store_true",
                    help="require the adaptive mesh (an error where it is not available)")
    r.add_argument("--very-smooth", nargs="?", const="default", metavar="RADIUS",
                   help="topology: also write design_smooth.step / .stl, the very smooth design for 3D "
                        "printing and assembly CAD (densities blended over RADIUS element sizes, default 2.5; "
                        "2D: the smooth outline of design_smoothed.png, extruded)")
    r.add_argument("--no-ask", action="store_true",
                   help="do not ask about the very smooth design after a topology run")
    r.set_defaults(fn=cmd_run)
    m = sub.add_parser("mesh", help="mesh a geometry spec (JSON file or string)")
    m.add_argument("spec")
    m.add_argument("-s", "--size", type=float, default=1.0)
    m.add_argument("--quad", action="store_true", help="quadrilaterals (2D) or hexahedra (3D)")
    m.add_argument("--order", type=int, default=1, choices=(1, 2), help="element order")
    m.add_argument("-o", "--output", help=".vtu or .png")
    m.set_defaults(fn=cmd_mesh)
    c = sub.add_parser("cad", help="export a parametric geometry to STEP/BREP")
    c.add_argument("spec")
    c.add_argument("-o", "--output", required=True)
    c.set_defaults(fn=cmd_cad)
    b = sub.add_parser("bench", help="Benchmark Hub")
    b.add_argument("action", choices=["list", "run"])
    b.add_argument("names", nargs="*")
    b.add_argument("--quick", action="store_true", help="same as --level quick")
    b.add_argument("--level", choices=["full", "quick"], default="full",
                   help="full: the meshes and criteria of the verification report (default); quick: small meshes")
    b.add_argument("--group", action="append", help="only the benchmarks of this group (FEM, OPT, NAFEMS, "
                   "Cross-code, ...); repeat for several groups")
    b.add_argument("-o", "--output")
    b.set_defaults(fn=cmd_bench)
    e = sub.add_parser("export", help="export a topology design (result folder or results.vtu) to STEP/STL")
    e.add_argument("source", help="result folder of 'adaptosop run' or a results.vtu file")
    e.add_argument("-f", "--formats", nargs="+", default=["step", "stl"], choices=["step", "stl"])
    e.add_argument("--iso", default="volume", help="density threshold (0-1) or 'volume' (default: keep the "
                                                   "design volume)")
    e.add_argument("--smooth", type=int, default=10, help="smoothing passes (default 10)")
    e.add_argument("--min-part", type=float, default=0.01, help="remove pieces smaller than this fraction")
    e.add_argument("--faceted", action="store_true", help="3D: faceted STEP (one planar face per triangle) "
                   "instead of smooth B-spline faces")
    e.add_argument("--thickness", type=float, help="2D: extrusion thickness (default: material thickness)")
    e.add_argument("--very-smooth", nargs="?", const="default", metavar="RADIUS",
                   help="write only the very smooth design <output>_smooth.step / .stl (for 3D printing and "
                        "assembly CAD): densities blended over RADIUS element sizes (default 2.5)")
    e.add_argument("-o", "--output", help="output path without extension (default: <folder>/design)")
    e.set_defaults(fn=cmd_export)
    v = sub.add_parser("validate", help="check a project file without solving it")
    v.add_argument("project")
    v.add_argument("--preflight", action="store_true",
                   help="topology optimization: also run the pre-flight checks (stress limit, singularities, "
                        "time and memory estimate)")
    v.set_defaults(fn=cmd_validate)
    mc = sub.add_parser("mcp", help="start the MCP server (stdio) for AI agents")
    mc.set_defaults(fn=cmd_mcp)
    ab = sub.add_parser("about", help="author and copyright notice")
    ab.set_defaults(fn=lambda _a: about())
    vw = sub.add_parser("view", help="interactive 3D view of the results (PyVista), or a picture / animation")
    vw.add_argument("source", help="result folder of 'adaptosop run' or a .vtu file")
    vw.add_argument("--field", help="field to colour by (default: von Mises stress of the design, if present)")
    vw.add_argument("--threshold", type=float, default=0.5, help="density threshold (default 0.5)")
    vw.add_argument("--scale", default="0", help="deformation scale factor, or 'auto' (pictures only)")
    vw.add_argument("--section", choices=["x", "y", "z"], help="cut the model with a plane normal to this axis")
    vw.add_argument("--section-pos", type=float, default=0.5, help="plane position, fraction of the model size")
    vw.add_argument("--view", default="iso", choices=["iso", "x", "y", "z"])
    vw.add_argument("--screenshot", metavar="PNG", help="write a picture without opening a window")
    vw.add_argument("--size", type=int, nargs=2, default=[1600, 1000], metavar=("W", "H"))
    vw.add_argument("--transparent", action="store_true", help="transparent background (pictures)")
    vw.add_argument("--gif", metavar="GIF", help="write an animation of the deformation")
    vw.add_argument("--html", action="store_true", help="(re)write results.html in the result folder")
    vw.set_defaults(fn=cmd_view)
    ex = sub.add_parser("examples", help="copy the example projects into a folder (or show where they are)")
    ex.add_argument("dest", nargs="?", help="target folder; without it, print the folder of the examples")
    ex.set_defaults(fn=cmd_examples)
    fc = sub.add_parser("freecad", help="install the AdaptOSOP workbench for FreeCAD")
    fc.add_argument("action", choices=["install", "path"])
    fc.add_argument("--mod-dir", help="FreeCAD Mod folder (default: the user Mod folders of FreeCAD)")
    fc.add_argument("--copy", action="store_true", help="copy the files instead of a symbolic link")
    fc.set_defaults(fn=cmd_freecad)
    a = ap.parse_args(argv)
    try:
        a.fn(a)
    except ImportError as exc:
        if not str(exc).startswith("Gmsh"):
            raise
        print(f"\n{exc}", file=sys.stderr)          # missing system libraries of Gmsh: no traceback
        sys.exit(3)


if __name__ == "__main__":
    main()
