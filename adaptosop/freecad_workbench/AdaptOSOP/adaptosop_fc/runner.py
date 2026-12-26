# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Run an AdaptOSOP study: export the part, write project.json, run ``adaptosop run``, import the design.

AdaptOSOP runs as a separate program (its own Python and packages, independent of FreeCAD's); the
command is found in this order: the preference ``Mod/AdaptOSOP/Command`` (e.g.
``/home/me/venv/bin/adaptosop`` or ``python3 -m adaptosop``), the environment variable ``ADAPTOSOP_COMMAND``,
``adaptosop`` on the PATH.
"""
import json
import os
import shutil
import tempfile

import FreeCAD as App

from . import objects, results
from .command import split_command
from .project import build_project, check_study, summary

PARAMS = "User parameter:BaseApp/Preferences/Mod/AdaptOSOP"
OLD_PARAMS = "User parameter:BaseApp/Preferences/Mod/OSOP"


def adaptosop_command():
    """The command that starts AdaptOSOP, as a list, or None."""
    # the preference and variable of the name before 0.22.0 (OSOP) are still read
    cmd = (App.ParamGet(PARAMS).GetString("Command", "") or App.ParamGet(OLD_PARAMS).GetString("Command", "")
           or os.environ.get("ADAPTOSOP_COMMAND", "") or os.environ.get("OSOP_COMMAND", ""))
    if cmd:
        return split_command(cmd)
    exe = shutil.which("adaptosop")
    return [exe] if exe else None


def set_adaptosop_command(cmd: str):
    App.ParamGet(PARAMS).SetString("Command", cmd)


def face_point(face):
    """A point on the face (inside its trimmed region), for AdaptOSOP's point selector."""
    verts, tris = face.tessellate(max(face.BoundBox.DiagonalLength / 50.0, 1e-6))
    best, area = None, -1.0
    for t in tris:
        a, b, c = (verts[i] for i in t)
        ar = (b - a).cross(c - a).Length
        if ar > area:
            best, area = (a + b + c) * (1.0 / 3.0), ar
    if best is None:
        return face.CenterOfMass
    try:
        u, v = face.Surface.parameter(best)
        q = face.Surface.value(u, v)
        if face.isInside(q, 1e-6 * max(face.BoundBox.DiagonalLength, 1.0), True):
            return q
    except Exception:          # noqa: BLE001 - keep the tessellation point
        pass
    return best


def _faces(obj):
    """Faces referenced by a support or load: [(Part.Face, name)]."""
    out = []
    for link, subs in obj.References:
        for s in subs:
            if s.startswith("Face"):
                out.append((link.Shape.getElement(s), f"{link.Label}.{s}"))
    return out


def study_dict(study, step_name="part.step") -> dict:
    """The plain study dict of :mod:`project` from the document objects."""
    sup, lds = [], []
    for o in study.Group:
        k = objects.kind(o)
        if k == objects.Support.TYPE:
            comps = [i for i, f in enumerate((o.FixX, o.FixY, o.FixZ)) if f]
            sup.append({"name": o.Label, "points": [list(face_point(f)) for f, _ in _faces(o)],
                        "components": comps})
        elif k == objects.Load.TYPE:
            fs = _faces(o)
            d = {"name": o.Label, "points": [list(face_point(f)) for f, _ in fs]}
            if o.LoadType == "Force":
                d.update(type="force", vector=[o.Force.x, o.Force.y, o.Force.z], area=sum(f.Area for f, _ in fs))
            else:
                d.update(type="pressure", value=o.Pressure)
            lds.append(d)
    return {
        "name": study.Label, "step": step_name,
        "material": {"E": study.YoungsModulus, "nu": study.PoissonRatio,
                     **({"rho": study.Density} if study.Density > 0 else {})},
        "mesh": {"h": float(study.MeshSize)},
        "problem": study.Problem, "volfrac": study.VolumeFraction, "stress_limit": study.StressLimit,
        "rmin": float(study.FilterRadius) or None, "method": study.Method,
        "max_iter": study.MaxIterations, "adaptive": study.AdaptiveMesh, "export": True,
        "very_smooth": bool(getattr(study, "VerySmooth", False)),
        "supports": sup, "loads": lds,
    }


def check(study) -> list:
    """Plain-language problems that prevent a run (empty: ready)."""
    msg = []
    if study.Part is None or not getattr(study.Part, "Shape", None) or not study.Part.Shape.Solids:
        msg.append("The study needs a solid part (select a solid, then 'New study').")
        return msg
    return msg + check_study(study_dict(study))


def run_directory(study) -> str:
    d = study.WorkingDirectory
    if not d:
        doc = study.Document.FileName
        base = os.path.dirname(doc) if doc else tempfile.gettempdir()
        d = os.path.join(base, f"adaptosop_{study.Document.Name}_{study.Name}")
    os.makedirs(d, exist_ok=True)
    return d


def prepare(study) -> tuple:
    """Write part.step and project.json; returns (folder, project path, result folder)."""
    errors = check(study)
    if errors:
        raise ValueError("\n".join(errors))
    d = run_directory(study)
    study.Part.Shape.exportStep(os.path.join(d, "part.step"))
    project = build_project(study_dict(study))
    path = os.path.join(d, "project.json")
    with open(path, "w") as f:
        json.dump(project, f, indent=2)
    return d, path, os.path.join(d, "result")


def clean_env() -> dict:
    """The environment for AdaptOSOP: without FreeCAD's Python and library paths, which would make
    another Python load FreeCAD's modules (AppImage, conda and bundled builds set them)."""
    env = dict(os.environ)
    for k in ("PYTHONHOME", "PYTHONPATH", "LD_LIBRARY_PATH", "QT_PLUGIN_PATH", "PYTHONNOUSERSITE"):
        env.pop(k, None)
    return env


def command_line(project_path, result_dir):
    cmd = adaptosop_command()
    if not cmd:
        raise RuntimeError("AdaptOSOP was not found. Install it (pip install adaptosop) and set its command in "
                           "AdaptOSOP > Settings, e.g. /path/to/venv/bin/adaptosop")
    return cmd + ["run", project_path, "-o", result_dir]


def finish(study, result_dir) -> list:
    """Read the results of a finished run into the study and import the design."""
    path = os.path.join(result_dir, "results.json")
    if not os.path.exists(path):
        study.Status = "failed (no results.json)"
        return []
    with open(path) as f:
        res = json.load(f)
    lines = summary(res)
    study.Summary = lines
    study.Status = "finished"
    step = os.path.join(result_dir, "design.step")
    smooth = os.path.join(result_dir, "design_smooth.step")
    if getattr(study, "VerySmooth", False) and os.path.exists(smooth):
        step = smooth                     # the very smooth design asked for in the study
    if study.ImportDesign and os.path.exists(step):
        import_design(study, step)
    lines += results.summary_lines(result_dir)
    if getattr(study, "ImportResults", False):
        try:
            if results.load(study, result_dir) is not None:
                lines.append("results: open the study's results pipeline, or use the AdaptOSOP result views")
        except Exception as e:                    # noqa: BLE001 - the design is there; say why there are no views
            lines.append(str(e))
    html = os.path.join(result_dir, "results.html")
    if os.path.exists(html):
        lines.append(f"interactive results in a browser: {html}")
    study.Summary = lines
    return lines


def advanced_view(result_dir):
    """Start 'adaptosop view <result_dir>' (the PyVista viewer) as a separate process."""
    import subprocess
    cmd = adaptosop_command()
    if not cmd:
        raise RuntimeError("AdaptOSOP was not found: set its command in AdaptOSOP > Settings.")
    return subprocess.Popen(cmd + ["view", result_dir], env=clean_env(), cwd=result_dir)


def import_design(study, step):
    import Part
    doc = study.Document
    shape = Part.read(step)
    old = study.Design
    obj = old if old is not None else doc.addObject("Part::Feature", "AdaptOSOP_Design")
    obj.Shape = shape
    obj.Label = f"{study.Label} design"
    study.Design = obj
    if App.GuiUp:
        obj.ViewObject.ShapeColor = (0.25, 0.55, 0.85)
        if study.Part is not None:
            study.Part.ViewObject.Transparency = 80
    doc.recompute()
    return obj


def run_blocking(study, timeout=None) -> list:
    """Run in the foreground (macros, FreeCADCmd); returns the summary lines."""
    import subprocess
    _, project, result = prepare(study)
    study.Status = "running"
    r = subprocess.run(command_line(project, result), capture_output=True, text=True, timeout=timeout,
                       env=clean_env(), cwd=os.path.dirname(project))
    with open(os.path.join(os.path.dirname(project), "adaptosop.log"), "w") as f:
        f.write(r.stdout + r.stderr)
    if r.returncode != 0 and not os.path.exists(os.path.join(result, "results.json")):
        study.Status = f"failed (exit code {r.returncode})"
        raise RuntimeError((r.stderr or r.stdout).strip().splitlines()[-1:] or ["AdaptOSOP failed"])
    return finish(study, result)
