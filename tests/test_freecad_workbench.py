# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""FreeCAD workbench: project files from a study (no FreeCAD needed), face selection by points,
installation; and, when FreeCADCmd is available, a study run inside FreeCAD."""
import json
import os
import shutil
import subprocess
import sys

import pytest

from adaptosop import mesh as M
from adaptosop.freecad_workbench import WORKBENCH, install, mod_dirs
from adaptosop.workflow import run_project, validate_project

sys.path.insert(0, WORKBENCH)
from adaptosop_fc.project import build_project, check_study, safe_name, summary  # noqa: E402


def _study(step):
    return {"name": "Beam 1", "step": step, "material": {"E": 1000.0, "nu": 0.3},
            "mesh": {"h": 0.25}, "problem": "compliance", "volfrac": 0.4, "max_iter": 15, "adaptive": False,
            "supports": [{"name": "Fixed end", "points": [[0.0, 0.5, 0.5]], "components": [0, 1, 2]}],
            "loads": [{"name": "Tip load", "points": [[3.0, 0.5, 0.5]], "type": "force",
                       "vector": [0, 0, -2.0], "area": 1.0}]}


def test_project_from_study():
    p = build_project(_study("part.step"))
    assert p["geometry"] == {"type": "cad_file", "path": "part.step", "groups": {
        "Fixed_end": {"points": [[0.0, 0.5, 0.5]]}, "Tip_load": {"points": [[3.0, 0.5, 0.5]]}}}
    assert p["loads"] == [{"type": "traction", "set": "Tip_load", "vector": [0.0, 0.0, -2.0]}]
    assert p["optimization"]["rmin"] == 0.5 and p["optimization"]["volfrac"] == 0.4
    s = _study("part.step")
    s.update(problem="volume_stress", stress_limit=50.0)
    o = build_project(s)["optimization"]
    assert o["objective"] == "volume" and o["method"] == "mma" and o["constraints"] == [{"type": "stress", "limit": 50.0}]
    s.update(problem="compliance_stress")
    assert [c["type"] for c in build_project(s)["optimization"]["constraints"]] == ["volume", "stress"]
    assert safe_name("1 load", {"s_1_load"}) == "s_1_load_2"


def test_study_checks():
    s = _study("p.step")
    s["supports"], s["loads"][0]["vector"] = [], [0, 0, 0]
    msg = check_study(s)
    assert any("support" in m for m in msg) and any("zero force" in m for m in msg)
    with pytest.raises(ValueError):
        build_project(s)


def test_point_groups_select_faces(tmp_path):
    """Faces picked by a point on them, independent of the face numbering of the STEP file."""
    from adaptosop.geometry import export_step
    step = str(tmp_path / "beam.step")
    export_step({"type": "box", "L": 3.0, "W": 1.0, "H": 1.0}, step)
    spec = {"type": "cad_file", "path": step,
            "groups": {"end": {"points": [[0, 0.5, 0.5]]}, "two": {"points": [[3, 0.2, 0.7], [1.5, 0.3, 1.0]]}}}
    m = M.generate(spec, h=0.25)
    X = m.nodes
    assert set(X[m.node_sets["end"]][:, 0]) == {0.0}
    xs = X[m.node_sets["two"]]
    assert all(abs(x - 3) < 1e-9 or abs(z - 1) < 1e-9 for x, _, z in xs)
    with pytest.raises(ValueError, match="no boundary entity"):
        M.generate({**spec, "groups": {"off": {"points": [[5, 5, 5]]}}}, h=0.5)


def test_study_project_runs(tmp_path):
    from adaptosop.geometry import export_step
    export_step({"type": "box", "L": 3.0, "W": 1.0, "H": 1.0}, str(tmp_path / "part.step"))
    p = build_project(_study("part.step"))
    cwd = os.getcwd()
    try:                                   # the workbench runs AdaptOSOP in the study folder
        os.chdir(tmp_path)
        assert validate_project(p)["valid"]
        res = run_project(p, str(tmp_path / "result"), verbose=False)
    finally:
        os.chdir(cwd)
    lines = summary(json.loads((tmp_path / "result" / "results.json").read_text()))
    assert res["results"]["compliance"] > 0 and any(s.startswith("compliance") for s in lines)


def test_install_links_workbench(tmp_path):
    base = tmp_path / "FreeCAD"
    (base / "v1-1").mkdir(parents=True)
    assert mod_dirs(str(base)) == [str(base / "Mod"), str(base / "v1-1" / "Mod")]
    done = install(str(tmp_path / "Mod"), copy=True)
    assert os.path.isfile(os.path.join(done[0], "InitGui.py"))
    assert os.path.isfile(os.path.join(done[0], "Resources", "icons", "adaptosop.svg"))


FREECADCMD = os.environ.get("ADAPTOSOP_FREECADCMD") or shutil.which("freecadcmd") or shutil.which("FreeCADCmd")


@pytest.mark.slow
@pytest.mark.skipif(FREECADCMD is None, reason="FreeCAD (freecadcmd) is not installed")
def test_run_inside_freecad(tmp_path):
    script = tmp_path / "t.py"
    script.write_text(f"""
import sys, os, json
sys.path.insert(0, {WORKBENCH!r})
import FreeCAD as App, Part
from adaptosop_fc import objects, runner
doc = App.newDocument("T")
part = doc.addObject("Part::Feature", "Block"); part.Shape = Part.makeBox(120, 40, 20); doc.recompute()
f0 = [f"Face{{i+1}}" for i, f in enumerate(part.Shape.Faces) if abs(f.BoundBox.XMax) < 1e-6][0]
f1 = [f"Face{{i+1}}" for i, f in enumerate(part.Shape.Faces) if abs(f.BoundBox.XMin - 120) < 1e-6][0]
st = objects.make_study(part); st.MeshSize = 8; st.MaxIterations = 15; st.AdaptiveMesh = False
st.WorkingDirectory = {str(tmp_path / "run")!r}
objects.make_support(st, [(part, (f0,))]); objects.make_load(st, [(part, (f1,))]); doc.recompute()
os.environ["ADAPTOSOP_COMMAND"] = {sys.executable + " -m adaptosop"!r}
lines = runner.run_blocking(st, timeout=600)
from adaptosop_fc import results
v = results.views(st.Results)
out = {{"lines": lines, "status": st.Status, "design": st.Design.Shape.Volume,
        "views": sorted(v), "threshold": [v["Design"].Scalars, v["Design"].Value],
        "warp": [v["Deformed"].Vector, v["Deformed"].Factor], "plane_x": doc.getObject("SectionPlane").PlaneOrigin.x}}
results.load(st, {str(tmp_path / "run" / "result")!r})          # a second load replaces the pipeline
out["pipelines"] = len([o for o in doc.Objects if o.TypeId == "Fem::FemPostPipeline"])
json.dump(out, open({str(tmp_path / "out.json")!r}, "w"))
""")
    subprocess.run([FREECADCMD, str(script)], capture_output=True, text=True, timeout=900)
    out = json.loads((tmp_path / "out.json").read_text())
    assert out["status"] == "finished" and out["design"] > 0
    # issue #12: the results pipeline with the design, deformed shape, section and line views
    assert {"Design", "Deformed", "Section", "Line"} <= set(out["views"])
    assert out["threshold"] == ["density_nodal", 0.5] and out["warp"][0] == "displacement"
    assert 0 < out["warp"][1] and out["plane_x"] == 60.0 and out["pipelines"] == 1
    assert any(s.startswith("max. von Mises stress of the design") for s in out["lines"])
    assert any(s.startswith("largest displacement") for s in out["lines"])


def test_command_setting_with_windows_paths(tmp_path):
    """Issue #9: a Windows path in the command setting keeps its backslashes."""
    import importlib.util
    from pathlib import Path

    import adaptosop.freecad_workbench as fw
    spec = importlib.util.spec_from_file_location(
        "adaptosop_fc_command", Path(fw.WORKBENCH) / "adaptosop_fc" / "command.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    split = mod.split_command
    win = r"C:\Users\me\AppData\Local\Programs\Python\Python312\Scripts\adaptosop.exe"
    assert split(win, windows=True) == [win]
    assert split('"' + win + '"', windows=True) == [win]
    assert split(r'"C:\Program Files\Python312\python.exe" -m adaptosop', windows=True) == \
        [r"C:\Program Files\Python312\python.exe", "-m", "adaptosop"]
    assert split("python3 -m adaptosop", windows=False) == ["python3", "-m", "adaptosop"]
    exe = tmp_path / "my tools" / "adaptosop"
    exe.parent.mkdir()
    exe.write_text("")
    assert split(str(exe), windows=False) == [str(exe)]       # an existing file with a space
