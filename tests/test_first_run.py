# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""What a new user sees: missing Gmsh libraries, the iteration limit, about(), the run-time estimate."""
import os
import subprocess
import sys

import adaptosop
from adaptosop.cli import iteration_limit_note

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def test_missing_gmsh_libraries_give_instructions(tmp_path):
    (tmp_path / "gmsh.py").write_text('raise OSError("libGLU.so.1: cannot open shared object file")\n')
    env = {**os.environ, "PYTHONPATH": str(tmp_path) + os.pathsep + ROOT}
    out = subprocess.run([sys.executable, "-m", "adaptosop", "validate",
                          os.path.join(ROOT, "examples", "bracket_fem.json")],
                         capture_output=True, text=True, env=env, timeout=120)
    assert out.returncode == 3
    assert "libGLU.so.1" in out.stderr and "Traceback" not in out.stderr
    if sys.platform.startswith("linux"):
        assert "apt-get install -y libglu1-mesa" in out.stderr


def test_about_prints(capsys):
    assert adaptosop.about() is None
    text = capsys.readouterr().out
    assert text.startswith(f"AdaptOSOP {adaptosop.__version__}") and text.strip() == adaptosop.about_text()


def test_iteration_limit_note():
    r = {"converged": False, "iterations": 150, "history": [{"change": 0.0159}]}
    note = iteration_limit_note(r, {"used": True})
    assert "iteration limit (150 iterations)" in note and "not an error" in note
    assert "adaptive.final_iters" in note and "0.0159" in note
    assert "optimization.max_iter" in iteration_limit_note(r, {"used": False})
    assert iteration_limit_note({**r, "converged": True}) == ""
    assert iteration_limit_note({**r, "diagnosis": {"message": "x"}}) == ""


def test_runtime_estimate_of_the_bracket_example_is_realistic():
    from adaptosop.preflight import preflight
    from adaptosop.workflow import load_project
    est = preflight(load_project(os.path.join(ROOT, "examples", "bracket_topology_adaptive.json")))["estimate"]
    assert est["time_s"] < 600          # the run takes about 40 s; the estimate is an upper bound


def test_linux_library_list_is_the_same_everywhere():
    """README, the installation guide, the error message and the CI workflows name the same
    Gmsh libraries, so that CI checks the command users are given (issue #7)."""
    from pathlib import Path

    from adaptosop._gmsh import LINUX_PACKAGES
    root = Path(__file__).resolve().parents[1]
    for f in ("README.md", "docs/installation.md", ".github/workflows/ci.yml", ".github/workflows/publish.yml"):
        assert LINUX_PACKAGES in (root / f).read_text(), f
