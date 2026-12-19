# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""The example projects as shipped with the package, and the built wheel."""
import glob
import json
import os
import subprocess
import sys
import zipfile

import pytest

from adaptosop.examples import copy_examples, examples_dir

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def test_examples_dir_and_copy(tmp_path):
    src = examples_dir()
    projects = glob.glob(os.path.join(src, "*.json"))
    assert len(projects) > 30
    done = copy_examples(str(tmp_path))
    assert len(done) == len(projects) + len(glob.glob(os.path.join(src, "cad", "*.step")))
    json.load(open(tmp_path / "bracket_fem.json"))
    assert copy_examples(str(tmp_path)) == []                 # existing files are kept


def test_cli_examples(tmp_path):
    out = subprocess.run([sys.executable, "-m", "adaptosop", "examples", str(tmp_path / "ex")],
                         capture_output=True, text=True, timeout=120)
    assert out.returncode == 0 and "files copied" in out.stdout
    assert (tmp_path / "ex" / "bracket_topology_adaptive.json").is_file()


@pytest.mark.slow
def test_wheel_contains_examples_and_alias(tmp_path):
    pytest.importorskip("build")
    out = subprocess.run([sys.executable, "-m", "build", "--wheel", "-o", str(tmp_path), ROOT],
                         capture_output=True, text=True, timeout=600)
    if out.returncode:
        pytest.skip("wheel build not possible here: " + out.stderr[-300:])
    whl = glob.glob(str(tmp_path / "*.whl"))[0]
    names = zipfile.ZipFile(whl).namelist()
    assert "adaptosop/_examples/bracket_fem.json" in names
    assert "adaptosop/_examples/cad/angle_bracket.step" in names
    assert "osop/__init__.py" in names
    assert "adaptosop/freecad_workbench/AdaptOSOP/InitGui.py" in names
    assert not any(n.startswith("adaptosop/_examples/make_") for n in names)


def test_version_matches_pyproject():
    """The version in pyproject.toml (checked against the release tag) and adaptosop.__version__ agree."""
    import tomllib
    from pathlib import Path

    import adaptosop

    root = Path(__file__).resolve().parents[1]
    with open(root / "pyproject.toml", "rb") as f:
        assert tomllib.load(f)["project"]["version"] == adaptosop.__version__
