# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""The former name OSOP (before 0.22.0): ``import osop`` and the ``osop`` commands still work."""
import os
import subprocess
import sys
import warnings

import pytest


def test_import_osop_gives_adaptosop_modules():
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        import osop
        import osop.fem.linsolve as old
        from osop.opt.gradient import nlp_gradient_check as f_old
    import adaptosop
    import adaptosop.fem.linsolve as new
    from adaptosop.opt.gradient import nlp_gradient_check as f_new
    assert old is new and f_old is f_new
    assert osop.__version__ == adaptosop.__version__
    assert new.__spec__.name == "adaptosop.fem.linsolve" and new.__name__ == "adaptosop.fem.linsolve"
    assert sys.modules["osop.fem.linsolve"] is new


def test_osop_module_warns_on_first_import():
    out = subprocess.run([sys.executable, "-W", "always", "-c", "import osop.model"],
                         capture_output=True, text=True, timeout=120)
    assert out.returncode == 0 and "renamed 'adaptosop'" in out.stderr


def test_legacy_command_runs_adaptosop():
    out = subprocess.run([sys.executable, "-m", "osop", "--version"], capture_output=True, text=True, timeout=120)
    assert out.returncode == 0
    assert "AdaptOSOP" in out.stdout and "is now 'adaptosop'" in out.stderr


def test_old_environment_variables_are_read(tmp_path):
    code = "import adaptosop.mcp_server as m; print(m.MAX_DOFS, m.workspace())"
    env = {k: v for k, v in os.environ.items() if not k.startswith(("ADAPTOSOP_", "OSOP_"))}
    env.update(OSOP_MCP_MAX_DOFS="1234", OSOP_WORKSPACE=str(tmp_path))
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, env=env, timeout=120)
    if out.returncode and "No module named 'mcp'" in out.stderr:
        pytest.skip("mcp not installed")
    assert out.returncode == 0, out.stderr
    assert out.stdout.split() == ["1234", str(tmp_path)]
    env.update(ADAPTOSOP_MCP_MAX_DOFS="99")
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, env=env, timeout=120)
    assert out.stdout.split()[0] == "99"


def test_install_removes_old_workbench(tmp_path):
    from adaptosop.freecad_workbench import install
    old = tmp_path / "OSOP"
    (old / "osop_fc").mkdir(parents=True)
    other = tmp_path / "Other"
    other.mkdir()
    done = install(str(tmp_path), copy=True)
    assert done == [str(tmp_path / "AdaptOSOP")]
    assert not old.exists() and other.exists()
    assert (tmp_path / "AdaptOSOP" / "adaptosop_fc" / "runner.py").is_file()
