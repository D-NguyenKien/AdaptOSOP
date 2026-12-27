# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Stress check of the strongly smoothed 2D design (GitHub issue #25): the smoothed shape is
re-meshed, gets the supports and loads of the project and is analysed again; the table
compares it with the optimized design and the initial domain."""
import json

import numpy as np
import pytest

from adaptosop import mesh as M
from adaptosop.examples import examples_dir
from adaptosop.smooth_check import boundary_edges, check_smoothed_2d, transfer_sets
from adaptosop.smooth_design import smooth_design_2d
from adaptosop.workflow import run_project, validate_project


def _cantilever(nx=60, ny=30):
    """60 x 30 quad mesh, clamped on the left, load patch in the middle of the right edge."""
    m = M.structured_quad(nx, ny, float(nx), float(ny))
    X = m.nodes
    m.node_sets["left"] = np.flatnonzero(X[:, 0] < 1e-9)
    m.node_sets["tip"] = np.flatnonzero((X[:, 0] > nx - 1e-9) & (np.abs(X[:, 1] - ny / 2) <= 2 + 1e-9))
    project = {"material": {"E": 1000.0, "nu": 0.3},
               "boundary_conditions": [{"set": "left", "components": [0, 1]}],
               "loads": [{"type": "force", "set": "tip", "vector": [0.0, -10.0]}]}
    return m, project


def test_boundary_edges_and_set_transfer():
    m, _ = _cantilever(10, 6)
    assert len(boundary_edges(m)) == 2 * (10 + 6)
    fine = M.structured_tri(20, 12, 10.0, 6.0)
    ns, fs = transfer_sets(m, fine, ["left", "tip", "nothing"], 0.05)
    assert "nothing" not in ns
    assert np.allclose(fine.nodes[ns["left"], 0], 0) and len(ns["left"]) == 13
    tip = fine.nodes[ns["tip"]]
    assert np.allclose(tip[:, 0], 10) and tip[:, 1].min() == pytest.approx(1) and tip[:, 1].max() == pytest.approx(5)
    assert len(fs["tip"]) == 8


def test_full_design_equals_the_initial_domain():
    m, project = _cantilever()
    x = np.ones(m.n_elements)
    ch = check_smoothed_2d(project, m, x, smooth_design_2d(m, x))
    t = ch["table"]
    assert t["smoothed"]["area_fraction"] == pytest.approx(1.0, abs=1e-3)
    # the same structure on a triangle mesh: the same stiffness within the discretization error
    assert t["smoothed"]["compliance"] == pytest.approx(t["initial"]["compliance"], rel=0.03)
    assert t["optimized"]["compliance"] == pytest.approx(t["initial"]["compliance"], rel=1e-6)


def test_two_bar_truss_smoothed_matches_the_design():
    """A crisp design of two straight bars: the smoothed part is as stiff and as stressed."""
    m, project = _cantilever()
    c = m.centroids()
    on = np.zeros(m.n_elements, bool)
    for y0 in (6.0, 24.0):                                   # bars from the wall to the tip
        p0, p1 = np.array([0.0, y0]), np.array([60.0, 15.0])
        d = (p1 - p0) / np.linalg.norm(p1 - p0)
        r = c - p0
        on |= np.abs(r[:, 0] * d[1] - r[:, 1] * d[0]) < 3.0
    on |= (c[:, 0] > 54) & (np.abs(c[:, 1] - 15) < 4)
    x = np.where(on, 1.0, 1e-3)
    ch = check_smoothed_2d(project, m, x, smooth_design_2d(m, x))
    t = ch["table"]
    assert abs(t["change_smoothed_vs_optimized"]["area"]) < 0.01
    assert abs(t["change_smoothed_vs_optimized"]["compliance"]) < 0.15
    assert abs(t["change_smoothed_vs_optimized"]["von_mises_p99"]) < 0.25
    assert t["initial"]["compliance"] < t["optimized"]["compliance"]
    assert ch["smoothed"].mesh.etype == "tri3"


def test_missing_support_is_an_error():
    m, project = _cantilever()
    c = m.centroids()
    x = np.where((c[:, 0] > 20) & (np.abs(c[:, 1] - 15) < 5), 1.0, 1e-3)   # floats away from the wall
    with pytest.raises(ValueError, match="left"):
        check_smoothed_2d(project, m, x, smooth_design_2d(m, x))


def test_run_writes_the_check_and_the_setting(tmp_path):
    with open(f"{examples_dir()}/lbracket_stress.json") as f:
        project = json.load(f)
    project["optimization"]["max_iter"] = 40
    res = run_project(project, str(tmp_path / "run"), verbose=False)
    ck = res["results"]["smoothed_check"]
    assert (tmp_path / "run" / "smoothed_check.png").exists()
    assert set(ck) >= {"initial", "optimized", "smoothed", "change_smoothed_vs_optimized", "worse"}
    assert ck["initial"]["area_fraction"] == pytest.approx(1.0)
    assert abs(ck["change_smoothed_vs_optimized"]["area"]) < 0.01
    assert ck["smoothed"]["compliance"] > ck["initial"]["compliance"]
    page = (tmp_path / "run" / "results.html").read_text()
    assert '"check_png": "data:image/png;base64,' in page and "stress check" in page
    project["optimization"]["smoothed_check"] = "yes"
    assert not validate_project(project)["valid"]
    project["optimization"].update(smoothed_check=False, max_iter=5)
    assert validate_project(project)["valid"]
    res = run_project(project, str(tmp_path / "off"), verbose=False)
    assert "smoothed_check" not in res["results"]
    assert not (tmp_path / "off" / "smoothed_check.png").exists()
