# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""The strongly smoothed design figure design_smoothed.png (GitHub issue #23): 2D smooth outline
cut to the domain, volume kept, parts and holes kept, 2D very smooth STEP, 3D figure, project
setting and results.html view."""
import json
import os
import time

import numpy as np
import pytest

from adaptosop import mesh as M
from adaptosop.benchmarks.opt_benchmarks import mbb_problem
from adaptosop.examples import examples_dir
from adaptosop.export import ExportOptions, design_contours
from adaptosop.model import Mesh
from adaptosop.opt.topology import SIMPOptions, run_simp
from adaptosop.smooth_design import design_counts_2d, domain_loops, smooth_design_2d, smoothed_figure
from adaptosop.workflow import run_project, validate_project


@pytest.fixture(scope="module")
def mbb():
    p = mbb_problem(60, 20)
    r = run_simp(p, SIMPOptions(volfrac=0.5, rmin=1.5, max_iter=80))
    return p.mesh, r.xphys


def _closed_curve_curvature(C, box=None):
    """Largest turning angle (degrees) between consecutive segments of a closed curve; with
    ``box`` = (xmin, ymin, xmax, ymax), only at points inside the box (the part of the curve
    outside the design domain is cut away and not drawn)."""
    d = np.roll(C, -1, axis=0) - C
    a = np.arctan2(d[:, 1], d[:, 0])
    t = np.abs((np.roll(a, -1) - a + np.pi) % (2 * np.pi) - np.pi)
    P = np.roll(C, -1, axis=0)                        # the vertex where the turn t happens
    if box is not None:
        t = t[(P[:, 0] > box[0]) & (P[:, 1] > box[1]) & (P[:, 0] < box[2]) & (P[:, 1] < box[3])]
    return float(np.degrees(t.max())) if len(t) else 0.0


def test_domain_loops_of_an_l_shape():
    m = M.structured_quad(4, 4, 4.0, 4.0)
    keep = ~((m.centroids()[:, 0] > 2) & (m.centroids()[:, 1] > 2))
    m = Mesh(m.nodes, m.elements[keep], m.etype)              # unused nodes are not on the boundary
    loops = domain_loops(m)
    assert len(loops) == 1
    x, y = loops[0][:, 0], loops[0][:, 1]
    area = 0.5 * (np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))
    assert area == pytest.approx(12.0)                         # counter-clockwise, the L area


def test_mbb_smooth_outline_keeps_volume_parts_and_holes(mbb, tmp_path):
    mesh, x = mbb
    t0 = time.perf_counter()
    s = smooth_design_2d(mesh, x)
    assert time.perf_counter() - t0 < 30
    assert s.exact
    assert abs(s.area_ratio - 1) < 0.01                        # acceptance: within 1 %
    # the same parts and holes as the design (pinholes below a quarter element left out)
    assert (s.n_parts, s.n_holes) == design_counts_2d(mesh, x)
    raw = design_contours(mesh, x, ExportOptions())[-1]
    assert raw["n_holes"] >= s.n_holes
    # smooth curves: no staircase (small turning angle between the sample segments)
    for C in s.curves:
        assert _closed_curve_curvature(C) < 30
    info = smoothed_figure(mesh, x, str(tmp_path / "design_smoothed.png"), smooth=s)
    assert (tmp_path / "design_smoothed.png").stat().st_size > 20_000
    assert info["changed"] is False and abs(info["volume_ratio"] - 1) < 0.01


def test_smooth_outline_10k_elements_in_seconds():
    m = M.structured_quad(160, 64, 160.0, 64.0)
    c = m.centroids()
    x = np.full(len(c), 1e-3)
    x[(c[:, 1] < 6) | (c[:, 1] > 58)] = 1
    for k in range(9):
        x[np.abs((c[:, 0] - 20 * k) - (c[:, 1] - 32) * (1 if k % 2 else -1) * 0.6) < 3] = 1
    t0 = time.perf_counter()
    s = smooth_design_2d(m, x)
    assert time.perf_counter() - t0 < 20                       # a few seconds; generous for CI
    assert abs(s.area_ratio - 1) < 0.01 and s.n_parts == 1


def _example(name):
    with open(os.path.join(examples_dir(), name + ".json")) as f:
        return json.load(f)


def test_straight_members_stay_straight():
    """A straight bar whose edges have one-element notches (as a topology result has) gets
    straight edges, not wavy ones."""
    m = M.structured_quad(60, 60, 60.0, 60.0)
    c = m.centroids()
    rng = np.random.default_rng(3)
    x = np.full(len(c), 1e-3)
    bar = (c[:, 0] > 20) & (c[:, 0] < 30)
    x[bar] = 1.0
    for y0 in rng.choice(np.arange(4, 52), 6, replace=False):     # notches into the bar ...
        side = 20.5 if rng.random() < 0.5 else 29.5
        x[(np.abs(c[:, 0] - side) < 0.6) & (c[:, 1] > y0) & (c[:, 1] < y0 + 4)] = 1e-3
    for y0 in rng.choice(np.arange(4, 52), 4, replace=False):     # ... and bumps out of it
        side = 19.5 if rng.random() < 0.5 else 30.5
        x[(np.abs(c[:, 0] - side) < 0.6) & (c[:, 1] > y0) & (c[:, 1] < y0 + 4)] = 1.0
    def waviness(sdz):
        P = np.vstack(sdz.curves)
        out = []
        for left in (True, False):
            e = P[((P[:, 0] < 25) if left else (P[:, 0] > 25)) & (P[:, 1] > 6) & (P[:, 1] < 54)]
            out.append(np.abs(e[:, 0] - np.polyval(np.polyfit(e[:, 1], e[:, 0], 1), e[:, 1])).max())
        return np.array(out)

    sdz = smooth_design_2d(m, x)
    assert sdz.n_parts == 1 and sdz.n_holes == 0
    assert abs(sdz.area_ratio - 1) < 0.01
    wavy = waviness(smooth_design_2d(m, x, fair=0, exact=False))    # 0.24.2: 0.8-0.9 elements
    straight = waviness(sdz)
    assert (straight < 0.35).all() and (straight < 0.4 * wavy).all(), (straight, wavy)
    for C in sdz.curves:
        assert _closed_curve_curvature(C, (0.5, 0.5, 59.5, 59.5)) < 30


def test_lbracket_run_writes_the_figure_and_the_2d_smooth_step(tmp_path):
    import gmsh

    project = _example("lbracket_stress")
    project["optimization"].update(max_iter=40, export={"formats": ["step", "stl"], "very_smooth": True})
    assert validate_project(project)["valid"]
    res = run_project(project, str(tmp_path / "run"), verbose=False)
    r = res["results"]
    sf = r["smoothed_figure"]
    assert (tmp_path / "run" / "design_smoothed.png").exists()
    assert abs(sf["volume_ratio"] - 1) < 0.01
    assert not sf["changed"] and sf["n_parts"] == sf["design_n_parts"] == 1
    es = r["export_smooth"]
    assert set(es["files"]) == {"step", "step_2d", "stl"} and es["watertight"] and es["curves"] == "splines"
    assert abs(es["volume_fraction"] / es["design_volume_fraction"] - 1) < 0.01
    # the smooth STEP is a valid solid of the expected volume: thickness x area
    gmsh.initialize()
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.model.occ.importShapes(str(tmp_path / "run" / es["files"]["step"]))
        gmsh.model.occ.synchronize()
        vol = sum(gmsh.model.occ.getMass(3, t) for _, t in gmsh.model.getEntities(3))
    finally:
        gmsh.finalize()
    # es["volume"] is the exact face area x thickness; OpenCASCADE integrates the volume of the
    # extruded spline faces less accurately (about 1e-3; a 0.1-element mesh of the face gives
    # the face area to 2e-5)
    assert vol == pytest.approx(es["volume"], rel=2e-3)
    # results.html shows the smoothed picture as a second view
    page = (tmp_path / "run" / "results.html").read_text()
    assert '"smoothed_png": "data:image/png;base64,' in page and "strongly smoothed" in page


def test_smoothed_figure_setting(tmp_path):
    project = _example("lbracket_stress")
    project["optimization"]["smoothed_figure"] = 11
    assert not validate_project(project)["valid"]
    project["optimization"]["smoothed_figure"] = "yes"
    assert not validate_project(project)["valid"]
    project["optimization"].update(smoothed_figure=False, max_iter=5)
    assert validate_project(project)["valid"]
    res = run_project(project, str(tmp_path / "off"), verbose=False)
    assert "smoothed_figure" not in res["results"]
    assert not os.path.exists(tmp_path / "off" / "design_smoothed.png")
    assert '"smoothed_png": null' in (tmp_path / "off" / "results.html").read_text()


def test_3d_cantilever_figure(tmp_path):
    m = M.structured_hex(16, 8, 8, 2.0, 1.0, 1.0)
    c = m.centroids()
    # two flanges joined by a diagonal web with a hole
    x = np.full(len(c), 1e-3)
    x[(c[:, 1] < 0.2) | (c[:, 1] > 0.8)] = 1.0
    x[np.abs(c[:, 1] - 0.5 - 0.35 * (c[:, 0] - 1.0)) < 0.15] = 1.0
    anchors = [("support", "left", m.node_sets["left"], None), ("load", "right", m.node_sets["right"], None)]
    info = smoothed_figure(m, x, str(tmp_path / "design_smoothed.png"), anchors=anchors)
    assert (tmp_path / "design_smoothed.png").stat().st_size > 20_000
    assert abs(info["volume_ratio"] - 1) < 0.02
    assert info["n_parts"] == info["design_n_parts"] == 1
