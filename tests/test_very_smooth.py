# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Very smooth export (export.smooth_radius / very_smooth, ``adaptosop export --very-smooth``):
the blended density field, the domain faces, the option checks and the design files."""
import json
import os
import sys

import numpy as np
import pytest

from adaptosop import mesh as M
from adaptosop.export import ExportOptions, export_very_smooth, step_volume
from adaptosop.smooth_field import DomainFaces, SmoothDensity

sys.path.insert(0, os.path.dirname(__file__))
from test_issue_20 import strut_design  # noqa: E402


def test_blended_field_reproduces_linear_densities_up_to_the_domain_boundary():
    # moving least squares with a linear basis: a linear density field is reproduced exactly,
    # also at the corners of the domain, where the kernel sees elements on one side only (a
    # plain kernel average pulls the design away from supports and loaded faces there)
    m = M.structured_hex(8, 6, 4, 2.0, 1.5, 1.0)
    a = np.array([0.1, -0.2, 0.3])
    f = SmoothDensity(m, m.centroids() @ a + 0.4, 2.5 * 0.25)
    P = m.nodes
    phi, g = f(P, grad=True)
    assert np.abs(phi - (P @ a + 0.4)).max() < 1e-8
    assert np.abs(g - a).max() < 1e-8


def test_blended_field_gradient_points_along_the_level_set_normal():
    m, x = strut_design(nx=12)
    f = SmoothDensity(m, x, 2.5 * float(np.median(m.element_size())))
    rng = np.random.default_rng(0)
    Q = m.centroids()[rng.choice(m.n_elements, 400)] + rng.normal(0, 0.02, (400, 3))
    phi, g = f(Q, grad=True)
    near = np.abs(phi - 0.5) < 0.1                    # points near a level set
    e = 1e-5
    fd = np.stack([(f(Q[near] + e * np.eye(3)[k]) - f(Q[near] - e * np.eye(3)[k])) / (2 * e)
                   for k in range(3)], axis=1)
    cos = np.einsum("ij,ij->i", g[near], fd) / np.linalg.norm(g[near], axis=1) / np.linalg.norm(fd, axis=1)
    assert near.sum() > 20 and np.median(cos) > 0.99 and cos.min() > 0.8


def test_domain_faces_leave_out_curved_boundaries():
    # the triangles of a cylinder (a hole of the design domain) with one normal form strips one
    # triangle wide: they are not planes of the domain (their planes cut through the domain)
    h = 0.1
    th = np.linspace(0, np.pi / 2, 16)
    z = np.linspace(0, 1, 11)
    T, Z = np.meshgrid(th, z, indexing="ij")
    V = np.c_[0.5 * np.cos(T).ravel(), 0.5 * np.sin(T).ravel(), Z.ravel()]
    idx = np.arange(V.shape[0]).reshape(T.shape)
    F = np.array([[idx[i, j], idx[i + 1, j], idx[i + 1, j + 1]] for i in range(15) for j in range(10)]
                 + [[idx[i, j], idx[i + 1, j + 1], idx[i, j + 1]] for i in range(15) for j in range(10)])
    assert DomainFaces(V, F, np.ones(len(F), bool), h).planes == []
    # a flat square is one plane
    X, Y = np.meshgrid(np.linspace(0, 1, 11), np.linspace(0, 1, 11), indexing="ij")
    V2 = np.c_[X.ravel(), Y.ravel(), np.zeros(X.size)]
    i2 = np.arange(V2.shape[0]).reshape(X.shape)
    F2 = np.array([[i2[i, j], i2[i + 1, j], i2[i + 1, j + 1]] for i in range(10) for j in range(10)]
                  + [[i2[i, j], i2[i + 1, j + 1], i2[i, j + 1]] for i in range(10) for j in range(10)])
    assert len(DomainFaces(V2, F2, np.ones(len(F2), bool), h).planes) == 1


def test_very_smooth_options_are_checked():
    from adaptosop.workflow import _export_options, very_smooth_radius
    with pytest.raises(ValueError):
        ExportOptions(smooth_radius=-1)
    with pytest.raises(ValueError):
        ExportOptions(smooth_radius=True)
    assert very_smooth_radius({"very_smooth": True}) == 2.5
    assert very_smooth_radius({"very_smooth": 3}) == 3.0
    assert very_smooth_radius({}) == 0.0
    with pytest.raises(ValueError):
        very_smooth_radius({"very_smooth": 20})
    with pytest.raises(ValueError):
        _export_options({"very_smooth": "yes"})
    assert _export_options({"very_smooth": True, "refine": 1}).smooth_radius == 0.0


def test_no_question_after_a_run_outside_a_terminal(monkeypatch):
    from types import SimpleNamespace

    from adaptosop.cli import _ask_very_smooth
    a = SimpleNamespace(quiet=False, no_ask=False)
    r = {"export": {"dim": 3}}
    monkeypatch.setattr(sys.stdin, "isatty", lambda: False, raising=False)
    assert not _ask_very_smooth(a, r)
    monkeypatch.setattr(sys.stdin, "isatty", lambda: True, raising=False)
    monkeypatch.setattr(sys.stdout, "isatty", lambda: True, raising=False)
    monkeypatch.setattr("builtins.input", lambda *_: "y")
    assert _ask_very_smooth(a, r)
    assert _ask_very_smooth(a, {"export": {"dim": 2}})                 # 2D too (0.24.2)
    assert not _ask_very_smooth(a, {"export": {"dim": 3}, "export_smooth": {"files": {}}})   # written already
    assert not _ask_very_smooth(SimpleNamespace(quiet=False, no_ask=True), r)


def test_freecad_study_asks_for_the_very_smooth_design():
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "adaptosop", "freecad_workbench",
                                    "AdaptOSOP"))
    from adaptosop_fc.project import build_project
    st = {"name": "s", "step": "part.step", "material": {"E": 1.0, "nu": 0.3}, "mesh": {"h": 1.0},
          "problem": "compliance", "volfrac": 0.3, "very_smooth": True,
          "supports": [{"name": "S", "points": [[0, 0, 0]], "components": [0, 1, 2]}],
          "loads": [{"name": "L", "points": [[1, 0, 0]], "type": "force", "vector": [0, 0, -1], "area": 1.0}]}
    assert build_project(st)["optimization"]["export"]["very_smooth"] is True
    st["very_smooth"] = False
    assert "very_smooth" not in build_project(st)["optimization"]["export"]


def test_very_smooth_2d_design_is_written_next_to_the_design(tmp_path):
    m = M.structured_quad(60, 30, 2.0, 1.0)
    c = m.centroids()
    x = np.where((np.abs(c[:, 1] - 0.5 - 0.3 * np.sin(3 * c[:, 0])) < 0.12) | (c[:, 0] < 0.15), 1.0, 1e-3)
    r = export_very_smooth(m, x, str(tmp_path / "design"), thickness=0.1)
    assert os.path.basename(r.files["step_2d"]) == "design_smooth_2d.step"
    assert r.n_parts == 1 and abs(r.volume_fraction / r.design_volume_fraction - 1) < 0.01


@pytest.mark.slow
def test_very_smooth_step_is_smooth_meshable_and_keeps_the_topology(tmp_path):
    m, x = strut_design()
    r = export_very_smooth(m, x, str(tmp_path / "design"))
    s = r.step_info
    assert r.curves == "smooth", s
    assert os.path.basename(r.files["step"]) == "design_smooth.step"
    assert not r.smoothing["changed"] and r.smoothing["holes"] == [2, 2]
    assert s["mesh_check"]["ok"]
    assert s["n_fitted"] > 0.8 * s["n_faces"]
    assert abs(step_volume(r.files["step"]) / r.volume - 1) < 0.01
    assert abs(r.volume_fraction / r.design_volume_fraction - 1) < 0.01


@pytest.mark.slow
def test_export_command_writes_the_very_smooth_files(tmp_path, capsys):
    from adaptosop.cli import main
    from adaptosop.io import write_vtu
    m, x = strut_design(nx=16)
    write_vtu(str(tmp_path / "results.vtu"), m, cell_data={"density": x})
    with open(tmp_path / "project.json", "w") as f:
        json.dump({"optimization": {"type": "topology", "export": {"formats": ["step", "stl"]}}}, f)
    main(["export", str(tmp_path), "--very-smooth", "-f", "stl"])
    out = capsys.readouterr().out
    assert (tmp_path / "design_smooth.stl").exists() and not (tmp_path / "design.stl").exists()
    assert "very smooth design" in out
