# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Fixes and features of 0.23.0 (GitHub issues #8, #11-#14, #16, #17)."""
import numpy as np
import pytest

from adaptosop import mesh as M


def _facet_angles(V, F):
    n = np.cross(V[F[:, 1]] - V[F[:, 0]], V[F[:, 2]] - V[F[:, 0]])
    n /= np.linalg.norm(n, axis=1)[:, None]
    E = np.concatenate([np.sort(F[:, [0, 1]], 1), np.sort(F[:, [1, 2]], 1), np.sort(F[:, [2, 0]], 1)])
    f = np.tile(np.arange(len(F)), 3)
    o = np.lexsort(E.T[::-1])
    E, f = E[o], f[o]
    s = np.all(E[1:] == E[:-1], 1)
    return np.degrees(np.arccos(np.clip(np.einsum("ij,ij->i", n[f[:-1][s]], n[f[1:][s]]), -1, 1)))


def test_3d_smoothing_makes_the_surface_smoother():
    # issue 16: a solid cylinder; smoothing must lower the facet angles and the radius error
    from adaptosop.export import ExportOptions, design_surface, surface_check
    m = M.generate(dict(type="box", L=20.0, W=20.0, H=20.0), h=1.5)
    c = m.nodes[m.elements[:, :4]].mean(1)
    x = (np.hypot(c[:, 1] - 10.0, c[:, 2] - 10.0) < 6.0).astype(float)
    stats = {}
    for s in (0, 10):
        V, F, _ = design_surface(m, x, ExportOptions(smooth=s))
        assert surface_check(F)["closed"] and surface_check(F)["oriented"]
        r = np.hypot(V[:, 1] - 10.0, V[:, 2] - 10.0)
        lat = (V[:, 0] > 1) & (V[:, 0] < 19)
        stats[s] = (np.median(_facet_angles(V, F)), r[lat].std())
        assert np.all(V[:, 0] > -1e-9) and np.all(V[:, 0] < 20 + 1e-9)   # stays in the domain
    assert stats[10][0] < 0.6 * stats[0][0]
    assert stats[10][1] < stats[0][1]


def test_step_mesh_check(tmp_path):
    # issue 17: an exported STEP solid is meshed once; a failure is reported, not raised
    from adaptosop import geometry
    from adaptosop.export import step_mesh_check
    p = str(tmp_path / "bracket.step")
    geometry.export_step({"type": "bracket3d"}, p)
    ok = step_mesh_check(p, h=8.0, timeout=120)
    assert ok["ok"] and ok["n_elements"] > 0
    bad = step_mesh_check(p, h=2.0, timeout=0.05)
    assert not bad["ok"] and "did not finish" in bad["error"]


def test_export_falls_back_to_faceted_step_when_not_meshable(tmp_path, monkeypatch):
    from adaptosop import export as E
    m = M.structured_hex(8, 4, 4, 2.0, 1.0, 1.0)
    x = (m.centroids()[:, 1] < 0.6).astype(float)
    monkeypatch.setattr(E, "step_mesh_check", lambda *a, **k: {"ok": False, "error": "stalled"})
    monkeypatch.setattr("adaptosop.export_smooth.smooth_step_isolated", lambda *a, **k: {"n_faces": 6})
    r = E.export_design(m, x, str(tmp_path / "d"), E.ExportOptions(formats=("step",)))
    assert r.curves == "faceted" and "stalled" in r.step_info["fallback"]
    assert open(r.files["step"]).read().count("FACETED_BREP") >= 1



def test_mma_at_low_volume_fraction_in_3d():
    # issue 11: MMA stalled far above OC at V = 0.15 (initial asymptotes too wide)
    from adaptosop.model import DirichletBC, LoadCase, Material, NodalLoad
    from adaptosop.opt.gradient import NLPOptions, run_nlp_topology
    from adaptosop.opt.topology import SIMPOptions, TopologyProblem, run_simp
    m = M.structured_hex(36, 12, 6, 3.0, 1.0, 0.5)
    X = m.nodes
    lc = LoadCase([DirichletBC(np.flatnonzero(X[:, 0] < 1e-9), (0, 1, 2))],
                  [NodalLoad(np.flatnonzero((X[:, 0] > 3 - 1e-9) & (X[:, 1] < 1e-9)), np.array([0, -1.0, 0]))])
    p = TopologyProblem(m, Material(E=1.0, nu=0.3), lc)
    r = run_nlp_topology(p, NLPOptions(solver="mma", rmin=0.125, outer=1, inner_iter=150,
                                       constraints=[{"type": "volume", "limit": 0.15}]))
    oc = run_simp(p, SIMPOptions(volfrac=0.15, rmin=0.125, max_iter=300))
    assert r.responses["volume_fraction"] <= 0.1502
    assert r.responses["compliance"] < 1.1 * oc.compliance     # 0.22: 2.7 x after 300 iterations



def _cantilever_design():
    m = M.structured_quad(32, 10, 160.0, 50.0)
    c = m.centroids()
    # two chords from the clamped edge to the tip (a crude cantilever design)
    up = np.abs(c[:, 1] - (45 - 0.12 * c[:, 0])) < 6
    lo = np.abs(c[:, 1] - (5 + 0.12 * c[:, 0])) < 6
    return m, np.where(up | lo, 1.0, 1e-3)


def test_fillets_at_supports_only():
    # issue 8: sharp corners where the design meets a support are rounded; free edges are not
    from adaptosop.export import ExportOptions, design_contours
    m, x = _cantilever_design()
    X = m.nodes
    anchors = X[X[:, 0] < 1e-9]
    _, _, _, _, plain = design_contours(m, x, ExportOptions(iso=0.5))
    _, _, _, _, fil = design_contours(m, x, ExportOptions(iso=0.5, fillet=5.0), anchors=anchors)
    at_clamp = [c for c in fil["corners"] if c["x"] < 1e-6]
    assert at_clamp and all(c["fillet"] > 0 and c["anchored"] for c in at_clamp)
    assert all(c["fillet"] == 0 for c in fil["corners"] if c["x"] > 1e-6)
    assert fil["area"] > plain["area"]                # material added in the notches


def test_export_reports_sharp_corners_and_hot_spots(tmp_path):
    import json

    from adaptosop.workflow import run_project
    project = {"name": "c", "geometry": {"type": "rectangle", "L": 160, "H": 50},
               "mesh": {"h": 5.0}, "material": {"E": 70000, "nu": 0.3},
               "boundary_conditions": [{"set": "left", "components": [0, 1]}],
               "loads": [{"type": "traction", "set": "right", "vector": [0, -20]}],
               "optimization": {"type": "topology", "volfrac": 0.4, "rmin": 12, "max_iter": 60,
                                "adaptive": False, "export": {"formats": ["step"]}}}
    run_project(project, str(tmp_path), verbose=False)
    r = json.load(open(tmp_path / "results.json"))["results"]
    spots = r["stress_hot_spots"]
    assert spots and spots[0]["near"] == "support 'left'" and spots[0]["ratio_to_median"] >= 2
    assert r["export"]["sharp_corners"] >= 1
    assert any(c.get("at") == "support 'left'" for c in r["export"]["corners"])
    log = json.dumps(json.load(open(tmp_path / "results.json"))["log"])
    assert "export.fillet" in log and "stress hot spots" in log


def test_invalid_setting_is_not_reported_as_time_limit():
    from adaptosop.diagnose import explain_error
    e = ValueError("unknown export options ['x']; allowed: ['iso', 'smooth_timeout']")
    assert explain_error(e)["code"] == "settings"
