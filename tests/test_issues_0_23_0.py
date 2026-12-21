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
    calls = []

    def fake_check(*a, **k):
        calls.append(a[0])
        return {"ok": False, "error": "stalled"}
    monkeypatch.setattr(E, "step_mesh_check", fake_check)
    r = E.export_design(m, x, str(tmp_path / "d"), E.ExportOptions(formats=("step",)))
    # every smooth attempt (one per patch size, #20) is checked; all fail -> faceted STEP
    assert len(calls) == 3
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


# --- #14: results.html, #13: adaptosop view, #12: FreeCAD results --------------------------------

def _fields(m):
    c = m.cell_centers() if hasattr(m, "cell_centers") else m.nodes[m.corner_elements].mean(axis=1)
    rho = (c[:, 0] < 0.6 * c[:, 0].max()).astype(float) * 0.9 + 0.05
    u = np.zeros((len(m.nodes), m.dim))
    u[:, -1] = -0.01 * m.nodes[:, 0]
    return {"density": rho, "von_mises_solid": rho * (1 + c[:, 0])}, {"displacement": u}


@pytest.mark.parametrize("make", [
    lambda: M.structured_tri(6, 3, 2.0, 1.0), lambda: M.structured_quad(6, 3, 2.0, 1.0),
    lambda: M.quadratic(M.structured_quad(4, 2, 2.0, 1.0)), lambda: M.structured_hex(4, 2, 2, 2.0, 1.0, 1.0),
    lambda: M.quadratic(M.structured_hex(3, 2, 2, 2.0, 1.0, 1.0))])
def test_results_page_for_element_types(make, tmp_path):
    import base64
    import json

    from adaptosop.report_html import units_of, write_results_html
    m = make()
    cd, pd = _fields(m)
    path = write_results_html(str(tmp_path / "r.html"), m, cd, pd, {"compliance": 1.0}, "test",
                              units=units_of(None))
    text = open(path, encoding="utf-8").read()
    data = json.loads(text.split('<script id="data" type="application/json">', 1)[1].split("</script>", 1)[0])
    assert data["mode"] == "full" and data["nsv"] == m.dim + 1           # linear simplices
    X = np.frombuffer(base64.b64decode(data["nodes"]), np.float32).reshape(-1, 3)
    S = np.frombuffer(base64.b64decode(data["simplices"]), np.int32).reshape(-1, data["nsv"])
    assert len(X) == data["n_points"] >= len(np.unique(m.corner_elements)) and S.max() < len(X)
    # the simplices fill the domain exactly once
    E = X[S[:, 1:]] - X[S[:, :1]]
    meas = np.abs(np.linalg.det(E[:, :, :m.dim])) / (2 if m.dim == 2 else 6)
    assert meas.sum() == pytest.approx(2.0, rel=1e-5) and meas.min() > 0
    if m.dim == 3:          # outer faces, ordered outward: the divergence theorem gives the volume
        B = np.frombuffer(base64.b64decode(data["bfaces"]), np.int32).reshape(-1, 3)
        a, b, c = X[B[:, 0]], X[B[:, 1]], X[B[:, 2]]
        assert np.einsum("ij,ij->i", a, np.cross(b, c)).sum() / 6 == pytest.approx(2.0, rel=1e-5)
    f = {f["name"]: f for f in data["fields"]}
    assert set(f) >= {"von_mises_solid", "displacement", "density"}
    assert f["von_mises_solid"]["unit"] == "MPa" and f["displacement"]["unit"] == "mm"
    assert data["colours"][0] == [0.0, 0.0, 1.0] and data["colours"][-1] == [1.0, 0.0, 0.0]


def test_results_page_keeps_only_the_design_surface_for_large_3d_models(tmp_path):
    from adaptosop.report_html import results_payload
    m = M.structured_hex(6, 3, 3, 2.0, 1.0, 1.0)
    cd, pd = _fields(m)
    full = results_payload(m, cd, pd)
    small = results_payload(m, cd, pd, max_bytes=1)
    assert full["mode"] == "full" and small["mode"] == "surface" and small["nsv"] == 3
    # only the smooth surface of the material with density >= 0.5 (x < 0.6 L) is drawn
    X = np.frombuffer(__import__("base64").b64decode(small["nodes"]), np.float32).reshape(-1, 3)
    assert 0 < len(X) and X[:, 0].max() <= 1.2 + 0.2


def test_units_of_results():
    from adaptosop.report_html import label, units_of
    assert units_of({})["stress"] == "MPa" and units_of({"units": "N-m-Pa"})["length"] == "m"
    assert units_of({"units": "none"}) == {}
    assert units_of({"units": {"stress": "psi"}}) == {"stress": "psi"}
    with pytest.raises(ValueError):
        units_of({"units": "furlongs"})
    assert label("von_mises_solid_nodal", units_of({})) == "von Mises stress (solid material) [MPa]"
    assert label("density_nodal", units_of({})) == "density"
    assert label("displacement", {}) == "displacement magnitude"


def _small_project(**extra):
    return {"name": "cant", "geometry": {"type": "rectangle", "L": 2.0, "H": 1.0}, "mesh": {"h": 0.1},
            "material": {"E": 1.0, "nu": 0.3}, "boundary_conditions": [{"set": "left"}],
            "loads": [{"type": "traction", "set": "right", "vector": [0.0, -1.0]}],
            "optimization": {"type": "topology", "volfrac": 0.4, "rmin": 0.15, "max_iter": 10, "adaptive": False},
            **extra}


def test_run_writes_results_page_and_viewer_inputs(tmp_path):
    from adaptosop.cli import main
    from adaptosop.io import read_vtu
    from adaptosop.workflow import run_project
    run_project(_small_project(), str(tmp_path / "a"), verbose=False)
    assert (tmp_path / "a" / "results.html").stat().st_size > 1000
    _, pdata, _ = read_vtu(str(tmp_path / "a" / "results.vtu"))
    assert "density_nodal" in pdata and pdata["density_nodal"].max() <= 1.0 + 1e-9
    import json
    r = json.loads((tmp_path / "a" / "results.json").read_text())["results"]
    assert r["max_displacement"] > 0
    run_project(_small_project(report_html=False), str(tmp_path / "b"), verbose=False)
    assert not (tmp_path / "b" / "results.html").exists()
    main(["view", str(tmp_path / "b"), "--html"])               # written on request
    assert (tmp_path / "b" / "results.html").exists()
    run_project(_small_project(units="N-m-Pa"), str(tmp_path / "c"), verbose=False)
    page = (tmp_path / "c" / "results.html").read_text(encoding="utf-8")
    assert '"unit": "Pa"' in page and "max displacement [m]" in page


def test_viewer_builds_the_shown_model(tmp_path):
    pytest.importorskip("pyvista")
    from adaptosop import io, viewer
    m = M.structured_hex(6, 3, 3, 2.0, 1.0, 1.0)
    cd, pd = _fields(m)
    io.write_vtu(str(tmp_path / "results.vtu"), m, point_data=pd, cell_data=cd)
    grid, fields = viewer.load(str(tmp_path))
    assert fields[0] == "von_mises_solid"
    design = viewer.build_mesh(grid, threshold=0.5)
    assert design.n_cells == int((cd["density"] >= 0.5).sum())
    from adaptosop.report_html import _nodal
    pd["density_nodal"] = _nodal(m, cd["density"])                # cut smoothly through the elements
    io.write_vtu(str(tmp_path / "results.vtu"), m, point_data=pd, cell_data=cd)
    grid, _ = viewer.load(str(tmp_path))
    smooth = viewer.build_mesh(grid, threshold=0.5)
    assert 1.0 - 1e-6 <= smooth.bounds[1] <= 1.0 + 1 / 3      # density 0.5 at x = 1 (cells < 1.1)
    cut = viewer.build_mesh(grid, threshold=None, section="x", section_pos=0.25)
    assert cut.bounds[1] <= 0.5 + 1e-9 or cut.bounds[0] >= 0.5 - 1e-9
    assert viewer.auto_scale(grid) == pytest.approx(0.1 * grid.length / 0.02)
    lo, hi = viewer.field_range(grid, "von_mises_solid")
    assert lo == pytest.approx(cd["von_mises_solid"].min()) and hi == pytest.approx(cd["von_mises_solid"].max())
    assert viewer.field_range(grid, "von_mises_solid", p99=True)[1] <= hi
    assert viewer.label("von_mises_solid", viewer.units(str(tmp_path))).endswith("[MPa]")
    with pytest.raises(FileNotFoundError):
        viewer.load(str(tmp_path / "nothing"))


@pytest.mark.skipif(not __import__("os").environ.get("DISPLAY"), reason="needs a display (or xvfb-run)")
def test_viewer_screenshot(tmp_path):
    pytest.importorskip("pyvista")
    from adaptosop import io, viewer
    m = M.structured_hex(4, 2, 2, 2.0, 1.0, 1.0)
    cd, pd = _fields(m)
    io.write_vtu(str(tmp_path / "results.vtu"), m, point_data=pd, cell_data=cd)
    out = viewer.screenshot(str(tmp_path), str(tmp_path / "v.png"), size=(400, 300), section="y")
    assert __import__("os").path.getsize(out) > 1000


def test_results_page_renders_in_a_browser(tmp_path):
    import shutil
    import subprocess
    node = shutil.which("node")
    if node is None or subprocess.run([node, "-e", "require('playwright')"], capture_output=True).returncode:
        pytest.skip("needs node and playwright")
    from adaptosop.report_html import write_results_html
    m = M.structured_hex(4, 2, 2, 2.0, 1.0, 1.0)
    cd, pd = _fields(m)
    page = write_results_html(str(tmp_path / "r.html"), m, cd, pd, {}, "test")
    script = tmp_path / "shot.js"
    script.write_text("""
const { chromium } = require('playwright');
(async () => {
  const b = await chromium.launch({args: ['--use-gl=angle', '--use-angle=swiftshader', '--enable-unsafe-swiftshader']});
  const p = await b.newPage({viewport: {width: 900, height: 600}});
  const errs = []; p.on('pageerror', e => errs.push(String(e)));
  await p.goto('file://' + process.argv[2]); await p.waitForTimeout(1000);
  const all = await p.evaluate(() => window.adaptosopViewer.triangles());
  await p.selectOption('#sec_axis', '1'); await p.waitForTimeout(300);
  const cut = await p.evaluate(() => window.adaptosopViewer.triangles());
  console.log(JSON.stringify({all, cut, errs})); await b.close();
})();
""")
    import json
    r = subprocess.run([node, str(script), page], capture_output=True, text=True, timeout=120,
                       cwd=str(tmp_path))
    if r.returncode:
        pytest.skip(f"browser not available: {r.stderr[-300:]}")
    out = json.loads(r.stdout.strip().splitlines()[-1])
    assert out["errs"] == [] and out["all"] > 0 and 0 < out["cut"] != out["all"]
