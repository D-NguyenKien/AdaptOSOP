# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Protected regions at loads and supports (optimization.protect, adaptosop.opt.protect)."""
import numpy as np
import pytest

from adaptosop import mesh as M
from adaptosop.model import DirichletBC, LoadCase, Material, NodalLoad
from adaptosop.opt.protect import ProtectOptions, anchor_nodes, protect_fn, protect_options, protected_elements
from adaptosop.opt.topology import TopologyProblem
from adaptosop.workflow import run_project, validate_project


def _lbracket(pad=1.0, h=5.0):
    return {"name": "lb", "geometry": {"type": "l_bracket", "L": 100, "a": 40, "pad": pad}, "mesh": {"h": h},
            "material": {"E": 70000, "nu": 0.3}, "boundary_conditions": [{"set": "top", "components": [0, 1]}],
            "loads": [{"type": "force", "set": "load", "vector": [0, -100]}]}


def _cantilever():
    m = M.generate({"type": "rectangle", "L": 40.0, "H": 10.0}, h=2.0)
    left = m.nodes_where(lambda X: X[:, 0] < 1e-9)
    tip = np.array([int(np.argmin(np.linalg.norm(m.nodes - [40.0, 5.0], axis=1)))])
    return m, LoadCase(bcs=[DirichletBC(left, (0, 1))], loads=[NodalLoad(tip, np.array([0.0, -1.0]))]), tip


def test_options():
    assert protect_options(False) is None and protect_options(None) is None
    assert protect_options(True) == ProtectOptions()
    assert protect_options({"enabled": False}) is None
    assert protect_options({"radius": 3.0}).radius == 3.0
    with pytest.raises(ValueError):
        protect_options("yes")
    with pytest.raises(ValueError):
        ProtectOptions(anchors="faces")


def test_point_anchors_only_by_default():
    m, lc, tip = _cantilever()
    pts = anchor_nodes(m, lc, point_only=True, h=2.0)
    assert set(pts.tolist()) == set(tip.tolist())              # the clamped edge (10 long) is not point-like
    allp = anchor_nodes(m, lc, point_only=False, h=2.0)
    assert len(allp) > len(pts)


def test_protected_elements_radius():
    m, lc, tip = _cantilever()
    touch = protected_elements(m, lc, 0.0, point_only=True, h=2.0)
    assert np.all(np.isin(tip[0], m.elements[touch], assume_unique=False))
    wide = protected_elements(m, lc, 5.0, point_only=True, h=2.0)
    assert set(touch) <= set(wide) and len(wide) > len(touch)
    d = np.linalg.norm(m.centroids()[wide] - m.nodes[tip[0]], axis=1)
    assert d.max() < 5.0 + 2.5


def test_volume_cap_reduces_radius():
    m, lc, _ = _cantilever()
    fn = protect_fn(ProtectOptions(radius=20.0, anchors="all", max_fraction=0.3), lambda _: lc, 2.0, 0.3)
    el = fn(m)
    v = m.measures()
    assert v[el].sum() <= 0.3 * 0.3 * v.sum() + 1e-9 or fn.radius == 0.0
    assert fn.radius < 20.0


def test_stress_mask():
    m, lc, _ = _cantilever()
    prob = TopologyProblem(m, Material(E=1.0, nu=0.3), lc)
    assert prob.stress_mask is None
    prob = TopologyProblem(m, Material(E=1.0, nu=0.3), lc, stress_exclude=np.array([0, 3]))
    assert prob.stress_mask.sum() == m.n_elements - 2 and not prob.stress_mask[3]


def test_validate_protect():
    p = _lbracket()
    p["optimization"] = {"type": "topology", "objective": "volume", "constraints": [{"type": "stress", "limit": 60}],
                         "protect": {"radius": 3, "anchors": "faces"}}
    r = validate_project(p)
    assert not r["valid"] and any("anchors" in e for e in r["errors"])
    p["optimization"]["protect"] = {"radius": 3}
    assert validate_project(p)["valid"]


def test_point_load_stress_feasible_only_with_protection(tmp_path):
    """L-bracket with the force on a 1 mm edge (a point load): the stress there is singular. Without
    protection the stress limit cannot be met; with the default protection it is met outside the
    protected region, which stays solid."""
    base = _lbracket(pad=1.0, h=5.0)
    opt = {"type": "topology", "objective": "volume", "constraints": [{"type": "stress", "limit": 60}],
           "rmin": 10.0, "adaptive": False, "outer": 4, "retry": False}
    off = run_project({**base, "optimization": {**opt, "protect": False}}, str(tmp_path / "off"), verbose=False)
    on = run_project({**base, "optimization": opt}, str(tmp_path / "on"), verbose=False)
    ro, rn = off["results"], on["results"]
    assert not ro["feasible"] and ro["max_von_mises"] > 90
    assert "protected_regions" not in ro
    pr = rn["protected_regions"]
    assert pr["radius"] == pytest.approx(7.5) and pr["n_elements"] > 0 and pr["volume_fraction"] < 0.02
    assert rn["feasible"] and rn["max_von_mises"] <= 60 * 1.05
    assert rn["max_von_mises_all"] > rn["max_von_mises"]


def test_compliance_runs_unchanged_by_default(tmp_path):
    p = {**_lbracket(pad=1.0, h=6.0), "optimization": {"type": "topology", "volfrac": 0.4, "adaptive": False,
                                                          "max_iter": 5}}
    r = run_project(p, str(tmp_path / "c"), verbose=False)["results"]
    assert "protected_regions" not in r
