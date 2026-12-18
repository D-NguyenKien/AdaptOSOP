# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Advice and volume relaxation for infeasible runs (optimization.on_infeasible, adaptosop.remedy)."""
import pytest

from adaptosop import remedy
from adaptosop.workflow import run_project, validate_project


def _lbracket(**opt):
    o = {"type": "topology", "rmin": 10.0, "adaptive": False, "outer": 3, "passive_solid": ["pad"],
         "constraints": [{"type": "volume", "limit": 0.3}, {"type": "stress", "limit": 60}], **opt}
    return {"name": "lb", "geometry": {"type": "l_bracket", "L": 100, "a": 40, "pad": 8}, "mesh": {"h": 5.0},
            "material": {"E": 70000, "nu": 0.3}, "boundary_conditions": [{"set": "top", "components": [0, 1]}],
            "loads": [{"type": "force", "set": "load", "vector": [0, -100]}], "optimization": o}


def test_mode_and_validation():
    assert remedy.mode({}) == "suggest"
    with pytest.raises(ValueError):
        remedy.mode({"on_infeasible": "ignore"})
    r = validate_project(_lbracket(on_infeasible="ignore"))
    assert not r["valid"]
    assert validate_project(_lbracket(on_infeasible="relax_volume"))["valid"]


def test_applicable():
    assert remedy.applicable(_lbracket())
    assert not remedy.applicable(_lbracket(objective="volume", constraints=[{"type": "stress", "limit": 60}]))
    assert not remedy.applicable(_lbracket(constraints=[{"type": "volume", "limit": 0.3}]))
    p = _lbracket()
    p["optimization"]["method"] = "beso"
    assert not remedy.applicable(p)


def test_companion_and_relaxed_projects():
    p = _lbracket(export=True)
    c = remedy.companion_project(p)["optimization"]
    assert c["objective"] == "volume" and c["constraints"] == [{"type": "stress", "limit": 60}]
    assert c["adaptive"] is False and c["retry"] == 0 and "export" not in c and c["passive_solid"] == ["pad"]
    q = remedy.relaxed_project(p, 0.45)
    assert q["optimization"]["constraints"][0]["limit"] == 0.45 and p["optimization"]["constraints"][0]["limit"] == 0.3
    v = remedy.relaxed_project({"optimization": {"volfrac": 0.3}}, 0.4)
    assert v["optimization"]["volfrac"] == 0.4


def test_remedies_text():
    p = _lbracket()
    res = {"constraints": [{"type": "volume", "limit": 0.3, "value": 0.3, "satisfied": True},
                           {"type": "stress", "limit": 40, "value": 70.0, "satisfied": False}]}
    need = {"volume": 0.5, "feasible": True, "constraints": [{"type": "stress"}], "time_s": 1.0}
    out = remedy.remedies(p, res, need)
    assert out["suggested_volume_limit"] == pytest.approx(0.525) and out["infeasible_by_construction"]
    assert "0.525" in out["options"][0] and "73.5" in out["options"][1]
    out = remedy.remedies(p, res, need, relaxed=0.525)
    assert out["options"][0].startswith("AdaptOSOP raised the volume limit from 0.3 to 0.525")
    out = remedy.remedies(p, res, {**need, "feasible": False})
    assert out["infeasible_by_construction"] and "minimum-volume design does not meet" in out["options"][0]


def test_infeasible_run_gets_volume_advice(tmp_path):
    """Compliance at V = 0.3 with a stress limit that needs more material: the run ends infeasible,
    the retries are skipped and the advice names the volume needed; 'relax_volume' returns a
    feasible design with the raised limit."""
    s = run_project(_lbracket(), str(tmp_path / "s"), verbose=False)
    r = s["results"]
    assert not r["feasible"]
    rm = r["remedy"]
    assert rm["infeasible_by_construction"] and 0.45 < rm["volume_needed"] < 0.7
    assert len(r["attempts"]) == 1                          # retries skipped
    assert "volume limit" in r["diagnosis"]["advice"]
    s = run_project(_lbracket(on_infeasible="relax_volume"), str(tmp_path / "r"), verbose=False)
    r = s["results"]
    assert r["feasible"] and r["relaxed_volume_limit"]["from"] == 0.3
    assert r["relaxed_volume_limit"]["to"] == pytest.approx(rm["suggested_volume_limit"], abs=0.02)
    assert r["volume_fraction"] <= r["relaxed_volume_limit"]["to"] * 1.001
