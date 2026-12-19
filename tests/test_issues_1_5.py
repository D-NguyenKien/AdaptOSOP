"""Fixes for GitHub issues #1-#5 (stopping test, cad_file split, stress of the design,
adaptive history, load resultants)."""
import json

import numpy as np
import pytest

from adaptosop.workflow import run_project, validate_project


def _cantilever(**opt):
    return {
        "name": "cantilever",
        "geometry": {"type": "rectangle", "L": 60, "H": 20, "split": [[55, 20, 60, 20]],
                     "groups": {"load": {"bbox": [55, 20, 0, 60, 20, 0]}}},
        "mesh": {"h": 2.0},
        "material": {"E": 210000, "nu": 0.3, "thickness": 10.0},
        "boundary_conditions": [{"set": "left", "components": [0, 1]}],
        "loads": [{"type": "pressure", "set": "load", "value": 10.0}],
        "optimization": {"type": "topology", "volfrac": 0.4, "rmin": 3.0, **opt},
    }


def test_stationary_compliance_stops_without_projection_and_full_adaptive_history(tmp_path):
    p = _cantilever(max_iter=200, adaptive={"cycles": 1, "iters_per_cycle": 15, "final_iters": 200,
                                            "h_min": 1.0, "h_max": 3.0})
    r = run_project(p, str(tmp_path), verbose=False)["results"]
    # issue 1: the ctol test also applies without projection
    assert r["converged"] and r["stop_reason"] in ("ctol", "tol")
    assert r["iterations_final_cycle"] < 200
    # issue 4: history and iteration count cover every mesh cycle
    assert r["iterations"] == len(r["history"]) == 15 + r["iterations_final_cycle"]
    assert [h["cycle"] for h in r["history"]] == [0] * 15 + [1] * r["iterations_final_cycle"]
    assert all(h["n_elements"] > 0 for h in r["history"])
    saved = json.loads((tmp_path / "results.json").read_text())["results"]
    assert saved["iterations"] == r["iterations"]


def test_design_stress_written(tmp_path):
    # issue 3: von Mises of the solid material in the optimized design
    r = run_project(_cantilever(max_iter=30, adaptive=False), str(tmp_path), verbose=False)["results"]
    assert 0 < r["von_mises_solid_p99"] <= r["max_von_mises_solid"]
    text = (tmp_path / "results.vtu").read_text(errors="ignore")
    assert 'Name="von_mises_solid"' in text and 'Name="von_mises_solid_nodal"' in text


def test_load_resultant_scales_with_thickness():
    # issue 5: in 2D the resultant of a pressure is p x length x thickness
    p = _cantilever()
    p.pop("optimization")
    v = validate_project(p)
    assert v["valid"]
    assert np.allclose(v["load_resultants"][0]["resultant"], [0, -500.0])
    p["material"]["thickness"] = 4.0
    assert np.allclose(validate_project(p)["load_resultants"][0]["resultant"], [0, -200.0])


@pytest.fixture
def plate_brep(tmp_path):
    from adaptosop._gmsh import gmsh
    gmsh.initialize()
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.model.add("plate")
        gmsh.model.occ.addRectangle(0, 0, 0, 60, 20)
        gmsh.model.occ.synchronize()
        path = str(tmp_path / "plate.brep")
        gmsh.write(path)
    finally:
        gmsh.finalize()
    return path


def test_cad_file_split_and_empty_group(plate_brep):
    # issue 2: split works for cad_file; an empty group is reported where it is defined
    p = _cantilever()
    p.pop("optimization")
    p["geometry"] = {"type": "cad_file", "path": plate_brep, "split": [[55, 20, 60, 20]],
                     "groups": {"left": {"bbox": [0, 0, 0, 0, 20, 0]},
                                "load": {"bbox": [55, 20, 0, 60, 20, 0]}}}
    v = validate_project(p)
    assert v["valid"], v["errors"]
    assert np.allclose(v["load_resultants"][0]["resultant"], [0, -500.0])
    del p["geometry"]["split"]
    v = validate_project(p)
    assert not v["valid"] and "group 'load' matched no boundary curve" in v["errors"][0]
    assert "split" in v["errors"][0]


def test_unused_geometry_key_warning():
    p = _cantilever()
    p.pop("optimization")
    p["geometry"]["R"] = 3
    v = validate_project(p)
    assert v["valid"] and any("does not use 'R'" in w for w in v["warnings"])
