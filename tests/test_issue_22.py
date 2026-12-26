# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Issue 22: the nodal von Mises stress of a static analysis keeps the stress gradient inside
quadratic elements (patch recovery), so the bending stress of a beam meshed with tet10 agrees
with beam theory on a coarse mesh."""
import numpy as np

from adaptosop.fem import element_stress, nodal_average, nodal_stress, solve, von_mises
from adaptosop.io import read_vtu
from adaptosop.workflow import build_loadcase_fn, build_material, build_mesh, run_project


def _beam(h):
    # steel beam 1000 x 50 x 100 mm, both ends clamped, 1 MPa on the top face: beam theory gives
    # M = w L^2 / 24 at mid-span (w = 50 N/mm) and sigma = M c / I = 25 MPa on the bottom face
    return {"name": "beam", "geometry": {"type": "box", "L": 1000.0, "W": 50.0, "H": 100.0},
            "mesh": {"h": h, "order": 2}, "material": {"E": 200000.0, "nu": 0.3},
            "boundary_conditions": [{"set": ["xmin", "xmax"], "components": [0, 1, 2]}],
            "loads": [{"type": "pressure", "set": "zmax", "value": 1.0}]}


def test_tet10_bending_stress_at_midspan_matches_beam_theory():
    p = _beam(40.0)
    m, mat = build_mesh(p), build_material(p)
    lc = build_loadcase_fn(p)(m)
    r = solve(m, mat, lc[0] if isinstance(lc, (list, tuple)) else lc)
    i = int(np.argmin(np.linalg.norm(m.nodes - [500.0, 25.0, 0.0], axis=1)))
    assert np.linalg.norm(m.nodes[i] - [500.0, 25.0, 0.0]) < 1e-6
    vm = von_mises(nodal_stress(m, mat, r.u))
    assert abs(vm[i] / 25.0 - 1) < 0.01
    # the average of the centroid stresses (the nodal stress up to 0.23) is 20% low here
    old = nodal_average(m, von_mises(element_stress(m, mat, r.u)))
    assert old[i] < 0.85 * 25.0


def test_static_run_reports_recovered_nodal_stress(tmp_path):
    s = run_project(_beam(40.0), str(tmp_path), verbose=False)
    r = s["results"]
    m, pd, _ = read_vtu(str(tmp_path / "results.vtu"))
    i = int(np.argmin(np.linalg.norm(m.nodes - [500.0, 25.0, 0.0], axis=1)))
    assert abs(pd["von_mises_nodal"][i] / 25.0 - 1) < 0.01
    assert abs(r["max_von_mises"] / float(np.max(pd["von_mises_nodal"])) - 1) < 1e-6     # float32 in the file
    assert r["max_von_mises"] > r["max_von_mises_centroid"]


def test_linear_elements_and_2d_keep_working():
    from adaptosop import mesh as M
    from adaptosop.model import DirichletBC, LoadCase, Material, NodalLoad
    for m in (M.structured_quad(20, 4, 5.0, 1.0), M.structured_hex(10, 2, 2, 5.0, 1.0, 1.0)):
        mat = Material(E=1000.0, nu=0.3)
        X = m.nodes
        clamp = np.flatnonzero(X[:, 0] < 1e-9)
        tip = np.flatnonzero(X[:, 0] > 5 - 1e-9)
        f = np.zeros(m.dim)
        f[1] = -1.0 / len(tip)
        r = solve(m, mat, LoadCase([DirichletBC(clamp, tuple(range(m.dim)))], [NodalLoad(tip, f)]))
        sig = nodal_stress(m, mat, r.u)
        assert sig.shape == (m.n_nodes, 3 if m.dim == 2 else 6) and np.all(np.isfinite(sig))
