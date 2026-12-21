# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Issue 20: the smooth STEP of a 3D design is made of smooth fitted faces (not facets), is one
closed solid of the right volume and can be meshed again."""
import numpy as np
import pytest

from adaptosop import mesh as M
from adaptosop.export import ExportOptions, export_design, step_volume
from adaptosop.subdivision import loop_subdivide, refine_surface


def _seg_dist(P, a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    t = np.clip((P - a) @ (b - a) / ((b - a) @ (b - a)), 0, 1)
    return np.linalg.norm(P - a - t[:, None] * (b - a), axis=1)


def strut_design(nx=20):
    """A plate with a hole on the face x = 0 of the domain and two struts meeting at x = 1.9:
    planar faces with a hole, curved struts and a junction, like a topology result."""
    m = M.structured_hex(nx, nx // 2, nx // 2, 2.0, 1.0, 1.0)
    c = m.centroids()
    plate = (c[:, 0] < 0.25) & (np.linalg.norm(c[:, 1:] - [0.5, 0.5], axis=1) > 0.2)
    s1 = _seg_dist(c, [0.2, 0.15, 0.2], [1.9, 0.5, 0.5]) < 0.14
    s2 = _seg_dist(c, [0.2, 0.85, 0.8], [1.9, 0.5, 0.5]) < 0.14
    return m, np.where(plate | s1 | s2, 1.0, 1e-3)


def test_loop_subdivision_keeps_the_surface_closed():
    m = M.structured_hex(6, 6, 6, 1.0, 1.0, 1.0)
    from adaptosop.export import design_surface, mesh_volume, surface_check
    c = m.centroids()
    x = np.where(np.linalg.norm(c - 0.5, axis=1) < 0.4, 1.0, 1e-3)
    V, F, info = design_surface(m, x, ExportOptions(smooth=5))
    planar = np.asarray(info["on_boundary"], bool)[F].all(axis=1)
    V1, F1, p1 = loop_subdivide(V, F, planar)
    assert len(F1) == 4 * len(F) and p1.sum() == 4 * planar.sum()
    chk = surface_check(F1)
    assert chk["closed"] and chk["oriented"]
    V2, F2, _ = refine_surface(V, F, planar)
    assert abs(mesh_volume(V2, F2) / mesh_volume(V, F) - 1) < 1e-3       # the volume is restored


@pytest.mark.slow
def test_smooth_step_has_fitted_faces_and_meshes(tmp_path):
    m, x = strut_design()
    r = export_design(m, x, str(tmp_path / "design"), ExportOptions())
    s = r.step_info
    assert r.curves == "smooth", s
    # smooth fitted B-spline faces, far fewer than the triangles of the surface
    assert s["n_fitted"] > 0.8 * s["n_faces"] and s["n_faces"] < r.n_triangles / 100
    # the plate on the domain face is one plane face with a hole (plus the small faces where the
    # struts cut the domain faces), not many pieces
    assert s["n_planar"] <= 8
    assert s["deviation_max"] < 0.5
    assert s["mesh_check"]["ok"]                       # re-meshable with tetrahedra
    assert abs(step_volume(r.files["step"]) / r.volume - 1) < 0.01
