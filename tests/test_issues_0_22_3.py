# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Fixes in 0.22.3: CAD meshing errors and time limit (#17), early AMG rebuild (#15)."""
import numpy as np
import pytest
import scipy.sparse.linalg as spla

from adaptosop import geometry, mesh as M


def test_empty_volume_mesh_is_reported_clearly():
    with M.gmsh_session():
        groups = geometry.build({"type": "box", "L": 1, "W": 1, "H": 1})
        with pytest.raises(RuntimeError, match="no volume \\(3D\\) elements"):
            M._extract(groups, 3)          # geometry built, nothing meshed


@pytest.fixture(scope="module")
def bracket_step(tmp_path_factory):
    p = str(tmp_path_factory.mktemp("cad") / "bracket.step")
    geometry.export_step({"type": "bracket3d"}, p)
    return p


def test_cad_meshing_in_child_process_matches(bracket_step):
    spec = {"type": "cad_file", "path": bracket_step}
    a = M.generate(spec, h=8.0)                      # default: child process with time limit
    b = M.generate(dict(spec, mesh_timeout=0), h=8.0)  # in this process
    assert a.n_elements == b.n_elements and a.etype == b.etype == "tet4"
    assert np.allclose(a.nodes, b.nodes)
    assert not geometry.unused_keys(dict(spec, mesh_timeout=10))


def test_cad_meshing_time_limit(bracket_step):
    with pytest.raises(RuntimeError, match="did not finish meshing"):
        M.generate({"type": "cad_file", "path": bracket_step, "mesh_timeout": 0.05}, h=2.0)


def test_cad_meshing_error_from_child(tmp_path):
    with pytest.raises(Exception, match="(?i)file|import|not"):
        M.generate({"type": "cad_file", "path": str(tmp_path / "missing.step")}, h=1.0)


def _graph_laplacian(n, w):
    """Weighted graph Laplacian of an n x n x n grid (edge weights w): an SPD model of a
    stiffness matrix whose coefficients jump by orders of magnitude."""
    import scipy.sparse as sp
    idx = np.arange(n ** 3).reshape(n, n, n)
    e = np.concatenate([np.stack([a.ravel(), b.ravel()], 1) for a, b in
                        ((idx[1:], idx[:-1]), (idx[:, 1:], idx[:, :-1]), (idx[:, :, 1:], idx[:, :, :-1]))])
    D = sp.csr_matrix((np.r_[np.ones(len(e)), -np.ones(len(e))],
                       (np.r_[np.arange(len(e)), np.arange(len(e))], np.r_[e[:, 0], e[:, 1]])))
    return (D.T @ sp.diags(w(len(e))) @ D).tocsr()


def test_amg_rebuilds_early_when_matrix_changes_a_lot():
    pytest.importorskip("pyamg")
    from adaptosop.fem.linsolve import LinearSolver
    n = 24
    fixed = np.arange(n * n)                       # one face held
    f = np.zeros(n ** 3)
    f[-n * n:] = 1.0
    free = np.setdiff1d(np.arange(n ** 3), fixed)
    solver = LinearSolver(method="amg", rtol=1e-8)
    rng = np.random.default_rng(0)
    for void in (1e-9, 1e-1, 1e-9, 1e-3):
        K = _graph_laplacian(n, lambda m: np.where(rng.random(m) < 0.5, 1.0, void))
        u = solver.solve(K, f, fixed)
        ud = spla.spsolve(K[free][:, free].tocsc(), f[free])
        assert np.linalg.norm(u[free] - ud) <= 1e-5 * np.linalg.norm(ud)
    assert solver.stats.get("early_rebuilds", 0) >= 1
