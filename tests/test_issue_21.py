# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Issue #21: verification record - density filter of the reference codes, top88 reproduced
iteration by iteration, NAFEMS benchmarks on one mesh each, CalculiX cross-checks."""
import numpy as np
import pytest

from adaptosop import mesh as M
from adaptosop.benchmarks import crosscode_benchmarks as X
from adaptosop.benchmarks import nafems_benchmarks as N
from adaptosop.io import ccx_available
from adaptosop.model import DirichletBC, LoadCase, Material, NodalLoad
from adaptosop.opt.topology import SIMPOptions, filter_matrix, run_simp


def test_filter_weights_are_those_of_top88():
    """Weights max(0, rmin - distance), the element itself once (it was counted twice before 0.24.1)."""
    m = M.structured_quad(6, 4, 6.0, 4.0)
    W = filter_matrix(m, 1.5).toarray()
    c = m.centroids()
    D = np.linalg.norm(c[:, None] - c[None], axis=2)
    H = np.maximum(0.0, 1.5 - D)
    assert np.allclose(W, H / H.sum(1, keepdims=True), atol=1e-14)
    i = np.argmin(np.linalg.norm(c - [2.5, 1.5], axis=1))       # interior element: 1.5 : 0.5 (x4) : ~0.086 (x4)
    assert W[i, i] / W[i][np.isclose(D[i], 1.0)][0] == pytest.approx(3.0)


@pytest.mark.parametrize("name", ["top88_mbb_60x20_sensitivity", "top88_mbb_60x20_density"])
def test_top88_reproduced_iteration_by_iteration(name):
    case = X._reference()["cases"][name]
    prob = X.mbb_top88(case["nelx"], case["nely"])
    out = X._compare(prob, case, "top88")
    assert out["iterations"] == out["iterations_reference"] == out["identical_iterations"]
    assert out["max_density_diff"] < 1e-6
    fine = X._compare(prob, case, "fine")
    assert abs(fine["compliance_rel_diff"]) < 1e-3


def test_oc_bisection_option():
    with pytest.raises(ValueError):
        SIMPOptions(oc_bisection="nope")


def test_top3d_first_iterations_identical():
    case = X._reference()["cases"]["top3d_cantilever_30x10x2"]
    prob = X.cantilever_top3d(case["nelx"], case["nely"], case["nelz"])
    opts = SIMPOptions(volfrac=0.3, penal=3.0, rmin=1.5, max_iter=10, ctol=0.0, oc_bisection="top88")
    r = run_simp(prob, opts)
    c = np.array([h["compliance"] for h in r.history])
    assert np.allclose(c, np.asarray(case["history"])[:10, 0], rtol=1e-8)


def test_nafems_le1_quad8():
    row = N.le1_solve("quad8", 16)
    assert abs(row["error"]) < 0.005                    # 92.7 MPa at D


def test_nafems_le11_hex20():
    row = N.le11_solve("hex20", 1)
    assert abs(row["error"]) < 0.02                     # -105 MPa at A


def test_nafems_fv32_quad8():
    row = N.fv32_solve("quad8", 8)
    assert row["error"] < 0.005                         # six frequencies


@pytest.mark.skipif(not ccx_available(), reason="CalculiX (ccx) not installed")
def test_calculix_modal_buckling_heat_on_hex20_column():
    col = X.column_hex20(2)
    steel = Material(E=210000.0, nu=0.3, rho=7.85e-9, k=50.0)
    base = np.flatnonzero(np.isclose(col.nodes[:, 2], 0.0))
    top = np.flatnonzero(np.isclose(col.nodes[:, 2], col.nodes[:, 2].max()))
    lc = LoadCase([DirichletBC(base, (0, 1, 2))], [NodalLoad(top, np.array([0.0, 0.0, -1000.0]))])
    assert X.modal_pair(col, steel, lc, 4)["max_rel_diff"] < 1e-5
    assert X.buckling_pair(col, steel, lc, 2)["max_rel_diff"] < 1e-5
    assert X.static_pair(col, steel, lc)["compliance_rel_diff"] < 1e-5
    zmax = col.nodes[:, 2].max()
    hc = X.ThermalCase([X.FixedTemperature(base, 20.0)],
                       [X.HeatFlux(X._boundary_facets(col, lambda x: np.isclose(x[..., 2], zmax)), 0.5),
                        X.Convection(X._boundary_facets(col, lambda x: np.isclose(x[..., 0], 0.0)), 1e-3, 20.0)])
    assert X.heat_pair(col, steel, hc)["max_rel_diff"] < 2e-5


def test_gradient_check_takes_the_smallest_error_over_steps():
    """Issue #18: several finite-difference steps, the smallest error per derivative counts."""
    from adaptosop.benchmarks.opt_benchmarks import mbb_problem
    from adaptosop.opt.gradient import NLPOptions, nlp_gradient_check
    prob = mbb_problem(12, 4)
    o = NLPOptions(objective="compliance", constraints=[{"type": "volume", "limit": 0.5}], rmin=1.5)
    x = np.random.default_rng(0).uniform(0.3, 0.9, prob.mesh.n_elements)
    e1, e2 = nlp_gradient_check(prob, o, x, h=1e-6), nlp_gradient_check(prob, o, x, h=1e-4)
    both = nlp_gradient_check(prob, o, x, h=(1e-6, 1e-4))
    assert both <= min(e1, e2) + 1e-15 and both < 1e-6
