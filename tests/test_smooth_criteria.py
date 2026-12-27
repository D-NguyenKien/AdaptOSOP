"""The fixed criteria of the strongly smoothed 2D design (GitHub issue #25): dead-end spikes
are cut off, thin members are measured and reported, a design that meets the criteria
passes."""
import numpy as np
import pytest

from adaptosop import mesh as M
from adaptosop.smooth_design import quality_2d, smooth_design_2d


def _frame(width, spike=False):
    """Two thick horizontal chords joined by a vertical member ``width`` elements wide,
    on a 60 x 40 grid; ``spike``: also a dead-end member 2 elements wide standing on the lower
    chord, as left by a crossing brace that the design does not complete."""
    m = M.structured_quad(60, 40, 60.0, 40.0)
    c = m.centroids()
    x = np.full(len(c), 1e-3)
    x[(c[:, 1] < 8) | (c[:, 1] > 32)] = 1.0
    x[np.abs(c[:, 0] - 30) < 0.5 * width] = 1.0
    if spike:
        x[(np.abs(c[:, 0] - c[:, 1] - 2) < 1.414) & (c[:, 1] > 7) & (c[:, 1] < 20)] = 1.0
    return m, x


def test_a_design_that_meets_the_criteria_passes():
    m, x = _frame(8.0)
    sdz = smooth_design_2d(m, x)
    q = quality_2d(m, x, sdz)
    assert q["warnings"] == [], q["warnings"]
    assert q["design_min_member_at"] is None and q["smoothed_min_member_at"] is None
    assert q["stubs_cut"] == 0 and abs(q["area_ratio"] - 1) < 2e-3


def test_thin_member_is_measured_and_reported():
    m, x = _frame(2.0)                  # two elements wide
    sdz = smooth_design_2d(m, x)
    q = quality_2d(m, x, sdz)
    assert q["design_min_member"] == pytest.approx(2.0, abs=0.4)
    assert abs(q["design_min_member_at"][0] - 30) < 2 and 8 < q["design_min_member_at"][1] < 32
    assert any("thinner than the 2.5" in w for w in q["warnings"])


def test_grey_member_lost_or_thin_is_reported():
    """A grey member two elements wide: at density 0.5 the blending loses it, at 0.6 it keeps
    a sliver of it; both are reported where they are."""
    m, x = _frame(2.0)
    c = m.centroids()
    x[np.abs(c[:, 0] - 30) < 1.0] = 0.5
    q = quality_2d(m, x, smooth_design_2d(m, x))
    assert q["lost"] and abs(q["lost"][0]["at"][0] - 30) < 2 and q["lost"][0]["area"] > 20
    assert any("not in the smoothed design" in w for w in q["warnings"])
    x[np.abs(c[:, 0] - 30) < 1.0] = 0.6
    q = quality_2d(m, x, smooth_design_2d(m, x))
    assert q["smoothed_min_member"] < 1.0 and abs(q["smoothed_min_member_at"][0] - 30) < 2
    assert any("the smoothed design has a member" in w for w in q["warnings"])


def test_dead_end_spike_is_cut_off():
    m, x = _frame(8.0, spike=True)
    sdz = smooth_design_2d(m, x)
    P = np.vstack(sdz.curves)
    # nothing of the spike is left beyond a rounded fillet at its foot
    assert P[(P[:, 0] > 5) & (P[:, 0] < 24) & (P[:, 1] < 30), 1].max() < 11.0
    assert P[(P[:, 0] > 5) & (P[:, 0] < 24) & (P[:, 1] < 30), 1].max() < 11.0
    assert smooth_design_2d(m, x, fair=0).n_parts == 1          # without fairing the stub stays:
    P0 = np.vstack(smooth_design_2d(m, x, fair=0).curves)
    assert P0[(P0[:, 0] > 5) & (P0[:, 0] < 24) & (P0[:, 1] < 30), 1].max() > 15.0
    q = quality_2d(m, x, sdz)
    assert q["stubs_cut"] >= 1
    assert any("dead-end" in w for w in q["warnings"])
