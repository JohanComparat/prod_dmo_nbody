"""The error budget of the suite (prod_dmo_nbody.suite.errors, from the feasibility's scripts/70)."""

import numpy as np
import pytest

from prod_dmo_nbody.suite import errors as E

LOG10M = np.array([11.0, 12.0, 13.0])
WIN = np.array([[1e-3, 1.0], [1e-4, 1.5], [1e-5, 2.0]])
SLNC = np.array([0.35, 0.4, 0.35])


def test_a_window_enters_a_box_above_the_cut_at_its_lower_edge():
    # m_p = 1e9: the lower edge 10^10.75 holds 56 particles, 10^11.75 holds 562
    e = E.box_errors(100.0, 1e9, E.ratio_cuts(200), LOG10M, WIN, SLNC, sp=1e6)
    assert np.isnan(e["dn/dM"][0]) and np.isnan(e["b"][0])
    assert e["dn/dM"][1] == pytest.approx(1 / np.sqrt(1e-4 * 1e6))
    assert e["b"][1] == pytest.approx(np.sqrt(1 / (1e-4 * 1e6)) / 1.5)
    assert np.isnan(e["c"]).tolist() == [True, True, False]  # 2 000 particles: from 10^12.75


def test_the_large_scale_sum_is_zero_when_the_box_has_no_mode_below_kmax():
    k = np.geomspace(1e-3, 1.0, 50)
    assert E.large_scale_sum(50.0, k, np.ones_like(k)) == 0.0
    box = 1000.0
    kf = 2 * np.pi / box
    expected = box**3 / (6 * np.pi**2) * (0.1**3 - kf**3)
    assert E.large_scale_sum(box, k, np.ones_like(k)) == pytest.approx(expected, rel=1e-3)


def test_boxes_combine_in_inverse_variance_and_the_ratio_keeps_s_of_two_boxes():
    a = {"b": np.array([0.01, np.nan]), "dn/dM": np.array([0.01, 0.02]), "c": np.array([np.nan, np.nan])}
    b = {"b": np.array([0.01, np.nan]), "dn/dM": np.array([np.nan, 0.02]), "c": np.array([np.nan, np.nan])}
    c = E.combine([a, b])
    assert c["b"][0] == pytest.approx(0.01 / np.sqrt(2))
    assert c["dn/dM"].tolist() == pytest.approx([0.01, 0.02 / np.sqrt(2)])
    assert np.isnan(c["b"][1])
    r, t, tot = E.suite_errors([a], [b], s=0.35)
    assert t["b"][0] == pytest.approx(np.sqrt(2) * 0.35 * 0.01)
    assert tot["b"][0] == pytest.approx(np.hypot(0.01, np.sqrt(2) * 0.35 * 0.01))


def test_a_window_without_a_ratio_box_is_unresolved_not_the_reference_alone():
    a = {"b": np.array([0.01]), "dn/dM": np.array([0.01]), "c": np.array([0.01])}
    b = {"b": np.array([np.nan]), "dn/dM": np.array([0.01]), "c": np.array([0.01])}
    _, _, tot = E.suite_errors([a], [b])
    assert tot["b"][0] == np.inf and np.isfinite(tot["dn/dM"][0])
