import numpy as np
import pytest

from prod_dmo_nbody.analysis import design as D


def test_omega_m_z_limits():
    assert D.omega_m_z(0.0, 0.3) == pytest.approx(0.3)
    assert D.omega_m_z(1.0, 0.3) == pytest.approx(2.4 / 3.1)
    assert D.growth_rate(1e4, 0.3) == pytest.approx(1.0, abs=1e-9)
    assert D.growth_rate(0.0, 0.3) == pytest.approx(0.3**0.55)


def test_n_eff_of_a_power_law():
    """sigma ~ R^-(n+3)/2 gives d ln nu / d ln M = (n + 3) / 6."""
    assert D.n_eff((-1.5 + 3.0) / 6.0) == pytest.approx(-1.5)


def rows(seed=1, n_groups=8, per=5):
    rng = np.random.default_rng(seed)
    a = np.repeat(rng.uniform(-1, 1, (n_groups, 2)), per, axis=0) + 0.05 * rng.standard_normal((n_groups * per, 2))
    groups = np.repeat([f"c{i:02d}" for i in range(n_groups)], per)
    return a, groups


def test_fit_and_leave_one_out_of_an_exact_model():
    a, groups = rows()
    g = np.array([0.2, -0.1])
    y, e = a @ g, np.full(len(a), 0.01)
    assert D.fit(a, y, e) == pytest.approx(g)
    loo = D.leave_one_out(a, y, e, groups)
    assert len(loo) == 8 and D.rms(loo) < 1e-12


def test_held_out_sees_a_missing_term():
    a, groups = rows()
    y = a @ np.array([0.2, -0.1]) + 0.3 * a[:, 0] ** 2
    res = D.held_out(a, y, np.full(len(a), 0.01), groups, ["c00", "c01", "c02"])
    assert set(res) == {f"c{i:02d}" for i in range(3, 8)} and D.rms(res) > 0.01
    with pytest.raises(ValueError, match="the 1 groups kept do not determine 2 coefficients"):
        D.held_out(np.repeat(a[::5], 5, axis=0), y, np.full(len(a), 0.01), groups, ["c00"])


def test_by_group_weights_and_rms():
    m = D.by_group(["a", "a", "b"], [1.0, 3.0, -2.0], [1.0, 1.0, 0.5])
    assert m == {"a": pytest.approx(2.0), "b": pytest.approx(-2.0)}
    assert D.rms(m) == pytest.approx(2.0) and np.isnan(D.rms([]))


def test_greedy_takes_the_extremes_first():
    x = np.array([[0.1, 0.0], [1.0, 0.0], [0.0, 0.9], [0.5, 0.5], [-1.1, 0.0]])
    assert D.greedy(x, 2) == [4, 2]
    assert len(set(D.greedy(x, 5))) == 5
    with pytest.raises(ValueError, match="greedy needs 0 < k <= 5, got 6"):
        D.greedy(x, 6)
