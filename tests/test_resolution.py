import numpy as np
import pytest

from prod_dmo_nbody import resolution
from prod_dmo_nbody.analysis.hmf import MASS_EDGES


def test_quantisation_counts_the_integers_of_each_bin():
    m_p = 1e12
    edges = np.array([22.2, 27.9, 35.1]) * m_p
    flat = resolution.quantisation(edges, m_p, 0.0)  # no slope: integers over width
    assert flat == pytest.approx([5 / 5.7, 8 / 7.2])
    q = resolution.quantisation(MASS_EDGES, 1.43e12, 1.9)
    n = np.sqrt(MASS_EDGES[1:] * MASS_EDGES[:-1]) / 1.43e12
    assert np.all(np.abs(q[n > 2000] - 1) < 1e-3)  # many integers per bin: continuous
    assert 0.8 < np.nanmin(q[(n > 18) & (n < 60)]) < 0.9 < 1.1 < np.nanmax(q[(n > 18) & (n < 60)]) < 1.2


def test_local_slope_of_a_power_law():
    lm = np.log(np.sqrt(MASS_EDGES[1:] * MASS_EDGES[:-1]))
    counts = 1e9 * np.exp(-0.9 * lm)  # N_bin ∝ M^(1 - 1.9)
    assert resolution.local_slope(counts, MASS_EDGES) == pytest.approx(np.full(len(counts), 1.9))


def test_fit_recovers_the_model():
    rng = np.random.default_rng(2)
    n = np.tile(np.geomspace(20, 300, 12), 4)
    nu = np.repeat([1.2, 1.6, 2.2, 3.0], 12)
    truth = (0.18, 0.7, 0.3)
    err = np.full(len(n), 0.002)
    s = resolution.model(truth, n, nu) + err * rng.standard_normal(len(n))
    r = resolution.fit(n, nu, s, err)
    assert np.allclose(r["theta"], truth, atol=4 * np.sqrt(np.diag(r["cov"])))
    assert r["dof"] == 45 and r["chi2"] < 80
    r0 = resolution.fit(n, nu, s, err, beta=False)
    assert r0["theta"][2] == 0.0 and r0["chi2"] > r["chi2"] + 100  # beta is needed for these data


def test_ratio_and_the_particles_it_needs():
    theta, cov = (0.18, 0.7, 0.0), np.diag([1e-6, 1e-6, 0.0])
    assert resolution.ratio(theta, 20, 2.0, 20, 2.0) == 1.0
    assert resolution.ratio_err(theta, cov, 20, 2.0, 20, 2.0) == pytest.approx(0.0, abs=1e-9)
    # a cosmology whose particle mass is 1.3 times Planck's: 1/1.3 of the particles at the same mass
    case = {"heavy": lambda n_p: (n_p / 1.3, 2.0, 2.0)}
    req = resolution.required_particles(theta, cov, case, tol=0.01, k_sigma=0.0)
    n = req["n"]
    dev = abs(resolution.ratio(theta, n / 1.3, 2.0, n, 2.0) - 1)
    before = abs(resolution.ratio(theta, n / 1.3 / 1.03, 2.0, n / 1.03, 2.0) - 1)  # the grid point below
    assert req["worst"] == "heavy" and dev <= 0.01 < before
    assert resolution.required_particles(theta, cov, case, tol=1e-6, n_grid=[10, 20])["n"] is None


def test_peak_height_grows_with_mass_and_redshift():
    k = np.geomspace(1e-4, 100, 2000)
    pk = 2e4 * (k / 0.02) / (1 + (k / 0.02) ** 2.6)
    lin = type("P", (), {"k": k, "pk": pk})()
    nu = resolution.peak_height([1e12, 1e14], 1.0, lin, 0.3)
    assert nu[1] > nu[0] > 0 and resolution.peak_height(1e12, 0.5, lin, 0.3) > nu[0]
