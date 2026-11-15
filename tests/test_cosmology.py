import numpy as np
import pytest
from scipy.integrate import quad

from prod_dmo_nbody import cosmology


@pytest.mark.parametrize("om", [0.24, 0.3089, 0.40])
def test_growth_factor_equals_the_growing_mode_integral(om):
    e = lambda a: np.sqrt(om / a**3 + 1 - om)  # noqa: E731
    d = lambda a: e(a) * quad(lambda x: 1 / (x * e(x)) ** 3, 0, a, epsabs=0, epsrel=1e-13)[0]  # noqa: E731
    for a in (0.02, 0.2, 0.5, 0.8):
        assert cosmology.growth_factor(a, om) == pytest.approx(d(a) / d(1.0), rel=1e-10)
    assert cosmology.growth_factor(1.0, om) == 1.0


def test_growth_is_proportional_to_a_in_matter_domination():
    a = np.array([1e-4, 2e-4])
    d = cosmology.growth_factor(a)
    assert d[1] / d[0] == pytest.approx(2.0, rel=1e-6)


def test_comoving_distance_equals_the_integral_and_inverts():
    om = cosmology.OMEGA_M
    ref = 2997.92458 * quad(lambda z: 1 / np.sqrt(om * (1 + z) ** 3 + 1 - om), 0, 1.0, epsrel=1e-13)[0]
    assert cosmology.comoving_distance(1.0)[0] == pytest.approx(ref, rel=1e-8)
    assert cosmology.comoving_distance(1.0)[0] == pytest.approx(2300.5933, rel=1e-6)  # colossus, no radiation
    z = np.array([0.1, 0.61, 1.43, 2.0])
    assert cosmology.redshift_at_distance(cosmology.comoving_distance(z)) == pytest.approx(z, abs=1e-6)
