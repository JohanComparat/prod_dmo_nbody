import numpy as np
import pytest

from prod_dmo_nbody import linear
from prod_dmo_nbody.suite import spec


def test_tophat_window_limits():
    assert linear.tophat(0.0) == 1.0
    assert linear.tophat(1e-4) == pytest.approx(1 - 1e-9, rel=1e-12)
    x = 4.4934094579  # first zero of sin x - x cos x
    assert linear.tophat(x) == pytest.approx(0.0, abs=1e-9)
    assert linear.tophat(1.0) == pytest.approx(3 * (np.sin(1) - np.cos(1)), rel=1e-12)


def test_sigma_r_scales_as_a_power_law():
    k = np.geomspace(1e-6, 1e6, 20000)
    n = -1.5
    pk = k**n
    s = linear.sigma_r(k, pk, [4.0, 8.0])
    assert s[1] / s[0] == pytest.approx(2.0 ** (-(n + 3) / 2), rel=1e-6)


def test_ngenic_table_round_trip():
    k = np.geomspace(1e-3, 10, 50)
    pk = 1e4 * k / (1 + (k / 0.02) ** 2.5)
    text = linear.ngenic_table(k, pk)
    assert len(text.splitlines()) == 50
    k2, pk2 = linear.read_ngenic_table(text)
    assert k2 == pytest.approx(k, rel=1e-7) and pk2 == pytest.approx(pk, rel=1e-7)
    first = text.splitlines()[0].split()
    assert float(first[1]) == pytest.approx(np.log10(1e-9 * 1e4 * 1e-3 / (1 + 0.05**2.5) / (2 * np.pi**2)), rel=1e-7)


def test_check_sigma8_refuses_a_difference_beyond_the_tolerance():
    cosmo = {"id": "c99", "sigma8": 0.8}
    lin = linear.LinearPower(np.ones(2), np.ones(2), 0.8004, "x")
    assert linear.check_sigma8(lin, cosmo) == pytest.approx(5e-4)
    with pytest.raises(ValueError, match=r"cosmology c99: CAMB sigma8 = 0.802000 differs from the frozen 0.800000"):
        linear.check_sigma8(linear.LinearPower(np.ones(2), np.ones(2), 0.802, "x"), cosmo)


@pytest.mark.slow
def test_camb_power_reproduces_the_frozen_sigma8_and_its_own():
    pytest.importorskip("camb")
    suite = spec.load()
    for cosmo in suite["cosmologies"][:2]:
        lin = linear.camb_power(cosmo)
        assert abs(linear.check_sigma8(lin, cosmo)) < 1e-3
        assert linear.sigma_r(lin.k, lin.pk, 8.0)[0] == pytest.approx(lin.sigma8, rel=2e-3)
        assert lin.k[0] == pytest.approx(linear.KMIN) and lin.k[-1] == pytest.approx(linear.KMAX)


def _table():
    k = np.geomspace(1e-5, 400.0, 2000)
    return k, 2e4 * (k / 0.02) / (1.0 + (k / 0.02) ** 2.8)


def test_sigma_r_in_blocks_equals_one_block_bit_for_bit():
    k, pk = _table()
    r = np.geomspace(1e-3, 1e2, 10_000)  # the smallest k r fall in the small-x branch of tophat
    one = linear.sigma_r(k, pk, r, block=len(r))
    assert np.array_equal(linear.sigma_r(k, pk, r, block=97), one)
    assert np.array_equal(linear.sigma_r(k, pk, r), one)
    f = k[None, :] ** 3 * pk[None, :] * linear.tophat(k[None, :] * r[:, None]) ** 2 / (2.0 * np.pi**2)
    assert np.array_equal(one, np.sqrt(np.sum(0.5 * (f[:, 1:] + f[:, :-1]) * np.diff(np.log(k))[None, :], axis=1)))


def test_sigma_r_memory_does_not_grow_with_the_radii():
    """One radius per halo above 50 particles, against a table of 2 000 k: 200 000 radii in one block need 3.2 GB
    per array (R27, c00_L2713_N1875)."""
    import tracemalloc

    k, pk = _table()
    r = np.geomspace(0.5, 20.0, 200_000)
    tracemalloc.start()
    linear.sigma_r(k, pk, r)
    peak = tracemalloc.get_traced_memory()[1]
    tracemalloc.stop()
    assert peak < 1e9


def test_sigma_r_of_repeated_radii_equals_each_alone_bit_for_bit():
    """Equal radii are evaluated once (R28): the value of a radius does not depend on the others."""
    k, pk = _table()
    rng = np.random.default_rng(5)
    distinct = rng.uniform(0.05, 30.0, 300)
    which = rng.integers(0, 300, 20_000)  # 20 000 radii, 300 distinct, in no order
    got = linear.sigma_r(k, pk, distinct[which])
    alone = np.array([linear.sigma_r(k, pk, x)[0] for x in distinct])
    assert got.shape == (20_000,) and np.array_equal(got, alone[which])
