import numpy as np
import pytest

from prod_dmo_nbody import cosmology
from prod_dmo_nbody.suite import outputs


def test_132_outputs_from_z49_to_z0():
    a = outputs.output_times()
    assert len(a) == 132
    assert a[0] == pytest.approx(0.02) and a[1] == pytest.approx(1 / 6, abs=1e-6) and a[-1] == 1.0
    assert np.all(np.diff(a) > 0)


def test_outputs_are_at_most_100_myr_and_at_least_50_myr_apart():
    t = 1e3 * cosmology.cosmic_time(outputs.output_times()[1:])
    dt = np.diff(t)
    assert dt.max() <= outputs.DT_OUTPUT_MYR * (1 + 1e-4)
    assert dt.min() >= 0.5 * outputs.DT_OUTPUT_MYR


def test_special_redshifts_are_reached_exactly():
    a = outputs.output_times()
    for z in outputs.KEEP_Z:
        target = outputs.A_UCHUU if z == 0.25 else 1 / (1 + z)
        assert np.min(abs(a - round(target, 6))) == 0.0


def test_max_timestep_is_below_the_smallest_output_spacing():
    a = outputs.output_times()
    step = outputs.max_timestep(a)
    assert step == 0.006
    assert step < np.diff(np.log(a[1:])).min()


def test_cosmic_time_and_scale_factor_are_inverse():
    a = np.array([0.02, 0.3, 1.0])
    assert cosmology.scale_factor(cosmology.cosmic_time(a)) == pytest.approx(a, rel=1e-12)
    assert 13.7 < float(cosmology.cosmic_time(1.0)) < 13.9  # age of the Planck 2015 universe, Gyr
