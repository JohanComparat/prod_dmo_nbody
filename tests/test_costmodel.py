import math

import pytest

from prod_dmo_nbody import costmodel

BENCH = {"cores": 192,
         "single": [{"ng": 752, "threads": 1, "total_s": 13.0}, {"ng": 752, "threads": 192, "total_s": 0.76}],
         "concurrent": [{"ng": 752, "procs": 16, "s_per_mesh": 0.19}]}
PLANCK = {"id": "c00", "omega_m": 0.3089, "omega_b": 0.0486, "h": 0.6774, "n_s": 0.9667, "sigma8": 0.8159}


def test_mesh_times_scale_as_ng3_log_ng():
    t = costmodel.MeshTimes(BENCH)
    assert t.one(752, 1) == pytest.approx(13.0) and t.per_mesh(752, 16) == pytest.approx(0.19)
    assert t.one(1024, 192) == pytest.approx(0.76 * 1024**3 * math.log(1024) / (752**3 * math.log(752)))


def test_output_wall_of_each_layout():
    t = costmodel.MeshTimes(BENCH)
    m = {"spectra": (100, 752), "bnl": (0, 752)}
    assert costmodel.output_wall(m, t, 1, "serial") == pytest.approx(1300.0)
    assert costmodel.output_wall(m, t, 1, "threads", fixed_s=10.0) == pytest.approx(86.0)
    assert costmodel.output_wall(m, t, 4, "distributed", procs=16) == pytest.approx(25 * 0.19)
    with pytest.raises(ValueError, match="is not one of"):
        costmodel.output_wall(m, t, 1, "gpu")


def test_halo_bins_grow_with_volume_and_fall_with_redshift():
    small = costmodel.adaptive_bins(0.0, PLANCK, 200.0**3, 1e12)
    big = costmodel.adaptive_bins(0.0, PLANCK, 480.0**3, 1e12)
    early = costmodel.adaptive_bins(3.0, PLANCK, 480.0**3, 1e12)
    assert 0 < early < big and small < big
    assert costmodel.adaptive_bins(0.0, PLANCK, 10.0**3, 1e15) == 0  # no halo above the cut
    n = costmodel.expected_counts([1e13, 1e14, 1e15], 0.0, PLANCK, 1e9)
    assert n[0] > n[1] > 0
