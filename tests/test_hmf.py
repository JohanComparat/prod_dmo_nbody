import numpy as np
import pytest

from prod_dmo_nbody.analysis import hmf


def test_histograms_add_and_give_dn_dlnm():
    rng = np.random.default_rng(0)
    m = 10 ** rng.uniform(12, 14, 100000)  # uniform in ln M: dn/dln M flat
    edges = 10.0 ** np.arange(12, 14.01, 0.5)
    c_all, s_all = hmf.histogram(m, edges)
    parts = [hmf.histogram(p, edges) for p in np.array_split(m, 7)]
    assert np.array_equal(sum(p[0] for p in parts), c_all)
    assert sum(p[1] for p in parts) == pytest.approx(s_all, rel=1e-12)
    dn, err, mean = hmf.finish(c_all, s_all, edges, 1e6)
    expect = 1e5 / (1e6 * 2 * np.log(10))
    assert dn == pytest.approx(np.full(4, expect), rel=0.02)
    assert err == pytest.approx(np.sqrt(c_all) / (1e6 * 0.5 * np.log(10)))
    assert np.all((mean > edges[:-1]) & (mean < edges[1:]))


def test_empty_bins_and_outliers():
    edges = np.array([1e12, 1e13, 1e14])
    c, s = hmf.histogram([5e12, 2e15, 1e11], edges)
    assert c.tolist() == [1, 0] and s.tolist() == [5e12, 0.0]
    dn, err, mean = hmf.finish(c, s, edges, 1.0)
    assert dn[1] == 0.0 and err[1] == 0.0 and np.isnan(mean[1])
    g = hmf.group("500c", c, s, edges, 1.0, 1e9)
    assert g.path == "hmf/500c" and g.problems() == []


def test_default_edges():
    assert len(hmf.MASS_EDGES) == 71 and hmf.MASS_EDGES[0] == 1e9 and hmf.MASS_EDGES[-1] == 1e16
