"""beta^NL of Mead & Verde (2021): the sphere of modes, the bias estimators, beta and the merging of bins."""

import numpy as np
import pytest

from prod_dmo_nbody import cosmology, linear
from prod_dmo_nbody.analysis import bnl, spectra
from prod_dmo_nbody.analysis.mesh import Mesh


def field(box=100.0, ng=32, n=20000, seed=4):
    rng = np.random.default_rng(seed)
    pos = np.concatenate([rng.normal(40, 6, (n // 2, 3)), rng.uniform(0, box, (n // 2, 3))]) % box
    return pos, Mesh(box, ng).add(pos).modes()


def test_mesh_size_and_sphere():
    assert bnl.mesh_size(100.0, 64) == 64 and bnl.mesh_size(100.0, 1000) == 96 and bnl.mesh_size(2000.0, 4000) == 512
    box, ng = 100.0, 32
    pos, d = field(box, ng)
    sm = bnl.SphereModes(box, ng)
    assert sm.nsh == int(np.floor(ng / 4 - 0.5)) == 7
    sp = spectra.shells(d, box, ng)
    np.testing.assert_allclose(sm.power(sm.extract(d)), sp.pk[: sm.nsh], rtol=1e-12)
    np.testing.assert_allclose(sm.k, sp.k[: sm.nsh], rtol=1e-12)
    np.testing.assert_allclose(sm.n_modes, sp.n_modes[: sm.nsh])
    np.testing.assert_allclose(sm.from_mesh(d), sm.extract(d))
    idx, vals = spectra.low_modes(d, box, ng, 0.3)
    got, n_hit = bnl.SphereModes(box, ng).from_list(idx, vals)
    inside = sm.kabs <= 0.3 + 1e-12
    assert n_hit == int(inside.sum()) and np.allclose(got[inside], sm.extract(d)[inside], rtol=1e-6, atol=1e-3)
    assert np.all(got[~inside] == 0)
    flat = sm.average(lambda k: np.ones_like(k))
    np.testing.assert_allclose(flat, 1.0)


def test_estimators_and_beta():
    pk = np.array([100.0, 80.0, 60.0])
    n = np.array([10.0, 20.0, 30.0])
    low = np.array([True, True, False])
    b, e = bnl.bias_auto(4 * pk + 5.0, 5.0, pk, n, low)
    assert b == pytest.approx(2.0) and e > 0
    assert np.isnan(bnl.bias_auto(pk, 200.0, pk, n, low)[0])
    rng = np.random.default_rng(0)
    x = rng.normal(size=500) + 1j * rng.normal(size=500)
    w = np.ones(500)
    mask = np.ones(500, bool)
    b, e = bnl.bias_cross(1.7 * x, x, w, mask)
    assert b == pytest.approx(1.7) and e == pytest.approx(0.0, abs=1e-12)
    assert np.isnan(bnl.bias_cross(x, np.zeros(500), w, mask)[0])
    bb = np.array([1.5, 2.5])
    shot = np.array([10.0, 20.0])
    p_hh = bb[:, None, None] * bb[None, :, None] * pk[None, None, :] + np.diag(shot)[:, :, None] * np.eye(2)[:, :, None]
    beta, err = bnl.beta_of(p_hh, shot, bb, pk, n)
    np.testing.assert_allclose(beta, 0.0, atol=1e-12)
    assert err.shape == (2, 2, 3) and np.all(err > 0)
    merged, na = bnl.merge(p_hh, [100, 300], [[0, 1]])
    expect = (100**2 * p_hh[0, 0] + 2 * 100 * 300 * p_hh[0, 1] + 300**2 * p_hh[1, 1]) / 400**2
    assert na.tolist() == [400.0] and np.allclose(merged[0, 0], expect)


def test_matter_as_its_own_tracer():
    box, n_run, om = 200.0, 32, 0.3089
    pos, d = field(box, n_run, n=30000)
    k = np.logspace(-4, 2, 500)
    pk = k / (1 + (k / 0.02) ** 2.6)
    pk *= (0.8 / linear.sigma_r(k, pk, 8.0)[0]) ** 2
    m = np.full(len(pos), 1e13)
    g = bnl.products(box=box, n_run=n_run, a=1.0, omega_m=om, particle_mass=1e10, pos=pos, masses={"200m": m},
                     d_m=d, plin=(k, pk))
    assert [x.path for x in g] == ["bnl/200m", "bnl/sigma"] and all(x.problems() == [] for x in g)
    bn = g[0].data
    i = int(np.flatnonzero(bn["n_halos"].data)[0])
    assert bn["n_halos"].data[i] == len(pos)
    nu = 1.686 / bnl.sigma_of_m(k, pk, om, 1e13)[0]
    assert bn["nu_edges"].data[i] <= nu < bn["nu_edges"].data[i + 1] and bn["nu_mean"].data[i] == pytest.approx(nu)
    np.testing.assert_allclose(bn["p_hm"].data[i], bn["p_mm"].data, rtol=1e-12)
    np.testing.assert_allclose(bn["p_hh"].data[i, i], bn["p_mm"].data, rtol=1e-12)
    assert bn["b_hm"].data[i] == pytest.approx(1.0) and np.isnan(bn["b_ic"].data[i]) and g[0].attrs["n_low"] == 0
    assert g[1].attrs["growth"] == pytest.approx(1.0)
    assert g[1].data["sigma"].data[0] > g[1].data["sigma"].data[-1]
    r = cosmology.radius(1e13, "200m", 1.0, om)
    assert bn["r_mean"].data[i] == pytest.approx(r)
    init = {"a": 0.5, "index": spectra.low_modes(d, box, n_run, 0.4)[0],
            "delta": spectra.low_modes(d, box, n_run, 0.4)[1] / cosmology.growth_factor(1.0, om)
            * cosmology.growth_factor(0.5, om), "k": np.linspace(0.01, 1, 100), "pk": np.full(100, 50.0)}
    g2 = bnl.products(box=box, n_run=n_run, a=1.0, omega_m=om, particle_mass=1e10, pos=pos, masses={"200m": m},
                      d_m=d, plin=(k, pk), initial=init)
    bn2 = g2[0].data
    assert g2[0].attrs["n_low"] == 7 and bn2["b_ic"].data[i] == pytest.approx(1.0, rel=1e-5)
    gr = cosmology.growth_factor(1.0, om) / cosmology.growth_factor(0.5, om)
    np.testing.assert_allclose(bn2["p_lin_box"].data, 50.0 * gr**2)
    assert g2[0].problems() == []
