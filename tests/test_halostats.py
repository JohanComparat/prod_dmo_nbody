"""Halo statistics: the quadratic bias regression on a field of known b1, b2, bs2, the operators, the tidal
alignment, the subhalo counts and the groups of a sampled output."""

import numpy as np
import pytest

from prod_dmo_nbody import cosmology
from prod_dmo_nbody.analysis import halostats, spectra
from prod_dmo_nbody.io import rockstar


def gaussian_field(box, ng, sigma, seed, kcut=0.15):
    """Return the real field delta(x) on an ng^3 grid and its rfft modes, P = |delta|^2 / V."""
    rng = np.random.default_rng(seed)
    kf = 2 * np.pi / box
    q = np.fft.fftfreq(ng, 1 / ng)
    qz = np.fft.rfftfreq(ng, 1 / ng)
    kk = kf * np.sqrt(q[:, None, None] ** 2 + q[None, :, None] ** 2 + qz[None, None, :] ** 2)
    shape = np.where(kk > 0, (np.maximum(kk, kf) / 0.05) ** -1.5 * np.exp(-((kk / kcut) ** 2)), 0)
    dk = np.sqrt(shape) * (rng.standard_normal(kk.shape) + 1j * rng.standard_normal(kk.shape))
    x = np.fft.irfftn(dk, s=(ng,) * 3, axes=(0, 1, 2))
    x *= sigma / x.std()
    return x, np.fft.rfftn(x) * (box / ng) ** 3


def poisson(rate, box, rng):
    """Return points drawn with the given mean count per cell, uniform within each cell."""
    ng = rate.shape[0]
    n = rng.poisson(np.clip(rate, 0, None)).ravel()
    ijk = np.stack(np.unravel_index(np.repeat(np.arange(ng**3), n), (ng,) * 3), axis=1)
    return (ijk + rng.uniform(0, 1, ijk.shape)) * (box / ng)


def test_ultimate_hosts():
    pos = np.array([[10.0, 10, 10], [10.8, 10, 10], [11.5, 10, 10], [50, 50, 50], [99.9, 50, 50], [0.2, 50, 50]])
    rvir = np.array([1.0, 1.0, 0.1, 0.5, 0.5, 0.1])
    mass = np.array([1e14, 1e13, 1e11, 1e13, 1e12, 1e11])
    up = rockstar.ultimate_hosts(pos, rvir, mass, 100.0)
    # 2 lies inside 1 (not 0), whose distinct halo is 0; 5 lies inside 4 across the boundary
    assert up.tolist() == [-1, 0, 0, -1, -1, 4]
    rng = np.random.default_rng(1)
    p, r, m = rng.uniform(0, 50, (400, 3)), rng.uniform(0.5, 3, 400), rng.lognormal(30, 1, 400)
    assert np.array_equal(rockstar.ultimate_hosts(p, r, m, 50.0) == -1, rockstar.flag_hosts(p, r, m, 50.0))
    assert rockstar.ultimate_hosts(np.zeros((0, 3)), np.zeros(0), np.zeros(0), 1.0).tolist() == []


def test_reference_modes_and_lookup():
    box = 2 * np.pi  # k_f = 1
    assert len(halostats.reference_modes(box, 1.0)) == 1
    assert sorted(map(tuple, halostats.reference_modes(box, 1.5))) == [(-1, 0, 1), (0, -1, 1), (0, 0, 1),
                                                                        (0, 1, 1), (1, 0, 1)]
    assert halostats.mesh_size(100.0, 0.12) == 16 and halostats.mesh_size(1000.0, 0.12) == 154
    assert halostats.mesh_size(4000.0, 0.12) == 512
    with pytest.raises(ValueError, match="the 8\\^3 mesh does not hold every wavevector"):
        halostats.at(np.zeros((8, 8, 5)), np.array([[4, 0, 1]]))


def test_regression_is_exact_without_noise():
    rng = np.random.default_rng(2)
    x1, x2 = (rng.normal(size=200) + 1j * rng.normal(size=200) for _ in range(2))
    coef, cov = halostats.regress(1.5 * x1 - 0.3 * x2, [x1, x2])
    np.testing.assert_allclose(coef, [1.5, -0.3], atol=1e-12)
    assert np.abs(cov).max() < 1e-25


def test_operators_of_a_plane_wave():
    # delta = cos(k_f x): s_xx = 2/3 delta, s_yy = s_zz = -delta/3, so s_ij s_ij = 2/3 delta^2 everywhere
    box, ng = 100.0, 16
    idx = np.array([[1, 0, 0], [-1, 0, 0]])
    vals = np.full(2, 0.5 * box**3)  # cos(k_f x) in the convention P = |d|^2 / V
    ref = np.array([[2, 0, 0], [0, 0, 1]])
    od2, os2, comps, dx = halostats.operators(idx, vals, box, ng, 0.0, ref)
    x = np.arange(ng) * box / ng
    np.testing.assert_allclose(dx[:, 0, 0], np.cos(2 * np.pi * x / box), atol=1e-12)
    np.testing.assert_allclose(comps[0], 2 / 3 * dx, atol=1e-6)
    np.testing.assert_allclose(comps[1], -dx / 3, atol=1e-6)
    assert max(np.abs(c).max() for c in comps[3:]) < 1e-6
    np.testing.assert_allclose(os2, 2 / 3 * od2, rtol=1e-6, atol=1e-6)
    assert abs(od2[0]) > 1.0 and abs(od2[1]) < 1e-9  # cos^2 has its mode at 2 k_f along x only
    tid = halostats.tidal_at(comps, np.array([[0.0, 0, 0], [box / ng, 0, 0], [50.0, 10, 3]]), box)
    np.testing.assert_allclose(tid[:2, 0, 0], comps[0][:2, 0, 0], rtol=1e-6)
    np.testing.assert_allclose(np.trace(tid, axis1=1, axis2=2), 0.0, atol=1e-6)


def test_quadratic_bias_recovered():
    # the rate is constant in each cell, so the cells must be well below the smoothing radius
    box, ng, radius = 800.0, 128, 10.0
    b1, b2, bs2 = 1.6, 0.9, -0.4
    dx_true, d = gaussian_field(box, ng, 0.25, seed=11)
    idx, modes = spectra.low_modes(d, box, ng, np.pi * (ng // 2 - 1) / box)
    k_fit = 0.1
    ref = halostats.reference_modes(box, k_fit)
    od2, os2, comps, dx = halostats.operators(idx, modes.astype(complex), box, ng, radius, ref)
    s2 = sum(c.astype(float) ** 2 for c in comps[:3]) + 2 * sum(c.astype(float) ** 2 for c in comps[3:])
    rng = np.random.default_rng(12)
    rate = 2.0 * (1 + b1 * dx + b2 / 2 * (dx**2 - (dx**2).mean()) + bs2 * (s2 - s2.mean()))
    ph = poisson(rate, box, rng)
    mat = halostats.at(np.fft.rfftn(dx) * (box / ng) ** 3, ref)
    hv = halostats.halo_modes(box, 64, ph, ref)
    coef, cov = halostats.regress(hv, [mat, od2, os2])
    jac = np.diag([1.0, 2.0, 1.0])
    got, err = jac @ coef, np.sqrt(np.diag(jac @ cov @ jac))
    assert np.all(np.abs(got - [b1, b2, bs2]) < 3 * err + 0.03 * np.abs([b1, b2, bs2])), (got, err)
    assert err[1] < 0.1 and err[2] < 0.1


def test_alignment_with_the_tidal_field():
    rng = np.random.default_rng(3)
    n = 4000
    t = rng.normal(size=(n, 3, 3))
    t = 0.5 * (t + t.transpose(0, 2, 1))
    t -= np.trace(t, axis1=1, axis2=2)[:, None, None] * np.eye(3) / 3
    _, vec = np.linalg.eigh(t)
    # major axes along the stretching direction v_1 for 60 per cent of the haloes, random otherwise
    a = rng.normal(size=(n, 3))
    along = rng.uniform(size=n) < 0.6
    a[along] = vec[along, :, 0]
    a /= np.linalg.norm(a, axis=1)[:, None]
    bk, err, cos2 = halostats.alignment(a, t)
    assert cos2[0] > 0.6 and abs(cos2.sum() - 1) < 1e-12
    assert bk < -10 * err  # v_1 has the smallest eigenvalue: alignment with it gives a negative b_K
    bk0, _, cos0 = halostats.alignment(a[~along], t[~along])
    np.testing.assert_allclose(cos0, 1 / 3, atol=0.03)
    assert np.isnan(halostats.alignment(a[:9], t[:9])[0])


def test_subhalo_counts():
    a, om = 1.0, cosmology.OMEGA_M
    m_host = np.array([1e14, 1e12])
    r200 = cosmology.radius(m_host, "200m", a, om)
    hosts_pos = np.array([[0.5, 50.0, 50.0], [20.0, 20.0, 20.0]])
    # two subhaloes of host 0, one across the boundary at 0.5 R200m, one at 1.5 R200m; one of host 1
    subs_pos = np.array([[0.5 - 0.5 * r200[0], 50.0, 50.0], [0.5, 50.0 + 1.5 * r200[0], 50.0], [20.0, 20.1, 20.0]])
    subs_m = np.array([1e12, 1e11, 1e10])
    c = halostats.subhalo_counts(m_host, hosts_pos, np.array([0, -1]), 1, subs_m, subs_pos, np.array([0, 0, 1]),
                                 100.0, a, om)
    assert c.shape == (1, len(halostats.MU_EDGES) - 1, len(halostats.R_SUB_EDGES) - 1) and c.sum() == 2
    i_mu = np.digitize([-2.0 + 1e-9, -3.0 + 1e-9], halostats.MU_EDGES) - 1
    i_r = np.digitize([0.5, 1.5], halostats.R_SUB_EDGES) - 1
    assert c[0, i_mu[0], i_r[0]] == 1 and c[0, i_mu[1], i_r[1]] == 1


def sampled_output(box=400.0, ng=64, b=2.0, seed=5):
    """Distinct haloes drawn from 1 + b delta of a Gaussian field, with random properties and axes but T/|U|, which
    follows delta at the halo."""
    dx, d = gaussian_field(box, ng, 0.2, seed, kcut=0.3)
    rng = np.random.default_rng(seed + 1)
    pos = poisson(0.3 * (1 + b * dx), box, rng)
    n = len(pos)
    m = 10 ** rng.uniform(13.0, 13.2, n)
    hosts = {"pos": pos, "M200b": m, "Mvir": 1.1 * m, "Rvir": 1e3 * cosmology.radius(1.1 * m, "vir", 1.0, 0.3),
             "Rs": rng.uniform(50, 100, n), "spin_bullock": rng.lognormal(-3.5, 0.5, n),
             "Xoff": rng.uniform(1, 50, n), "c_to_a": rng.uniform(0.3, 1, n), "b_to_a": rng.uniform(0.5, 1, n),
             "T/|U|": 0.6 + dx[tuple(np.floor(pos / box * ng).astype(int).T)],
             **{f"A[{c}]": rng.normal(size=n) for c in "xyz"}}
    host = rng.integers(0, n, 300)
    subs = {"pos": pos[host] + rng.normal(0, 0.1, (300, 3)), "Mvir": 0.12 * m[host], "host": host}
    idx, modes = spectra.low_modes(d, box, ng, 0.5)
    return hosts, subs, d, {"a": 1.0, "index": idx, "delta": modes}


def test_groups_of_a_sampled_output():
    box, b = 400.0, 2.0
    hosts, subs, d, initial = sampled_output(box, b=b)
    pm = 1e10
    out = halostats.groups(hosts, subs, box=box, a=1.0, omega_m=0.3, particle_mass=pm, d_m=d, initial=initial)
    assert [g.path for g in out] == ["halostats/bias2", "halostats/modes", "halostats/secondary", "subhalos",
                                     "alignments"]
    for g in out:
        assert g.problems() == [], g.path
    by = {g.path: g.data for g in out}
    n = by["halostats/bias2"]["n_halos"].data
    assert n.sum() == len(hosts["M200b"]) and n.min() >= 200
    b1, cov = by["halostats/bias2"]["b1"].data, by["halostats/bias2"]["cov"].data
    pull = (b1 - b) / np.sqrt(cov[:, :, 0, 0])
    assert np.all(np.abs(pull) < 4), pull
    assert by["halostats/modes"]["delta"].data.shape == (len(n), len(by["halostats/modes"]["index"].data))
    sec = by["halostats/secondary"]
    assert sec["n_halos"].data.min() >= halostats.N_SECONDARY
    sb, se = sec["b"].data, sec["b_err"].data
    assert np.all(np.isfinite(sb)) and np.all(np.abs(sb[:4] - b) < 4 * se[:4]), (sb, se)  # random: no effect
    # T/|U| follows delta: its upper quartile is the more biased
    t_u = [p for p, _ in halostats.PROPERTIES].index("t_u")
    assert np.all(sb[t_u, :, 2] - sb[t_u, :, 1] > 5 * np.hypot(se[t_u, :, 2], se[t_u, :, 1])), sb[t_u]
    # each subhalo is 0.12 of its host's M200m, so all fall in one mu bin
    counts = by["subhalos"]["counts"].data
    assert counts.sum() == 300 and counts.sum(axis=(0, 2))[np.digitize(np.log10(0.12), halostats.MU_EDGES) - 1] == 300
    al = by["alignments"]
    assert al["n_shape"].data.sum() == len(hosts["M200b"])
    assert np.all(np.abs(al["b_k"].data) < 4 * al["b_k_err"].data)  # random axes: no alignment
    np.testing.assert_allclose(al["cos2"].data.sum(axis=2), 1.0, rtol=1e-12)


def test_groups_without_the_initial_field():
    hosts, subs, d, _ = sampled_output(200.0, 32)
    out = halostats.groups(hosts, subs, box=200.0, a=1.0, omega_m=0.3, particle_mass=1e10, d_m=d)
    by = {g.path: g for g in out}
    assert all(g.problems() == [] for g in out)
    assert np.all(np.isnan(by["halostats/bias2"].data["b1"].data))
    assert by["halostats/modes"].data["index"].data.shape == (0, 3)
    assert np.all(np.isnan(by["alignments"].data["b_k"].data))
    assert by["subhalos"].data["counts"].data.sum() == 300
    # no halo above 50 particles: no bin, and the groups still follow their schemas
    empty = halostats.groups(hosts, subs, box=200.0, a=1.0, omega_m=0.3, particle_mass=1e13, d_m=d)
    assert all(g.problems() == [] for g in empty) and len(empty[0].data["n_halos"].data) == 0
