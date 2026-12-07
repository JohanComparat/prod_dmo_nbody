import h5py
import numpy as np
import pytest

from prod_dmo_nbody import cosmology
from prod_dmo_nbody.analysis import universality as U

OM = 0.3


def product(path, nbin=6, nnu=4, nk=5):
    r = np.geomspace(0.5, 30.0, 64)
    with h5py.File(path, "w") as f:
        f.attrs["z"] = 0.0
        f["bnl/sigma/r"] = r
        f["bnl/sigma/sigma"] = 2.0 * r**-0.6
        g = f.create_group("bias/200m")
        g["mass_edges"] = np.geomspace(1e12, 1e15, nbin + 1)
        g["mean_mass"] = np.sqrt(g["mass_edges"][1:] * g["mass_edges"][:-1])
        g["n_halos"] = np.full(nbin, 500)
        for k in ("b_fit_hm", "b_mean_hm"):
            g[k] = np.linspace(1.0, 3.0, nbin)
            g[k + "_err"] = np.full(nbin, 0.05)
        b = f.create_group("bnl/200m")
        b["k"] = np.linspace(0.05, 1.0, nk)
        b["nu_edges"] = np.linspace(0.5, 4.5, nnu + 1)
        b["nu_mean"] = 0.5 * (b["nu_edges"][1:] + b["nu_edges"][:-1])
        b["n_halos"] = np.full(nnu, 300)
        b["b_hm"], b["b_hm_err"] = np.linspace(1, 4, nnu), np.full(nnu, 0.1)
        b["beta"], b["beta_err"] = np.full((nnu, nnu, nk), 0.2), np.full((nnu, nnu, nk), 0.05)
    return path


def test_cut_keeps_bins_of_100_particles(tmp_path):
    mp = 1e11  # 100 particles = 1e13 Msun/h: the edges 1e12, 3.16e12 fail, 1e13 passes
    r = U.bias_rows(product(tmp_path / "p.h5"), mp, OM)
    assert r["m_lo"].min() == pytest.approx(1e13)
    assert r["n_lo"].min() == pytest.approx(100.0)
    assert r["b"].size == 4


def test_cut_below_100_particles_refused(tmp_path):
    with pytest.raises(ValueError, match="min_particles 50 is below 100"):
        U.bias_rows(product(tmp_path / "p.h5"), 1e11, OM, min_particles=50)


def test_nu_and_mass_are_inverse(tmp_path):
    r = np.geomspace(0.5, 30.0, 64)
    s = 2.0 * r**-0.6
    m = np.array([1e12, 1e13, 1e14])
    nu = U.DELTA_C / U.sigma_of_mass(r, s, m, OM)
    assert U.mass_of_nu(r, s, nu, OM) == pytest.approx(m, rel=1e-6)
    radius = (3 * m / (4 * np.pi * cosmology.rho_m(OM))) ** (1 / 3)
    assert U.sigma_of_mass(r, s, m, OM) == pytest.approx(2.0 * radius**-0.6, rel=1e-6)


def test_offset_of_reference_is_zero():
    nu = np.linspace(1, 3, 20)
    b = 0.7 + 0.3 * nu**2
    coef = U.fit_reference(nu, b, 0.01 * b)
    o = U.offset(b, 0.01 * b, U.reference(coef, nu))
    assert abs(o["mean"]) < 1e-3
    assert o["n"] == 20
    assert U.offset(1.02 * b, 0.01 * b, b)["mean"] == pytest.approx(0.02)


def test_compare_bnl_of_itself_is_zero(tmp_path):
    d = U.bnl_rows(product(tmp_path / "p.h5"), 1e9, OM)
    c = U.compare_bnl(d, d)
    assert c["b_hm"]["mean"] == 0.0
    assert c["0-0.3"]["mean"] == 0.0 and c["0-0.3"]["n"] > 0
    e = dict(d, nu_edges=d["nu_edges"] + 0.1)
    with pytest.raises(ValueError, match="same nu edges"):
        U.compare_bnl(e, d)


def test_multiplicity_returns_tinker08_f_of_sigma():
    """dn/dln M of Tinker08 through :func:`U.multiplicity` with the sigma(R) of colossus gives Tinker's f(sigma)."""
    from colossus.cosmology import cosmology as cc
    from colossus.lss import mass_function

    cc.setCosmology("pdn_test", params={"flat": True, "H0": 67.74, "Om0": 0.3089, "Ob0": 0.0486, "sigma8": 0.8159,
                                        "ns": 0.9667, "relspecies": False}, persistence="")
    r = np.geomspace(0.3, 40.0, 4000)
    s = cc.getCurrent().sigma(r, 0.0)
    m = np.geomspace(1e12, 1e15, 7)
    dndlnm = mass_function.massFunction(m, 0.0, mdef="200m", model="tinker08", q_out="dndlnM")
    f = mass_function.massFunction(m, 0.0, mdef="200m", model="tinker08", q_out="f")
    assert U.multiplicity(m, dndlnm, r, s, 0.3089) == pytest.approx(f, rel=2e-3)


def test_offset_at_of_a_run_against_itself_is_zero():
    nu = np.linspace(1.0, 3.0, 12)
    v, e = np.exp(-nu**2 / 2), 0.01 * np.exp(-nu**2 / 2)
    for deg in (None, 2):
        o = U.offset_at(nu, v, e, nu, v, e, deg=deg)
        assert o["n"] == 12
        assert abs(o["mean"]) < (1e-12 if deg is None else 2e-2)


def test_ref_at_needs_four_bins():
    ref, ok = U.ref_at([1.5], [1.0, 2.0, 3.0], [1.0, 2.0, 3.0], [0.1, 0.1, 0.1], deg=None)
    assert not ok.any()


def test_cuts_below_100_particles_are_refused(tmp_path):
    for f in (U.ratio_rows, U.conc_rows, U.hmf_rows):
        with pytest.raises(ValueError, match="below 100"):
            f(tmp_path / "none.h5", 1e10, OM, min_particles=50)


def test_hmf_rows_keep_bins_of_100_particles(tmp_path):
    path = product(tmp_path / "p.h5")
    with h5py.File(path, "a") as f:
        g = f.create_group("hmf/200m")
        g["mass_edges"] = np.geomspace(1e12, 1e15, 7)
        g["mean_mass"] = np.sqrt(g["mass_edges"][1:] * g["mass_edges"][:-1])
        g["counts"] = np.full(6, 100)
        g["dndlnm"] = np.full(6, 1e-4)
        g["dndlnm_err"] = np.full(6, 1e-5)
    r = U.hmf_rows(path, 1e11, OM)
    assert r["value"].size == 4
    assert r["err"] / r["value"] == pytest.approx(0.1)


def stats_product(path, nbin=6):
    """A product with the groups the third iteration of CHK13 reads, of known values."""
    r = np.geomspace(0.5, 30.0, 64)
    edges = np.geomspace(1e12, 1e15, nbin + 1)
    mean = np.sqrt(edges[1:] * edges[:-1])
    k = np.array([0.03, 0.05, 0.08, 0.15, 0.25, 0.5])
    with h5py.File(path, "w") as f:
        f.attrs["z"] = 0.5
        f["bnl/sigma/r"], f["bnl/sigma/sigma"] = r, 2.0 * r**-0.6
        f["bnl/200m/k"], f["bnl/200m/p_lin"] = k, 1000.0 / k
        mm = f.create_group("spectra/mm")
        mm["k"], mm["pk"] = k, 2000.0 / k
        mm.attrs["shot_noise"] = 50.0
        g = f.create_group("spectra/hh/200m")
        g["k"], g["n_modes"], g["mass_edges"] = k, np.full(k.size, 100), edges
        g["n_halos"], g["shot_noise"] = np.full(nbin, 500), np.full(nbin, 300.0)
        g["pk"] = 4.0 * (2000.0 / k)[None, :] + 300.0 + np.zeros((nbin, 1))
        c = f.create_group("conc/200m")
        c["mass_edges"], c["mean_mass"], c["n_halos"] = edges, mean, np.full(nbin, 51)
        c["sigma_lnc"] = np.full(nbin, 0.3)
        b = f.create_group("halostats/bias2")
        b["mass_edges"], b["mean_mass"], b["n_halos"] = edges, mean, np.full(nbin, 500)
        b["r_smooth"] = np.array([2.5, 5.0, 10.0])
        b["b2"] = np.arange(3)[:, None] + np.linspace(-1, 1, nbin)[None, :]
        b["bs2"] = -b["b2"][()]
        b["cov"] = np.broadcast_to(np.diag([0.01, 0.04, 0.09]), (3, nbin, 3, 3)).copy()
        s = f.create_group("halostats/secondary")
        s.attrs["properties"] = ",".join(U.PROPERTIES)
        s["mass_edges"] = edges
        bb = np.zeros((5, nbin, 3))
        bb[..., 1], bb[..., 2] = 1.0, 1.5
        s["b"], s["b_err"] = bb, np.full((5, nbin, 3), 0.3)
        s["property_median"] = np.stack([np.full((5, nbin), 2.0), np.full((5, nbin), 8.0)], axis=-1)
        h = f.create_group("hmf/200m")
        h["mass_edges"], h["mean_mass"], h["counts"] = edges, mean, np.full(nbin, 500)
        u = f.create_group("subhalos")
        u["mass_edges"], u["n_hosts"] = edges, np.full(nbin, 100)
        u["mu_edges"], u["r_edges"] = np.array([-3.0, -2.0, -1.0, 0.0]), np.array([0.01, 0.5, 1.0, 2.0])
        u["counts"] = np.full((nbin, 3, 3), 50)
        u["mu_complete"] = np.array([-1.0, -1.0, -2.0, -2.0, -3.0, -3.0])
        a = f.create_group("alignments")
        a["mass_edges"], a["r_smooth"] = edges, np.array([2.5, 5.0, 10.0])
        a["b_k"], a["b_k_err"] = np.full((3, nbin), -0.3), np.full((3, nbin), 0.02)
        a["b_to_a_median"], a["c_to_a_median"] = np.full(nbin, 0.7), np.full(nbin, 0.5)
    return path


def test_hh_rows_subtract_the_shot_noise(tmp_path):
    """P_hh = 4 P_mm + V/N gives (P_hh - V/N) / P_mm = 4 in both bands."""
    r = U.hh_rows(stats_product(tmp_path / "p.h5"), 1e11, OM)
    assert set(r) == {(0.02, 0.1), (0.1, 0.3)}
    assert r[(0.02, 0.1)]["value"] == pytest.approx(4.0)
    assert r[(0.1, 0.3)]["value"].size == 4  # the bins from 100 particles (1e13 Msun/h) up


def test_scatter_rows_carry_the_gaussian_error(tmp_path):
    r = U.scatter_rows(stats_product(tmp_path / "p.h5"), 1e11, OM)
    assert r["value"] == pytest.approx(0.3)
    assert r["err"] == pytest.approx(0.3 / np.sqrt(2 * 50))


def test_halostat_rows_of_a_known_product(tmp_path):
    r = U.halostat_rows(stats_product(tmp_path / "p.h5"), 1e11, OM)
    assert r["b2"]["value"] == pytest.approx(1.0 + np.linspace(-1, 1, 6)[2:])  # the radius of 5 Mpc/h
    assert r["b2"]["err"] == pytest.approx(0.2) and r["bs2"]["err"] == pytest.approx(0.3)
    assert r["dbias_c200m"]["value"] == pytest.approx(0.5)
    assert r["dbias_c200m"]["err"] == pytest.approx(np.hypot(0.3, 0.3))
    assert r["med_t_u"]["value"] == pytest.approx(4.0) and np.isnan(r["med_t_u"]["err"]).all()
    # mu >= 0.01 and r <= R200m: 2 x 2 cells of 50 subhaloes over 100 hosts, in the four bins complete to 0.01
    assert r["nsub"]["value"] == pytest.approx(2.0) and r["nsub"]["value"].size == 4
    assert r["nsub"]["err"] == pytest.approx(np.sqrt(200.0) / 100.0)
    assert r["b_k"]["value"] == pytest.approx(-0.3) and r["c_to_a"]["value"] == pytest.approx(0.5)


def test_mean_mass_between_weights_by_the_overlap():
    edges, mean, counts = np.array([1.0, 10.0, 100.0]), np.array([3.0, 30.0]), np.array([100, 100])
    assert U.mean_mass_between(edges, mean, counts, 1.0, 10.0) == pytest.approx(3.0)
    assert U.mean_mass_between(edges, mean, counts, 1.0, 100.0) == pytest.approx(16.5)
    assert U.mean_mass_between(edges, mean, counts, np.sqrt(10.0), 100.0) == pytest.approx((0.5 * 3 + 30) / 1.5)
    assert np.isnan(U.mean_mass_between(edges, mean, counts, 200.0, 300.0))


def test_boost_rows_keep_the_shells_above_the_shot_noise(tmp_path):
    """P_mm = 2 P_lin gives a boost of 2; the shell at 0.5 h/Mpc (P_mm = 80 V/N_p) is alone in its band."""
    b = U.boost_rows(stats_product(tmp_path / "p.h5"))
    assert set(b) == {(0.02, 0.1), (0.1, 0.3)}
    z, v, e = b[(0.02, 0.1)]
    assert (z, v) == (0.5, pytest.approx(2.0)) and e == pytest.approx(0.0, abs=1e-12)
    assert set(U.boost_rows(tmp_path / "p.h5", min_signal=200.0)) == {(0.02, 0.1)}  # P_mm >= 1e4 at k <= 0.2


def test_ref_linear_and_difference():
    x = np.array([1.0, 2.0, 4.0])
    ref, ok = U.ref_linear([np.sqrt(2.0), 8.0], x, [-1.0, 0.0, 1.0])
    assert ref[0] == pytest.approx(-0.5) and ok.tolist() == [True, False]
    assert not U.ref_linear([2.0], x[:2], [0.0, 1.0])[1].any()  # fewer than three bins
    d = U.difference([1.1, 0.9, 1.3], [0.1, 0.1, 0.1], 1.0)
    assert d["mean"] == pytest.approx(0.1) and d["err"] == pytest.approx(0.1 / np.sqrt(3))
    assert d["chi2"] == pytest.approx(11.0)
    d = U.difference([1.1, 0.9, 1.3], [np.nan] * 3, 1.0)
    assert d["mean"] == pytest.approx(0.1) and d["err"] == pytest.approx(0.2 / np.sqrt(3)) and np.isnan(d["chi2"])
    assert U.difference([], [], 0.0)["n"] == 0


def test_sensitivity_recovers_the_gradients():
    rng = np.random.default_rng(3)
    a = rng.uniform(-0.5, 0.5, (12, 3))
    g = np.array([0.10, -0.05, 0.02])
    fit = U.sensitivity(a @ g, np.full(12, 0.01), a)
    assert fit["g"] == pytest.approx(g) and fit["dof"] == 9 and fit["rms"] < 1e-12
    noisy = U.sensitivity(a @ g + 0.05 * rng.standard_normal(12), np.full(12, 0.01), a)
    assert noisy["chi2"] / noisy["dof"] > 1.0 and noisy["g_err"][0] > fit["g_err"][0]
    with pytest.raises(ValueError, match=r"needs more runs \(3\) than parameters \(3\)"):
        U.sensitivity(np.zeros(3), np.ones(3), a[:3])
