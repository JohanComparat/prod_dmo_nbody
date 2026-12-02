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
