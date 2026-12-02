"""Universality of the large-scale halo bias and of beta^NL in peak height across cosmologies.

The question is whether the cosmology dependence of P_hm / P_mm is carried entirely by sigma(M): at fixed
nu = delta_c / sigma(M, z), is the bias the same for every cosmology?  This module reads the products of one output
(``bias/<mdef>`` and ``bnl/<mdef>``), keeps the mass bins whose lower edge holds at least ``min_particles``
particles, maps mass to nu with the sigma(R) table the output stores (``bnl/sigma``, the top-hat rms of P_lin at
that output, Lagrangian radius from rho_cb), and compares cosmologies with a reference relation b(nu).
"""

import h5py
import numpy as np

from prod_dmo_nbody import cosmology

DELTA_C = 1.686
"""Linear collapse threshold of nu = delta_c / sigma, as in :mod:`prod_dmo_nbody.analysis.bnl`."""
MIN_PARTICLES = 100
"""Fewest particles at the lower mass edge of a bin kept in the test."""
METHOD = "fit_hm"
"""Large-scale bias estimator of ``bias/<mdef>``: b0 of b(k) = b0 + b2 k^2 fitted to P_hm / P_mm."""


def mass_radius(m, omega_cb):
    """Return the Lagrangian radius (Mpc/h) of masses `m` (Msun/h) at the mean density of cold matter."""
    return (3.0 * np.asarray(m, float) / (4.0 * np.pi * cosmology.rho_m(omega_cb))) ** (1.0 / 3.0)


def sigma_of_mass(r_tab, s_tab, m, omega_cb):
    """Return sigma(M) interpolated in log-log in the table (r_tab, s_tab) of one output."""
    return np.exp(np.interp(np.log(mass_radius(m, omega_cb)), np.log(r_tab), np.log(s_tab)))


def mass_of_nu(r_tab, s_tab, nu, omega_cb):
    """Return the mass (Msun/h) of peak height `nu` from the table (r_tab, s_tab), sigma decreasing in r."""
    ln_r = np.interp(-np.log(DELTA_C / np.asarray(nu, float)), -np.log(s_tab), np.log(r_tab))
    return 4.0 * np.pi / 3.0 * cosmology.rho_m(omega_cb) * np.exp(3.0 * ln_r)


def _check(min_particles):
    if min_particles < MIN_PARTICLES:
        raise ValueError(f"min_particles {min_particles} is below {MIN_PARTICLES}: the test keeps resolved haloes only")


def bias_rows(path, particle_mass, omega_cb, mdef="200m", min_particles=MIN_PARTICLES, method=METHOD):
    """Return the bins of ``bias/<mdef>`` of one output whose lower edge holds at least `min_particles` particles.

    Returns a dict of arrays: ``z``, ``m_lo``, ``m_mean`` (Msun/h), ``n_lo`` (particles at the lower edge),
    ``n_halos``, ``b``, ``err``, ``b_mean_hm`` and ``b_mean_hm_err`` (the mean of P_hm / P_mm, a cross-check),
    ``sigma`` and ``nu`` at the mean mass.  Empty arrays if no bin passes.
    """
    _check(min_particles)
    with h5py.File(path, "r") as f:
        z = float(f.attrs["z"])
        g = f[f"bias/{mdef}"]
        edges, mm, nh = g["mass_edges"][()], g["mean_mass"][()], g["n_halos"][()]
        b, e = g[f"b_{method}"][()], g[f"b_{method}_err"][()]
        bm, em = g["b_mean_hm"][()], g["b_mean_hm_err"][()]
        r_tab, s_tab = f["bnl/sigma/r"][()], f["bnl/sigma/sigma"][()]
    keep = (edges[:-1] >= min_particles * particle_mass) & np.isfinite(b) & (e > 0)
    sig = sigma_of_mass(r_tab, s_tab, mm[keep], omega_cb)
    return {"z": np.full(keep.sum(), z), "m_lo": edges[:-1][keep], "m_mean": mm[keep],
            "n_lo": edges[:-1][keep] / particle_mass, "n_halos": nh[keep], "b": b[keep], "err": e[keep],
            "b_mean_hm": bm[keep], "b_mean_hm_err": em[keep], "sigma": sig, "nu": DELTA_C / sig}


def bnl_rows(path, particle_mass, omega_cb, mdef="200m", min_particles=MIN_PARTICLES):
    """Return the nu bins of ``bnl/<mdef>`` of one output whose lower edge holds at least `min_particles` particles.

    Returns ``z``, ``k``, ``nu_edges``, ``keep`` (bool per nu bin), ``nu_mean``, ``b_hm``, ``b_hm_err``, ``beta``
    and ``beta_err`` (shape (nbin, nbin, nk)), with the bins that fail the cut set to NaN.
    """
    _check(min_particles)
    with h5py.File(path, "r") as f:
        z = float(f.attrs["z"])
        g = f[f"bnl/{mdef}"]
        d = {k: g[k][()] for k in ("k", "nu_edges", "nu_mean", "b_hm", "b_hm_err", "beta", "beta_err", "n_halos")}
        r_tab, s_tab = f["bnl/sigma/r"][()], f["bnl/sigma/sigma"][()]
    m_lo = mass_of_nu(r_tab, s_tab, d["nu_edges"][:-1], omega_cb)
    keep = (m_lo >= min_particles * particle_mass) & (d["n_halos"] > 0) & np.isfinite(d["b_hm"])
    for k in ("b_hm", "b_hm_err", "nu_mean"):
        d[k] = np.where(keep, d[k], np.nan)
    pair = keep[:, None] & keep[None, :]
    for k in ("beta", "beta_err"):
        d[k] = np.where(pair[..., None], d[k], np.nan)
    d.update(z=z, keep=keep, m_lo=m_lo)
    return d


def fit_reference(nu, b, err, deg=3):
    """Return the coefficients of ln b as a polynomial of ln nu, fitted with weights b / err."""
    return np.polyfit(np.log(nu), np.log(b), deg, w=np.asarray(b) / np.asarray(err))


def reference(coef, nu):
    """Return b(nu) of the reference polynomial."""
    return np.exp(np.polyval(coef, np.log(nu)))


def offset(b, err, ref):
    """Return the weighted mean of b / ref - 1, its error, chi2 of b = ref, and the number of bins.

    The bins are treated as independent, so for bins of the same haloes at several outputs the error is a lower
    bound and chi2 an upper bound.
    """
    r, e = np.asarray(b) / ref - 1.0, np.asarray(err) / ref
    if r.size == 0:
        return {"mean": float("nan"), "err": float("nan"), "chi2": float("nan"), "n": 0}
    w = 1.0 / e**2
    return {"mean": float(np.sum(w * r) / w.sum()), "err": float(1.0 / np.sqrt(w.sum())),
            "chi2": float(np.sum((r / e) ** 2)), "n": int(r.size)}


def compare_bnl(x, ref, kranges=((0.0, 0.3), (0.3, 1.5))):
    """Compare beta^NL of `x` with `ref` (two :func:`bnl_rows` at the same nu edges) in the bins both keep.

    Returns per k range the mean of beta_x - beta_ref weighted by the summed variances, its error, chi2 and the
    number of (nu1 <= nu2, k) cells; and the same for b_hm per nu bin (key ``b_hm``).
    """
    if not np.allclose(x["nu_edges"], ref["nu_edges"]) or not np.allclose(x["k"], ref["k"], rtol=1e-6):
        raise ValueError("compare_bnl needs the same nu edges and k shells")
    upper = np.triu(np.ones((len(x["nu_mean"]),) * 2, bool))
    out = {}
    for lo, hi in kranges:
        ks = (x["k"] > lo) & (x["k"] <= hi)
        d = (x["beta"] - ref["beta"])[upper][:, ks]
        v = (x["beta_err"] ** 2 + ref["beta_err"] ** 2)[upper][:, ks]
        ok = np.isfinite(d) & (v > 0)
        out[f"{lo:g}-{hi:g}"] = _mean(d[ok], v[ok])
    d = x["b_hm"] / ref["b_hm"] - 1.0
    v = (x["b_hm_err"] / ref["b_hm"]) ** 2 + (ref["b_hm_err"] * x["b_hm"] / ref["b_hm"] ** 2) ** 2
    ok = np.isfinite(d) & (v > 0)
    out["b_hm"] = _mean(d[ok], v[ok])
    return out


def _mean(d, v):
    if d.size == 0:
        return {"mean": float("nan"), "err": float("nan"), "chi2": float("nan"), "n": 0}
    w = 1.0 / v
    return {"mean": float(np.sum(w * d) / w.sum()), "err": float(1.0 / np.sqrt(w.sum())),
            "chi2": float(np.sum(d**2 * w)), "n": int(d.size)}


# The other halo statistics at fixed nu (CHK13): P_hm / P_mm in bands of k, c(M) and the multiplicity f(nu).

K_BANDS = ((0.02, 0.1), (0.1, 0.3), (0.3, 1.0), (1.0, 3.0))
"""Bands of k (h/Mpc) in which P_hm / P_mm is averaged over shells, weighted by their modes."""
MIN_PARTICLES_CONC = 2000
"""Fewest particles at the lower mass edge for a concentration the suite counts as converged (D30)."""


def _rows(z, m_lo, m_mean, particle_mass, value, err, r_tab, s_tab, omega_cb, **extra):
    sig = sigma_of_mass(r_tab, s_tab, m_mean, omega_cb)
    return {"z": np.full(np.size(m_mean), z), "m_lo": m_lo, "m_mean": m_mean, "n_lo": m_lo / particle_mass,
            "value": value, "err": err, "sigma": sig, "nu": DELTA_C / sig, **extra}


def ratio_rows(path, particle_mass, omega_cb, mdef="200m", min_particles=MIN_PARTICLES, bands=K_BANDS):
    """Return P_hm / P_mm of the mass bins of ``spectra/hm/<mdef>`` that pass the cut, averaged in bands of k.

    P_mm is interpolated in log-log to the shells of P_hm.  Returns one dict of :func:`_rows` per band, keyed by
    the band, with ``value`` the mode-weighted mean of the ratio over the shells of the band and ``err`` its
    Gaussian error with the shot noise of the bin, sigma_R^2 / R^2 = (2 + V/N / (R^2 P_mm)) / sum N_modes,
    without the cancellation of cosmic variance between the two spectra (an upper bound for runs of fixed
    amplitudes).
    """
    _check(min_particles)
    with h5py.File(path, "r") as f:
        z = float(f.attrs["z"])
        g, mm = f[f"spectra/hm/{mdef}"], f["spectra/mm"]
        k, nmod, pk, edges, sn = g["k"][()], g["n_modes"][()], g["pk"][()], g["mass_edges"][()], g["shot_noise"][()]
        nh = g["n_halos"][()]
        pmm = np.exp(np.interp(np.log(k), np.log(mm["k"][()]), np.log(mm["pk"][()])))
        r_tab, s_tab = f["bnl/sigma/r"][()], f["bnl/sigma/sigma"][()]
        m_mean = f[f"bias/{mdef}/mean_mass"][()] if f"bias/{mdef}" in f and \
            np.allclose(f[f"bias/{mdef}/mass_edges"][()], edges) else np.sqrt(edges[1:] * edges[:-1])
    keep = (edges[:-1] >= min_particles * particle_mass) & (nh > 0)
    ratio = pk[keep] / pmm
    out = {}
    for lo, hi in bands:
        s = (k > lo) & (k <= hi)
        if not s.any():
            continue
        w = nmod[s]
        r = ratio[:, s] @ w / w.sum()
        err = np.abs(r) * np.sqrt((2.0 + sn[keep] / (r**2 * np.mean(pmm[s]))) / w.sum())
        out[(lo, hi)] = _rows(z, edges[:-1][keep], m_mean[keep], particle_mass, r, err, r_tab, s_tab, omega_cb,
                              n_halos=nh[keep])
    return out


def conc_rows(path, particle_mass, omega_cb, mdef="200m", min_particles=MIN_PARTICLES):
    """Return exp(<ln c>) of the bins of ``conc/<mdef>`` that pass the cut, with ``converged`` at 2 000 particles."""
    _check(min_particles)
    with h5py.File(path, "r") as f:
        z = float(f.attrs["z"])
        g = f[f"conc/{mdef}"]
        edges, mm, nh = g["mass_edges"][()], g["mean_mass"][()], g["n_halos"][()]
        lnc, e = g["mean_lnc"][()], g["err_mean_lnc"][()]
        r_tab, s_tab = f["bnl/sigma/r"][()], f["bnl/sigma/sigma"][()]
    keep = (edges[:-1] >= min_particles * particle_mass) & (nh > 1) & np.isfinite(lnc) & (e > 0)
    c = np.exp(lnc[keep])
    return _rows(z, edges[:-1][keep], mm[keep], particle_mass, c, c * e[keep], r_tab, s_tab, omega_cb,
                 n_halos=nh[keep], converged=edges[:-1][keep] >= MIN_PARTICLES_CONC * particle_mass)


def dlnnu_dlnm(r_tab, s_tab, m, omega_cb):
    """Return d ln nu / d ln M = -(1/3) d ln sigma / d ln R at masses `m`, from the table of one output."""
    slope = np.gradient(np.log(s_tab), np.log(r_tab))
    return -np.interp(np.log(mass_radius(m, omega_cb)), np.log(r_tab), slope) / 3.0


def multiplicity(m, dndlnm, r_tab, s_tab, omega_cb):
    """Return f(nu) = (M / rho_cb) dn/dln M / (d ln nu / d ln M), the mass function universal in nu if it is."""
    return np.asarray(m) / cosmology.rho_m(omega_cb) * np.asarray(dndlnm) / dlnnu_dlnm(r_tab, s_tab, m, omega_cb)


def hmf_rows(path, particle_mass, omega_cb, mdef="200m", min_particles=MIN_PARTICLES):
    """Return the multiplicity f(nu) of the bins of ``hmf/<mdef>`` that pass the cut, with its Poisson error."""
    _check(min_particles)
    with h5py.File(path, "r") as f:
        z = float(f.attrs["z"])
        g = f[f"hmf/{mdef}"]
        edges, mm, n = g["mass_edges"][()], g["mean_mass"][()], g["counts"][()]
        d, e = g["dndlnm"][()], g["dndlnm_err"][()]
        r_tab, s_tab = f["bnl/sigma/r"][()], f["bnl/sigma/sigma"][()]
    keep = (edges[:-1] >= min_particles * particle_mass) & (n > 0)
    fnu = multiplicity(mm[keep], d[keep], r_tab, s_tab, omega_cb)
    return _rows(z, edges[:-1][keep], mm[keep], particle_mass, fnu, fnu * e[keep] / d[keep], r_tab, s_tab, omega_cb,
                 counts=n[keep])


def ref_at(x, x_ref, v_ref, e_ref, deg=2):
    """Return (ref, ok): the reference v_ref(x_ref), fitted as ln v in ln x, at `x`, and where `x` is inside its range.

    The polynomial of degree `deg` is weighted by v_ref / e_ref; with ``deg=None`` ln v_ref is interpolated
    linearly in ln x between the bins instead, for statistics precise enough that a low-order polynomial would
    leave a residual (the exponential tail of f(nu)).  `x` is nu for the comparison at fixed peak height and the
    mass for the one at fixed mass.  `ok` is all False if the reference has fewer than 4 bins.
    """
    x, x_ref, v_ref, e_ref = (np.asarray(a, float) for a in (x, x_ref, v_ref, e_ref))
    pos = (v_ref > 0) & (e_ref > 0)
    if pos.sum() < (4 if deg is None else deg + 2):
        return np.full(x.shape, np.nan), np.zeros(x.shape, bool)
    lx, lv = np.log(x_ref[pos]), np.log(v_ref[pos])
    lxx = np.log(np.where(x > 0, x, 1.0))
    ok = (x > 0) & (lxx >= lx.min()) & (lxx <= lx.max())
    if deg is None:
        o = np.argsort(lx)
        return np.exp(np.interp(lxx, lx[o], lv[o])), ok
    p = np.polyfit(lx, lv, deg, w=v_ref[pos] / e_ref[pos])
    return np.exp(np.polyval(p, lxx)), ok


def offset_at(x, v, e, x_ref, v_ref, e_ref, deg=2):
    """Return the offset (:func:`offset`) of v(x) from the reference of :func:`ref_at`, in the bins it covers.

    The error of the reference is not propagated: the fit smooths it over the bins of c00.
    """
    v, e = np.asarray(v, float), np.asarray(e, float)
    ref, ok = ref_at(x, x_ref, v_ref, e_ref, deg)
    ok &= (v > 0) & (e > 0)
    return offset(v[ok], e[ok], ref[ok])
