"""Write the documentation page of a validation run: one figure per product, and its precision against the tolerance.

    python tools/validation_page.py <data dir of the run> <suite.yaml of the run> <run id> [<other run>:<data dir>]

From the product files of every output, the light-cone shells and the catalogues of one run, writes
docs/validation/<run>/*.png, docs/validation/<run>.json (every number quoted) and docs/validation/<run>.md.
The precision figure follows ``scripts/70_suite_errors.py`` of the feasibility study (read-only): fractional errors
per 0.5-dex window of M200m at z = 0.25, measured on the run (and on the optional other run) and predicted by the
error formulas of that script for one box of the same side and particle mass, against the tolerance of the halo
layer and the error of the amended suite (``results/70_suite_errors.json``).
"""

import glob
import gzip
import json
import sys
from pathlib import Path

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from prod_dmo_nbody import cosmology, gates, linear  # noqa: E402
from prod_dmo_nbody.analysis import bias as bias_mod  # noqa: E402
from prod_dmo_nbody.io.atomic import write_json, write_text  # noqa: E402
from prod_dmo_nbody.suite import spec  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
FEAS = Path.home() / "software" / "cog-prop-wp1-feasibilty" / "results"
Z_SHOW = (0.0, 0.5, 1.0, 2.0)
Z_PREC, HALF, KMAX_B = 0.25, 0.25, 0.1
NP = {"dn/dM": 500, "b": 200, "c": 2000}  # particles at the lower edge of a window (scripts/70, amended design)
COL = ("#1f4e79", "#c0504d", "#4f9a59", "#8064a2", "#d48a1c")


def load(path):
    out = {}
    with h5py.File(path, "r") as f:
        out["_attrs"] = dict(f.attrs)

        def visit(name, obj):
            if isinstance(obj, h5py.Group) and any(isinstance(v, h5py.Dataset) for v in obj.values()):
                out[name] = ({k: v[()] for k, v in obj.items() if isinstance(v, h5py.Dataset)}, dict(obj.attrs))

        f.visititems(visit)
    return out


CSST_PAIRS = (("200m", "RockstarM200m"), ("vir", "RockstarMvir_bound"), ("vir", "RockstarMvir"), ("200c", "FoFM200c"))
"""Our mass definition (Rockstar's bound masses) and the CSST emulator's (CEmulator, Chen et al. 2025)."""


def csst(cosmo):
    from CEmulator.Emulator import HMF_CEmulator

    e = HMF_CEmulator()
    e.set_cosmos(Omegab=cosmo["omega_b"], Omegac=cosmo["omega_m"] - cosmo["omega_b"], H0=100 * cosmo["h"],
                 As=cosmo["A_s_1e9"] * 1e-9, ns=cosmo["n_s"], w=cosmo["w0"], wa=cosmo["wa"], mnu=cosmo["m_nu_eV"])
    return e


def csst_ratio(run, emu, md, cmd, z_target, npmin):
    """Return (mass, measured / CSST, error, z) for the bins of >= 100 haloes above `npmin` particles."""
    i, z, p = run.at(z_target)
    d, at = p[f"hmf/{md}"]
    s = (d["counts"] >= 100) & (d["mass_edges"][:-1] >= npmin * run.mp)
    if not s.any() or z > 3.0:
        return None
    e = d["mass_edges"]
    cum = emu.get_Nhalo(z=[z], M=e, massdef=cmd)[0]
    n_emu = (cum[:-1] - cum[1:])[s]
    n_sim = d["counts"][s] / at["volume"]
    return d["mean_mass"][s], n_sim / n_emu, 1 / np.sqrt(d["counts"][s]), z


K_LS = 0.1
CONC_MIN = 200
"""Fewest particles of the haloes in the concentration figures."""
BIAS_HH_RATIO = []
"""Largest k (h/Mpc) of the large-scale bias shown beside the fit: the mean of P_hm / P_mm over the shells below."""


def large_scale_bias(p, mp, kmax=K_LS, min_halos=100, method="hm"):
    """Return (mean mass, b, error) per mass bin from the shells with k <= `kmax`, at 200m.

    ``method="hm"``: b_k = P_hm / P_mm; ``method="hh"``: b_k = sqrt((P_hh - shot noise) / P_mm).
    Each shell is weighted by the inverse of its variance from the Gaussian covariance of the N_k modes of the
    shell: var(P_hh) = P_hh^2, var(P_mm) = P_mm^2, var(P_hm) = (P_hm^2 + P_hh P_mm) / 2, cov(P_hh, P_mm) = P_hm^2,
    cov(P_hh, P_hm) = P_hh P_hm, cov(P_hm, P_mm) = P_hm P_mm, all over N_k, propagated to first order (P_hh with
    its shot noise). The sample variance of the field cancels in P_hm / P_mm to (P_hh / P_mm - b^2) / (2 N_k),
    not in P_hh / P_mm.
    """
    hm, _ = p["spectra/hm/200m"]
    hh, _ = p["spectra/hh/200m"]
    mm = p["spectra/mm"][0]
    pmm = np.interp(hm["k"], mm["k"], mm["pk"])
    use = (hm["k"] <= kmax) & (hm["n_modes"] > 0)
    m, b, e = [], [], []
    for j in np.where(hm["n_halos"] >= min_halos)[0]:
        A, X, B, n = hh["pk"][j, use], hm["pk"][j, use], pmm[use], hm["n_modes"][use]
        cov = np.array([[A**2, A * X, X**2], [A * X, (X**2 + A * B) / 2, X * B], [X**2, X * B, B**2]]) / n
        if method == "hm":
            bk = X / B
            g = np.array([0 * B, 1 / B, -X / B**2])
        else:
            q = (A - hh["shot_noise"][j]) / B
            bk = np.sqrt(np.where(q > 0, q, np.nan))
            g = np.array([1 / (2 * bk * B), 0 * B, -q / (2 * bk * B)])
        var = np.einsum("ik,ijk,jk->k", g, cov, g)
        ok = np.isfinite(bk) & (var > 0)
        if not ok.any():
            continue
        w = 1 / var[ok]
        m.append(np.sqrt(hm["mass_edges"][j] * hm["mass_edges"][j + 1]))
        b.append(np.sum(w * bk[ok]) / w.sum())
        e.append(1 / np.sqrt(w.sum()))
    return np.array(m), np.array(b), np.array(e)


def sigma_of(run, lin, m, z, mdef):
    """Return sigma(M, z) of the run's linear power spectrum (total matter, the masses taken as Lagrangian)."""
    from prod_dmo_nbody.release import sigma_and_slope

    om = run.cosmo["omega_m"]
    sig, _ = sigma_and_slope(lin.k, lin.pk, m, 1 / (1 + z), om, 2.775e11 * om)
    return sig / float(cosmology.growth_factor(1.0, om))


def cm_models(run, lin, m, z, mdef):
    """Return {name: c(M)} of the concentration relations of ggah_mod calibrated at `mdef`."""
    from ggah_mod.halos import concentration as gc

    from prod_dmo_nbody.release import sigma_and_slope

    om = run.cosmo["omega_m"]
    a = 1 / (1 + z)
    sig = sigma_of(run, lin, m, z, mdef)
    d = growth(a, om)
    out = {}
    for name, f in (("Duffy+08", lambda: gc.c_duffy08(m, z, mdef=mdef)),
                    ("Dutton & Maccio 14", lambda: gc.c_dutton14(m, z, mdef=mdef)),
                    ("Klypin+16", lambda: gc.c_klypin16(m, z, mdef=mdef)),
                    ("Bhattacharya+13", lambda: gc.c_bhattacharya13(sig, d, mdef=mdef))):
        try:
            out[name] = np.asarray(f(), float)
        except ValueError:
            pass
    if mdef == "200c":
        kappa = gc.DIEMER19["median"]["kappa"]
        _, slope = sigma_and_slope(lin.k, lin.pk, kappa**3 * m, a, om, 2.775e11 * om)
        n_eff = -6.0 * slope - 3.0
        da = 1e-3
        alpha = (np.log(growth(a * (1 + da), om)) - np.log(growth(a * (1 - da), om))) / (2 * da)
        out["Diemer & Joyce 19"] = np.asarray(gc.c_diemer19(sig, n_eff, alpha, statistic="median"), float)
    if mdef == "vir":
        out["Seppi+21"] = np.asarray(gc.c_seppi21(sig, z, mdef="vir"), float)
    return out


def hmcode(cosmo, z):
    """Return (k, P) of HMcode-2020 (Mead et al. 2021) from CAMB at redshift z, h/Mpc and (Mpc/h)^3."""
    import camb

    h = cosmo["h"]
    pars = camb.set_params(H0=100.0 * h, ombh2=cosmo["omega_b"] * h * h,
                           omch2=(cosmo["omega_m"] - cosmo["omega_b"]) * h * h, mnu=0.0, num_massive_neutrinos=0,
                           As=cosmo["A_s_1e9"] * 1e-9, ns=cosmo["n_s"], WantTransfer=True, kmax=60.0,
                           redshifts=[max(float(z), 0.0)], NonLinear=camb.model.NonLinear_both,
                           halofit_version="mead2020")
    res = camb.get_results(pars)
    k, _, pk = res.get_matter_power_spectrum(minkh=1e-3, maxkh=30.0, npoints=300)
    return np.asarray(k), np.asarray(pk[0])


def col_cosmo(run):
    """Return the colossus cosmology of the run."""
    from colossus.cosmology import cosmology as cc

    c = run.cosmo
    return cc.setCosmology(f"pdn_{c['id']}", params={"flat": True, "H0": 100 * c["h"], "Om0": c["omega_m"],
                           "Ob0": c["omega_b"], "sigma8": c["sigma8"], "ns": c["n_s"], "relspecies": False},
                           persistence="")


def mstar_of(run, lin, z):
    """Return the nonlinear mass M* (sigma(M*, z) = 1.686), Msun/h."""
    m = np.geomspace(1e9, 1e16, 400)
    sig = sigma_of(run, lin, m, z, "200m")
    return float(np.exp(np.interp(np.log(1.686), np.log(sig[::-1]), np.log(m[::-1]))))


class Run:
    def __init__(self, data, suite_path, run_id):
        self.id, self.data = run_id, Path(data)
        self.suite = spec.load(suite_path)
        self.cosmo = self.suite["cosmologies"][0]
        g = self.suite["geometries"][0]
        self.box, self.n = float(g["box"]), int(g["N"])
        self.mp = float(cosmology.particle_mass(self.box, self.n, self.cosmo["omega_m"]))
        self.files = sorted(glob.glob(str(self.data / "runs" / run_id / "products" / "out_*.h5")))
        self.a = np.array([h5py.File(p, "r").attrs["a"] for p in self.files])
        self.z = 1 / self.a - 1

    def at(self, z):
        i = int(np.argmin(np.abs(self.z - z)))
        return i, float(self.z[i]), load(self.files[i])


def growth(a, om):
    return float(cosmology.growth_factor(a, om) / cosmology.growth_factor(1.0, om))


def save(fig, out, name):
    fig.tight_layout()
    fig.savefig(out / f"{name}.png", dpi=110)
    plt.close(fig)
    return f"{out.name}/{name}.png"


def figures(run, out, lin):
    """Return [(product, file, caption)], one figure per product."""
    figs, snaps = [], [run.at(z) for z in Z_SHOW]
    zlab = [f"z = {z:.2f}" for _, z, _ in snaps]
    om = run.cosmo["omega_m"]

    def plin(z):
        return lin.pk * growth(1 / (1 + z), om) ** 2

    # spectra/mm
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.6))
    for (_i, z, p), c, lab in zip(snaps, COL, zlab, strict=False):
        d, at = p["spectra/mm"]
        for f, ls in zip(at["folds"], ("-", "--", ":", "-."), strict=False):
            s = d["fold"] == f
            ax[0].loglog(d["k"][s], d["pk"][s] - at["shot_noise"], ls, color=c,
                         label=f"{lab}, fold {f}" if c == COL[0] else None)
        ax[0].loglog(lin.k, plin(z), color=c, lw=0.6, alpha=0.5)
        kh, ph = hmcode(run.cosmo, z)
        ax[0].loglog(kh, ph, ":", color=c, lw=1.0)
        r = (d["pk"] - at["shot_noise"]) / np.interp(d["k"], lin.k, plin(z))
        ax[1].semilogx(d["k"], r, ".", ms=3, color=c, label=lab)
        ax[1].semilogx(kh, ph / np.interp(kh, lin.k, plin(z)), ":", color=c, lw=1.0)
    ax[0].axvline(at["k_nyquist_particles"], color="k", lw=0.5)
    ax[0].set(xlabel="k [h/Mpc]", ylabel="P_mm - shot noise [(Mpc/h)^3]", xlim=(0.02, 20), ylim=(1e-2, 1e5))
    ax[1].set(xlabel="k [h/Mpc]", ylabel="P_mm / P_lin", xlim=(0.02, 20), yscale="log")
    ax[0].legend(fontsize=6)
    ax[1].legend(fontsize=7)
    figs.append(("spectra/mm", save(fig, out, "spectra_mm"),
                 "Matter power spectrum, shot noise subtracted, with the folds joined (line style), against linear "
                 "theory (thin lines) and HMcode-2020 (Mead et al. 2021, CAMB; dotted); right, the ratio to linear "
                 "theory. The vertical line is the Nyquist "
                 "frequency of the particles."))

    # spectra/modes
    fig, ax = plt.subplots(figsize=(5, 3.6))
    for (_i, _z, p), c, lab in zip(snaps, COL, zlab, strict=False):
        d, at = p["spectra/modes"]
        k = 2 * np.pi / run.box * np.sqrt((d["index"] ** 2).sum(1))
        pk = np.abs(d["delta"]) ** 2 / run.box**3
        e = np.geomspace(k.min(), k.max(), 25)
        idx = np.digitize(k, e)
        kb = [k[idx == j].mean() for j in range(1, len(e)) if (idx == j).any()]
        pb = [pk[idx == j].mean() for j in range(1, len(e)) if (idx == j).any()]
        ax.loglog(k[::7], pk[::7], ",", color=c, alpha=0.3)
        ax.loglog(kb, pb, "o", ms=3, color=c, label=lab)
        kh, ph = hmcode(run.cosmo, _z)
        sel = (kh >= k.min()) & (kh <= k.max())
        ax.loglog(kh[sel], ph[sel], ":", color=c, lw=1.0)
        sl = (lin.k >= k.min()) & (lin.k <= k.max())
        ax.loglog(lin.k[sl], plin(_z)[sl], color=c, lw=0.6, alpha=0.6)
    ax.set(xlabel="|k| [h/Mpc]", ylabel="|delta_k|^2 / V [(Mpc/h)^3]", ylim=(1, None))
    ax.legend(fontsize=7)
    figs.append(("spectra/modes", save(fig, out, "spectra_modes"),
                 f"The matter modes kept, |k| <= {snaps[0][2]['spectra/modes'][1]['kmax']:g} h/Mpc: every 7th mode "
                 "(dots) and their mean in shells (circles), against linear theory (thin lines) and HMcode-2020 "
                 "(dotted)."))

    # spectra/hm and hh
    from colossus.lss import bias as cb

    for kind, lab_ in (("hm", "halo-matter"), ("hh", "halo-halo, shot noise subtracted")):
        fig, ax = plt.subplots(1, 2, figsize=(9, 3.6))
        for a_, (_i, z, p) in zip(ax, (snaps[0], snaps[2]), strict=False):
            d, at = p[f"spectra/{kind}/200m"]
            mm = p["spectra/mm"][0]
            ok = np.where(d["n_halos"] >= 200)[0]
            for j, c in zip(ok[:: max(1, len(ok) // 5)], COL, strict=False):
                pk = d["pk"][j] - (d["shot_noise"][j] if kind == "hh" else 0)
                a_.loglog(d["k"], pk, color=c, label=f"M200m {d['mass_edges'][j]:.1e}-{d['mass_edges'][j + 1]:.1e}")
                bt = float(cb.haloBias(np.sqrt(d["mass_edges"][j] * d["mass_edges"][j + 1]), z, "200m",
                                       model="tinker10"))
                a_.loglog(mm["k"], bt ** (1 if kind == "hm" else 2) * mm["pk"], ":", color=c, lw=1.0)
            a_.loglog(mm["k"], mm["pk"], "k", lw=0.6, label="P_mm")
            a_.set(xlabel="k [h/Mpc]", ylabel=f"P_{kind} [(Mpc/h)^3]", title=f"z = {z:.2f}", xlim=(0.02, 5))
            a_.legend(fontsize=5)
        figs.append((f"spectra/{kind}/<mdef>", save(fig, out, f"spectra_{kind}"),
                     f"The {lab_} power spectrum at 200m in five mass bins of at least 200 haloes, folds joined, "
                     "with the matter power spectrum; dotted, b P_mm (hm) or b^2 P_mm (hh) with b of Tinker et al. "
                     "(2010) at the centre of the bin."))

    # hmf, all four definitions
    fig, ax = plt.subplots(2, 4, figsize=(12, 5), sharex=True, gridspec_kw={"height_ratios": (2, 1)})
    from colossus.lss import mass_function as mf

    gates.tinker08(np.array([1e13]), 0.0, run.cosmo)  # sets the cosmology in colossus
    model = {"200m": ("tinker08", "200m"), "vir": ("comparat17", "vir"), "200c": ("despali16", "200c"),
             "500c": ("despali16", "500c")}
    for col, md in enumerate(("200m", "vir", "200c", "500c")):
        for (_i, z, p), c, lab in zip(snaps, COL, zlab, strict=False):
            d, at = p[f"hmf/{md}"]
            s = (d["counts"] >= 10) & (d["mean_mass"] >= 100 * run.mp)
            if not s.any():
                continue
            m = d["mean_mass"][s]
            th = mf.massFunction(m, z, mdef=model[md][1], model=model[md][0], q_out="dndlnM")
            ax[0, col].errorbar(m, d["dndlnm"][s], d["dndlnm_err"][s], fmt="o", ms=2, color=c, label=lab)
            ax[0, col].loglog(m, th, color=c, lw=0.7)
            ax[1, col].errorbar(m, d["dndlnm"][s] / th, d["dndlnm_err"][s] / th, fmt="o", ms=2, color=c)
        ax[0, col].set(title=f"{md}: {model[md][0]}", ylabel="dn/dlnM [(Mpc/h)^-3]")
        ax[1, col].set(xscale="log", ylim=(0.7, 1.3), xlabel=f"M{md} [Msun/h]", ylabel="ratio")
        ax[1, col].axhline(1, color="k", lw=0.5)
    ax[0, 0].legend(fontsize=6)
    figs.append(("hmf/<mdef>", save(fig, out, "hmf"),
                 "Mass function of the distinct haloes at the four mass definitions, bins of at least 10 haloes "
                 "above 100 particles, against Tinker et al. (2008) at 200m, Comparat et al. (2017) at vir and "
                 "Despali et al. (2016) at 200c and 500c (colossus); Poisson errors."))


    # hmf against the CSST emulator
    emu = csst(run.cosmo)
    fig, ax = plt.subplots(1, len(CSST_PAIRS), figsize=(14, 3.4), sharey=True)
    for a_, (md, cmd) in zip(ax, CSST_PAIRS, strict=True):
        for zt, c in zip(Z_SHOW, COL, strict=False):
            r = csst_ratio(run, emu, md, cmd, zt, 100)
            if r is not None:
                a_.errorbar(r[0], r[1], r[1] * r[2], fmt="o", ms=2, color=c, label=f"z = {r[3]:.2f}")
        a_.axhline(1, color="k", lw=0.5)
        a_.axvline(500 * run.mp, color="k", ls=":", lw=0.7)
        a_.set(xscale="log", ylim=(0.7, 1.3), xlabel=f"M{md} [Msun/h]", title=f"{md} / CSST {cmd}")
    ax[0].set_ylabel("n(bin) / CSST")
    ax[0].legend(fontsize=6)
    figs.append(("hmf/<mdef> against the CSST emulator", save(fig, out, "hmf_csst"),
                 "Halo counts per 0.1-dex bin (bins of at least 100 haloes above 100 particles) over those of the "
                 "CSST emulator (CEmulator), n(>M_lo) - n(>M_hi), for our Rockstar masses (bound particles) against "
                 "its Rockstar M200m and Mvir with bound particles, its Mvir with all particles, and its FoF M200c; "
                 "the dotted line marks 500 particles."))

    # bias
    from colossus.lss import bias as cb

    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
    for (_i, z, p), c, lab in zip(snaps, COL, zlab, strict=False):
        d, at = p["bias/200m"]
        s = np.isfinite(d["b_fit_hm"])
        ax[0].errorbar(d["mean_mass"][s], d["b_fit_hm"][s], d["b_fit_hm_err"][s], fmt="o", ms=3, color=c,
                       label=f"{lab}: b0 fit" if s.any() else None)
        m, bl, be = large_scale_bias(p, run.mp)
        ax[0].errorbar(m, bl, be, fmt="s", mfc="none", ms=3, color=c, label=f"{lab}: <P_hm/P_mm>, k <= {K_LS}")
        mm = np.geomspace(d["mass_edges"][0], d["mass_edges"][-1], 50)
        ax[0].plot(mm, cb.haloBias(mm, z, "200m", model="tinker10"), color=c, lw=0.7)
    ax[0].set(xscale="log", yscale="log", xlabel="M200m [Msun/h]", ylabel="large-scale bias")
    ax[0].legend(fontsize=5)
    _i, z, p = snaps[0]
    hm, _ = p["spectra/hm/200m"]
    mmd = p["spectra/mm"][0]
    ok = np.where(hm["n_halos"] >= 200)[0]
    for j, c in zip(ok[:: max(1, len(ok) // 5)], COL, strict=False):
        pmm = np.interp(hm["k"], mmd["k"], mmd["pk"])
        ax[1].semilogx(hm["k"], hm["pk"][j] / pmm, ".-", ms=3, color=c,
                       label=f"M200m {hm['mass_edges'][j]:.1e}-{hm['mass_edges'][j + 1]:.1e}")
    ax[1].axvline(K_LS, color="k", ls=":", lw=0.7)
    ax[1].set(xlabel="k [h/Mpc]", ylabel="b(k) = P_hm / P_mm", title=f"z = {z:.2f}", xlim=(0.02, 3), ylim=(0.5, 5))
    ax[1].legend(fontsize=5)
    figs.append(("bias/<mdef>", save(fig, out, "bias"),
                 "Left: large-scale bias at 200m, the fit b0 of b0 + b2 k^2 to P_hm / P_mm at k <= 0.08 h/Mpc "
                 f"(filled, where the box has enough shells) and the mean of P_hm / P_mm over the shells with "
                 f"k <= {K_LS} h/Mpc weighted by the inverse of their variance (open), against Tinker et al. (2010) "
                 "(lines); right, the scale-dependent bias b(k) at z = 0 in five mass bins, with the limit of "
                 "the mean (dotted)."))

    # large-scale bias from P_hh against P_hm
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    ratios = []
    for (_i, _z, p), c, lab in zip(snaps, COL, zlab, strict=False):
        m1, b1, e1 = large_scale_bias(p, run.mp, method="hm")
        m2, b2, e2 = large_scale_bias(p, run.mp, method="hh")
        common = np.intersect1d(m1, m2)
        i1, i2 = np.searchsorted(m1, common), np.searchsorted(m2, common)
        ax[0].errorbar(b1[i1], b2[i2], xerr=e1[i1], yerr=e2[i2], fmt="o", ms=2.5, color=c, label=lab, lw=0.8)
        ax[1].semilogx(common, e2[i2] / e1[i1], "o-", ms=3, color=c, label=lab)
        ratios += list(e2[i2] / e1[i1])
    lim = (0.6, 8)
    ax[0].plot(lim, lim, "k", lw=0.5)
    ax[0].set(xscale="log", yscale="log", xlim=lim, ylim=lim, xlabel="b from P_hm / P_mm",
              ylabel="b from sqrt((P_hh - shot noise) / P_mm)")
    ax[1].axhline(1, color="k", lw=0.5)
    ax[1].set(xlabel="M200m [Msun/h]", ylabel="error of b(P_hh) / error of b(P_hm)", ylim=(0.9, None))
    ax[0].legend(fontsize=6)
    BIAS_HH_RATIO[:] = [float(np.min(ratios)), float(np.median(ratios)), float(np.max(ratios)), len(ratios)]
    figs.append(("bias from P_hh against P_hm", save(fig, out, "bias_hh_hm"),
                 f"Large-scale bias at 200m from the shells with k <= {K_LS} h/Mpc, per mass bin of at least 100 "
                 "haloes: from P_hh (shot noise subtracted) against from P_hm, with their errors from the Gaussian "
                 "covariance of the modes; right, the ratio of the two errors. The error of b(P_hh) is "
                 f"{BIAS_HH_RATIO[1]:.1f} times that of b(P_hm) (median of {BIAS_HH_RATIO[3]} bins, range "
                 f"{BIAS_HH_RATIO[0]:.1f}-{BIAS_HH_RATIO[2]:.1f}): the sample variance of the field cancels in "
                 "P_hm / P_mm, not in P_hh / P_mm, and the shot noise enters P_hh."))

    # conc: the relations of ggah_mod at their own mass definitions
    fig, ax = plt.subplots(2, 3, figsize=(13, 7), sharex=True)
    for row, (_i, z, p) in enumerate((snaps[0], snaps[2])):
        for col, md in enumerate(("200m", "200c", "vir")):
            a_ = ax[row, col]
            d, at = p[f"conc/{md}"]
            s_ = np.isfinite(d["c50"]) & (d["mean_mass"] >= CONC_MIN * run.mp)
            if not s_.any():
                continue
            m = d["mean_mass"][s_]
            a_.fill_between(m, d["c16"][s_], d["c84"][s_], color="0.8", label="this run, 16-84 per cent")
            a_.plot(m, d["c50"][s_], "ko", ms=3, label="this run, median")
            mm = np.geomspace(m.min(), m.max(), 40)
            for (name, c_), col_ in zip(cm_models(run, lin, mm, z, md).items(), COL + ("#555555",), strict=False):
                a_.plot(mm, c_, color=col_, lw=1.1, label=name)
            a_.set(xscale="log", ylabel=f"c{md}", title=f"{md}, z = {z:.2f}")
            if row == 1:
                a_.set_xlabel(f"M{md} [Msun/h]")
            a_.legend(fontsize=5)
    figs.append(("conc/<mdef>", save(fig, out, "conc"),
                 "Concentration c = R_Delta / r_s at 200m, 200c and vir, median and 16-84 per cent range of the "
                 "haloes above " + f"{CONC_MIN}" + " particles, at z = 0 and 1, against the relations of ggah_mod "
                 "(ggah_mod.halos.concentration) calibrated at that mass definition: Duffy et al. (2008), Dutton & "
                 "Maccio (2014), Klypin et al. (2016), Bhattacharya et al. (2013), Diemer & Joyce (2019, median, "
                 "200c) and Seppi et al. (2021, mean, vir); sigma(M, z) from the run's linear spectrum."))

    # distribution of c_vir against Seppi et al. (2021)
    from ggah_mod.halos import concentration as gc

    fig, ax = plt.subplots(2, 4, figsize=(14, 6), sharey="row")
    for row, (_i, z, p) in enumerate((snaps[0], snaps[2])):
        t, _ = p["halotable/table"]
        mv, cv, w = t["Mvir"], t["Rvir"] / t["rs"], t["weight"]
        edges = np.geomspace(CONC_MIN * run.mp, max(mv.max(), 2 * CONC_MIN * run.mp), 5)
        for j, a_ in enumerate(ax[row]):
            sel = (mv >= edges[j]) & (mv < edges[j + 1]) & (cv > 0)
            if sel.sum() < 30:
                a_.set_title(f"{edges[j]:.1e}-{edges[j + 1]:.1e}: {sel.sum()} haloes")
                continue
            lc = np.log10(cv[sel])
            bins = np.linspace(0, 1.6, 33)
            a_.hist(lc, bins, weights=w[sel], density=True, color="0.7", label=f"this run ({sel.sum()})")
            mmean = float(np.exp(np.average(np.log(mv[sel]), weights=w[sel])))
            sig = float(sigma_of(run, lin, np.array([mmean]), z, "vir")[0])
            cref = float(np.asarray(gc.c_seppi21(sig, z, mdef="vir")))
            cg = 10 ** np.linspace(0, 1.6, 200)
            pdf = np.asarray(gc.seppi21_pdf(cg, cref, sig, z, anchor="mean")) * cg * np.log(10)
            a_.plot(np.log10(cg), pdf, color=COL[1], label="Seppi+21, its mean")
            cm = float(np.average(cv[sel], weights=w[sel]))
            pdf2 = np.asarray(gc.seppi21_pdf(cg, cm, sig, z, anchor="mean")) * cg * np.log(10)
            a_.plot(np.log10(cg), pdf2, "--", color=COL[0], label="Seppi+21 shape, measured mean")
            a_.set(title=f"Mvir {edges[j]:.1e}-{edges[j + 1]:.1e}, z = {z:.2f}", xlabel="log10 c_vir")
            a_.legend(fontsize=5)
        ax[row, 0].set_ylabel("probability density")
    figs.append(("conc distribution", save(fig, out, "conc_distribution"),
                 f"Distribution of c_vir = R_vir / r_s of the haloes above {CONC_MIN} particles in four mass bins "
                 "at z = 0 "
                 "and 1 (from halotable/table, weighted by its sampling weights), against the generalised-gamma "
                 "distribution of Seppi et al. (2021) from ggah_mod: with its own mean c_vir(sigma, z) (solid) and "
                 "with its shape at the measured mean (dashed)."))

    # bnl: beta^NL against Mead & Verde (2021), and sigma(R)
    from ggah_mod.halos import beyond_linear_bias as mv

    fig, ax = plt.subplots(2, 3, figsize=(13, 7))
    for row, (_i, z, p) in enumerate((snaps[0], snaps[2])):
        d, at = p["bnl/200m"]
        k = d["k"]
        good = [j for j in range(len(d["nu_mean"])) if np.isfinite(d["beta"][j, j]).sum() >= 8]
        if not good:
            continue
        lo, mid, hi = good[0], good[len(good) // 2], good[-1]
        pk_cb = lin.pk * growth(1 / (1 + z), om) ** 2
        tab = mv.table_at(k, k=lin.k, pk_cb=pk_cb)
        for col, pairs in enumerate(((lo, lo), (mid, mid), (lo, hi))):
            a_ = ax[row, col]
            for (i1, i2), c in zip((pairs, (good[min(1, len(good) - 1)], pairs[1])), COL, strict=False):
                y, e = d["beta"][i1, i2], d["beta_err"][i1, i2]
                ok = np.isfinite(y)
                n1, n2 = d["nu_mean"][i1], d["nu_mean"][i2]
                a_.errorbar(k[ok], y[ok], e[ok], fmt="o", ms=3, color=c, label=f"this run, nu = {n1:.2f}, {n2:.2f}")
                model = np.asarray(mv.beta_nl(k, np.array([n1]), np.array([n2]), table=tab))[:, 0, 0]
                a_.plot(k, model, "-", color=c, lw=1.4, label="Mead & Verde (2021)")
            a_.axhline(0, color="k", lw=0.5)
            a_.set(xscale="log", xlim=(k[np.isfinite(d["beta"][lo, lo])].min() * 0.8, k.max() * 1.1),
                   ylim=(-1.0, 3.0), xlabel="k [h/Mpc]", ylabel="beta^NL", title=f"z = {z:.2f}")
            a_.legend(fontsize=6)
    figs.append(("bnl/<mdef>", save(fig, out, "bnl"),
                 "Nonlinear halo bias beta^NL(k, nu1, nu2) at 200m (Mead & Verde 2021, eq. 23-24) for pairs of "
                 "peak-height bins, low-low, middle-middle and low-high, at z = 0 and 1, with its errors, against "
                 "the Mead & Verde (2021) MultiDark table rescaled to this cosmology through sigma(R) (Angulo & White "
                 "2010), as implemented in ggah_mod.halos.beyond_linear_bias."))
    fig, ax = plt.subplots(figsize=(5, 3.6))
    for (_i, _z, p2), c, lab in zip(snaps, COL, zlab, strict=False):
        s2, at2 = p2["bnl/sigma"]
        ax.loglog(s2["r"], s2["sigma"] * at2["growth"], color=c, label=lab)
        ax.loglog(s2["r"], col_cosmo(run).sigma(s2["r"], _z), ":", color="k", lw=0.8)
    ax.axhline(1.686, color="k", lw=0.5)
    ax.set(xlabel="R [Mpc/h]", ylabel="sigma(R, z)")
    ax.legend(fontsize=7)
    figs.append(("bnl/sigma", save(fig, out, "bnl_sigma"),
                 "sigma(R) of the box's linear field grown to each redshift, which sets the peak heights nu = "
                 "delta_c / sigma of beta^NL, against colossus (Eisenstein & Hu transfer function; dotted); the "
                 "horizontal line is delta_c = 1.686."))

    # profiles
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.6))
    rho_m = 2.775e11 * om
    for a_, (_i, z, p) in zip(ax, (snaps[0], snaps[2]), strict=False):
        d, at = p["profiles/200m"]
        if len(d["mass"]) == 0:
            continue
        re = d["r_edges"]
        rc = np.sqrt(re[1:] * re[:-1])
        shell = 4 * np.pi / 3 * (re[1:] ** 3 - re[:-1] ** 3)
        e = np.quantile(d["mass"], (0, 0.33, 0.66, 1.0))
        for j, c in zip(range(3), COL, strict=False):
            s = (d["mass"] >= e[j]) & (d["mass"] <= e[j + 1])
            rho = (d["counts"][s] * at["particle_mass"] / (shell[None] * d["radius"][s, None] ** 3)).mean(0) / rho_m
            a_.loglog(rc, rho * rc**2, color=c, lw=1.6, label=f"M200m {e[j]:.1e}-{e[j + 1]:.1e} ({s.sum()})")
            cc = float(np.nanmedian(d["radius"][s] / d["rs"][s]))
            nu = 1.686 / float(sigma_of(run, lin, np.array([np.median(d["mass"][s])]), z, "200m")[0])
            alpha = 0.155 + 0.0095 * nu**2
            x = np.geomspace(re[0], re[-1], 200)
            for prof, ls in ((lambda y: 1 / (y * (1 + y) ** 2), ":"),
                             (lambda y, al=alpha: np.exp(-2 / al * (y**al - 1)), "--")):
                xi = np.linspace(1e-5, 1, 4000)
                amp = 200.0 / (3 * np.trapezoid(xi**2 * prof(cc * xi), xi))
                a_.loglog(x, amp * prof(cc * x) * x**2, ls, color=c, lw=0.9)
        a_.plot([], [], "k:", lw=0.9, label="NFW, median c200m of the stack")
        a_.plot([], [], "k--", lw=0.9, label="Einasto, same r_s, alpha = 0.155 + 0.0095 nu^2")
        a_.set(xlabel="r / R200m", ylabel="(rho / rho_m) (r/R200m)^2", title=f"z = {z:.2f}")
        a_.legend(fontsize=6)
    figs.append(("profiles/<mdef>", save(fig, out, "profiles"),
                 "Stacked density profiles of the haloes above 1 000 particles, in three mass terciles, out to "
                 "5 R200m, against an NFW profile with the median c200m = R200m / r_s of the stack (dotted) and an "
                 "Einasto profile with the same r_-2 = r_s and alpha = 0.155 + 0.0095 nu^2 (Gao et al. 2008; "
                 "dashed), both holding M200m within R200m; beyond R200m the stacks add the matter around the "
                 "haloes, which the profiles of one halo do not."))

    # halostats/bias2
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.6))
    for (_i, _z, p), c, lab in zip(snaps, COL, zlab, strict=False):
        d, at = p["halostats/bias2"]
        s = np.isfinite(d["b1"][1])
        ax[0].plot(d["b1"][1][s], d["b2"][1][s], "o-", ms=2, color=c, label=lab)
        ax[1].plot(d["b1"][1][s], d["bs2"][1][s], "o-", ms=2, color=c)
    x = np.linspace(0.8, 6, 50)
    ax[0].plot(x, 0.412 - 2.143 * x + 0.929 * x**2 + 0.008 * x**3, "k--", lw=0.7, label="Lazeyras+16")
    ax[1].plot(x, -2 / 7 * (x - 1), "k--", lw=0.7, label="Lagrangian -2/7 (b1 - 1)")
    ax[0].set(xlabel="b1", ylabel="b2")
    ax[1].set(xlabel="b1", ylabel="bs2")
    ax[0].legend(fontsize=6)
    ax[1].legend(fontsize=6)
    figs.append(("halostats/bias2", save(fig, out, "halostats_bias2"),
                 f"Second-order biases b2 and bs2 against b1 at 200m, operators smoothed over "
                 f"R = {snaps[0][2]['halostats/bias2'][0]['r_smooth'][1]:g} Mpc/h, against Lazeyras et al. (2016) "
                 "and the Lagrangian relation of bs2."))

    # halostats/modes: the bias of each mode against the matter modes
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
    for (_i, z, p), c, lab in zip((snaps[0], snaps[2]), COL, (zlab[0], zlab[2]), strict=False):
        d, at = p["halostats/modes"]
        dm, _ = p["spectra/modes"]
        lut = {tuple(v): x for v, x in zip(dm["index"].tolist(), dm["delta"], strict=True)}
        dmat = np.array([lut.get(tuple(v), np.conj(lut.get(tuple(-np.array(v)), np.nan)))
                         for v in d["index"].tolist()])
        k = 2 * np.pi / run.box * np.sqrt((d["index"] ** 2).sum(1))
        ok = np.isfinite(dmat)
        ms, bs, es = [], [], []
        for j in np.where(d["n_halos"] >= 50)[0]:
            num = (d["delta"][j][ok] * np.conj(dmat[ok])).real
            den = np.abs(dmat[ok]) ** 2
            bj = num.sum() / den.sum()
            res = num - bj * den
            ms.append(np.sqrt(d["mass_edges"][j] * d["mass_edges"][j + 1]))
            bs.append(bj)
            es.append(np.sqrt((res**2).sum()) / den.sum())
            if z < 0.01 and j == np.where(d["n_halos"] >= 200)[0][-1]:
                ax[1].semilogx(k[ok], num / den, ".", ms=4, color=COL[3],
                               label=f"M200m {d['mass_edges'][j]:.1e}, {d['n_halos'][j]} haloes, z = 0")
                ax[1].axhline(bj, color=COL[3], lw=1.0, label=f"all modes: b = {bj:.2f} +- {es[-1]:.2f}")
        ax[0].errorbar(ms, bs, es, fmt="o", ms=3, color=c, label=f"{lab}, {ok.sum()} modes")
        mm_ = np.geomspace(min(ms), max(ms), 50)
        ax[0].plot(mm_, cb.haloBias(mm_, z, "200m", model="tinker10"), color=c, lw=0.8)
    ax[0].set(xscale="log", yscale="log", xlabel="M200m [Msun/h]", ylabel="b from the halo modes")
    ax[0].legend(fontsize=6)
    ax[1].set(xlabel="|k| [h/Mpc]", ylabel="Re(delta_h delta_m*) / |delta_m|^2", ylim=(-2, 8))
    ax[1].legend(fontsize=6)
    figs.append(("halostats/modes", save(fig, out, "halostats_modes"),
                 f"halostats/modes keeps the Fourier modes of the halo density field, delta_h(k), of every mode with "
                 f"|k| <= {at['k_fit']:g} h/Mpc ({len(d['index'])} modes, on a {at['ng']}^3 mesh) per mass bin: the "
                 "inputs of the fits of b1, b2 and bs2 (halostats/bias2), kept so that they can be redone without "
                 "the particles. Left, the bias from all those modes against the matter modes of the same wavevectors "
                 "(spectra/modes), sum Re(delta_h delta_m*) / sum |delta_m|^2, per mass bin of at least 50 haloes at "
                 "z = 0 and 1, with the error from the scatter of the modes, against Tinker et al. (2010) (lines); "
                 "right, the ratio mode by mode in one bin, whose scatter is the shot noise of the haloes."))

    # halostats/secondary
    fig, ax = plt.subplots(1, 5, figsize=(14, 3.2), sharey=True)
    i, z, p = snaps[0]
    d, at = p["halostats/secondary"]
    props = at["properties"].split(",")
    m = np.sqrt(d["mass_edges"][1:] * d["mass_edges"][:-1])
    for j, a_ in enumerate(ax):
        for s, c, lab in ((0, "k", "all"), (1, COL[0], "lower quartile"), (2, COL[1], "upper quartile")):
            ok = np.isfinite(d["b"][j, :, s])
            a_.errorbar(m[ok], d["b"][j, ok, s], d["b_err"][j, ok, s], fmt="o-", ms=2, color=c, label=lab)
        a_.plot(m, cb.haloBias(m, z, "200m", model="tinker10"), "k:", lw=1.0,
                label="Tinker+10" if j == 0 else None)
        a_.set(xscale="log", title=props[j], xlabel="M200m [Msun/h]")
    ax[0].set_ylabel("b")
    ax[0].legend(fontsize=6)
    figs.append(("halostats/secondary", save(fig, out, "halostats_secondary"),
                 f"Secondary (assembly) bias at z = {z:.2f}: the bias of the lower and upper quartiles of each "
                 "property at fixed mass, with the bias of all haloes of Tinker et al. (2010) (dotted). Published "
                 "assembly-bias trends (e.g. Gao & White 2007; Sato-Polito et al. 2019) give the sign: at these "
                 "masses, higher concentration and lower spin for lower bias."))

    # halotable/mc and mxs, with the literature
    from ggah_mod.halos import concentration as gc

    fig, ax = plt.subplots(1, 3, figsize=(14, 3.8))
    i, z, p = snaps[0]
    d, at = p["halotable/mc/200m"]
    ax[0].pcolormesh(d["log10m_edges"], d["log10c_edges"], np.log10(d["counts"].T + 0.5), cmap="Greys")
    mm_ = np.geomspace(50 * run.mp, 3e15, 50)
    for (name, c_), col_ in zip(cm_models(run, lin, mm_, z, "200m").items(), COL, strict=False):
        ax[0].plot(np.log10(mm_), np.log10(c_), color=col_, lw=1.2, label=name)
    ax[0].set(xlabel="log10 M200m", ylabel="log10 c200m", xlim=(np.log10(50 * run.mp), 15.5))
    ax[0].legend(fontsize=6)
    t, _ = p["halotable/table"]
    lam = t["spin_bullock"]
    for (lo, hi), c in zip(((12.5, 13.0), (13.0, 13.5), (13.5, 14.5)), COL, strict=False):
        sel = (np.log10(t["M200m"]) >= lo) & (np.log10(t["M200m"]) < hi) & (lam > 0)
        ax[1].hist(np.log10(lam[sel]), np.linspace(-3, 0, 31), weights=t["weight"][sel], density=True,
                   histtype="step", color=c, label=f"log10 M200m {lo}-{hi} ({sel.sum()})")
    x = np.linspace(-3, 0, 200)
    lam0, sig = 0.035, 0.5
    ax[1].plot(x, np.log(10) * np.exp(-(np.log(10**x / lam0)) ** 2 / (2 * sig**2)) / (np.sqrt(2 * np.pi) * sig),
               "k:", lw=1.2, label="Bullock+01 lognormal (0.035, 0.5)")
    ax[1].set(xlabel="log10 spin (Bullock)", ylabel="probability density")
    ax[1].legend(fontsize=5)
    d, at = p["halotable/mxs/200m"]
    me = d["log10m_edges"]
    for (lo, hi), c in zip(((12.5, 13.0), (13.0, 13.5), (13.5, 14.5)), COL, strict=False):
        sel = (me[:-1] >= lo) & (me[1:] <= hi)
        cs = d["counts"][sel].sum(0)
        ax[2].step(d["log10xoff_edges"][:-1], cs.sum(0) / max(cs.sum(), 1), where="post", color=c,
                   label=f"{lo}-{hi}")
    ax[2].set(xlabel="log10 Xoff / Rvir", ylabel="fraction")
    ax[2].legend(fontsize=6, title="log10 M200m", title_fontsize=6)
    figs.append(("halotable/mc/<mdef>, halotable/mxs/<mdef>", save(fig, out, "halotable_hist"),
                 f"Halo histograms at z = {z:.2f}: concentration against mass with the c(M) relations of ggah_mod "
                 "at 200m (Duffy et al. 2008; Bhattacharya et al. 2013); the Bullock spin of the halo table in three "
                 "mass ranges against the lognormal of Bullock et al. (2001); and the offset Xoff / Rvir, for which "
                 "no analytic form is used here (Seppi et al. 2021 give its joint distribution with spin and c)."))

    # halotable/table, with the literature
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
    d, at = p["halotable/table"]
    ax[0].scatter(d["M200m"], d["Vmax"], s=1, c=np.log10(d["spin_bullock"]), cmap="viridis")
    mm_ = np.geomspace(d["M200m"].min(), d["M200m"].max(), 50)
    c200 = cm_models(run, lin, mm_, z, "200m")["Bhattacharya+13"]
    r200 = (3 * mm_ / (4 * np.pi * 200 * 2.775e11 * om)) ** (1 / 3) / (1 + z)
    v200 = np.sqrt(4.3009e-9 * mm_ / r200)
    mc = np.log(1 + c200) - c200 / (1 + c200)
    ax[0].plot(mm_, v200 * np.sqrt(0.2162 * c200 / mc), "r-", lw=1.2, label="NFW, c of Bhattacharya+13")
    ax[0].set(xscale="log", yscale="log", xlabel="M200m [Msun/h]", ylabel="Vmax [km/s]")
    ax[0].legend(fontsize=6)
    ax[1].scatter(d["M200m"], d["c_to_a"], s=1, alpha=0.3, label="c/a")
    ax[1].scatter(d["M200m"], d["b_to_a"], s=1, alpha=0.3, label="b/a")
    mstar = mstar_of(run, lin, z)
    ax[1].plot(mm_, 0.54 * (1 + z) ** -0.5 * (mm_ / mstar) ** -0.050, "k:", lw=1.2,
               label=f"Allgood+06 <c/a> (M* = {mstar:.1e})")
    ax[1].set(xscale="log", xlabel="M200m [Msun/h]", ylabel="axis ratio", ylim=(0, 1))
    ax[1].legend(fontsize=6)
    figs.append(("halotable/table", save(fig, out, "halotable_table"),
                 f"The table of {len(d['M200m'])} haloes sampled at most {at['n_per_bin']} per mass bin at "
                 f"z = {z:.2f}: Vmax against mass (colour: spin) with the Vmax of an NFW halo of c200m from "
                 "Bhattacharya et al. (2013); the axis ratios against mass with the mean c/a of Allgood et al. "
                 "(2006), measured within 0.3 Rvir where Rockstar's shapes are at Rvir, which makes them rounder."))

    # subhalos, with Jiang & van den Bosch (2016)
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
    d, at = p["subhalos"]
    mu = 10 ** d["mu_edges"]
    tot = d["counts"].sum(axis=(1, 2))
    pick = [j for j in np.where(tot >= 30)[0]][:: max(1, len(np.where(tot >= 30)[0]) // 4)]
    x = np.geomspace(1e-4, 1, 300)
    jvdb = 0.22 * x**-0.91 * np.exp(-6.0 * x**3.0)
    ncum = np.array([np.trapezoid(jvdb[i_:] / x[i_:], x[i_:]) for i_ in range(len(x))])
    for j, c in zip(pick, COL, strict=False):
        n = d["counts"][j].sum(1)[::-1].cumsum()[::-1] / d["n_hosts"][j]
        ok = n > 0
        ax[0].loglog(mu[:-1][ok], n[ok], "o-", ms=2, color=c,
                     label=f"hosts {d['mass_edges'][j]:.1e}-{d['mass_edges'][j + 1]:.1e} ({d['n_hosts'][j]})")
        ax[0].axvline(10 ** d["mu_complete"][j], color=c, ls=":", lw=0.7)
        re_ = d["r_edges"]
        nr = d["counts"][j].sum(0)
        ax[1].plot(re_[1:], np.cumsum(nr) / max(nr.sum(), 1), color=c)
    ax[0].loglog(x, ncum, "k--", lw=1.2, label="Jiang & van den Bosch 16, evolved")
    ax[0].set(xlabel="mu = Mvir,sub / M200m,host", ylabel="N(> mu) per host", ylim=(1e-3, 30), xlim=(1e-4, 1))
    ax[0].legend(fontsize=5)
    cc = 6.0
    r = np.linspace(0.01, 2, 200)
    mnfw = (np.log(1 + cc * r) - cc * r / (1 + cc * r)) / (np.log(1 + cc) - cc / (1 + cc))
    ax[1].plot(r, mnfw / mnfw[-1], "k--", lw=1.2, label="NFW mass, c = 6")
    ax[1].set(xlabel="r / R200m,host", ylabel="N(< r) / N(< 2 R200m)")
    ax[1].legend(fontsize=6)
    figs.append(("subhalos", save(fig, out, "subhalos"),
                 f"Left, cumulative subhalo mass function per host at z = {z:.2f} for hosts in four mass bins, "
                 "against the evolved function of Jiang & van den Bosch (2016), dN/dln mu = 0.22 mu^-0.91 "
                 "exp(-6 mu^3) (their mu is the bound mass over the host's Mvir, ours Mvir of the subhalo over "
                 "M200m of the host); the dotted lines mark the mu above which subhaloes have at least 50 "
                 "particles; below them the curves are flat because no smaller subhalo is counted. Right, their "
                 "radial distribution (Rockstar's subhaloes lie within the host's Rvir, about 0.8 R200m) against the "
                 "mass profile of an NFW host of c = 6: "
                 "subhaloes are less concentrated than the matter (e.g. Han et al. 2016)."))

    # alignments
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.6))
    d, at = p["alignments"]
    m = np.sqrt(d["mass_edges"][1:] * d["mass_edges"][:-1])
    for r, c in zip(range(len(d["r_smooth"])), COL, strict=False):
        ok = np.isfinite(d["b_k"][r])
        ax[0].errorbar(m[ok], d["b_k"][r, ok], d["b_k_err"][r, ok], fmt="o-", ms=2, color=c,
                       label=f"R = {d['r_smooth'][r]:g} Mpc/h")
    ok = np.isfinite(d["c_to_a_median"])
    ax[1].plot(m[ok], d["b_to_a_median"][ok], "o-", ms=2, label="b/a")
    ax[1].plot(m[ok], d["c_to_a_median"][ok], "o-", ms=2, label="c/a")
    ax[0].set(xscale="log", xlabel="M200m [Msun/h]", ylabel="alignment bias b_K")
    ax[1].plot(m[ok], 0.54 * (1 + z) ** -0.5 * (m[ok] / mstar_of(run, lin, z)) ** -0.050, "k:", lw=1.0,
               label="Allgood+06 <c/a>")
    ax[1].set(xscale="log", xlabel="M200m [Msun/h]", ylabel="median axis ratio")
    ax[0].legend(fontsize=6)
    ax[1].legend(fontsize=6)
    figs.append(("alignments", save(fig, out, "alignments"),
                 f"Shape alignment with the tidal field and median axis ratios of the haloes above "
                 f"{at['min_particles']} particles at z = {z:.2f}, with the mean c/a of Allgood et al. (2006) "
                 "(dotted, within 0.3 Rvir). Alignment biases of haloes are negative and grow with mass "
                 "(Kurita et al. 2021); no fitting form is drawn."))

    # light-cone
    import healpy as hp

    lc = sorted(glob.glob(str(run.data / "runs" / run.id / "lightcone" / "mapsdir_*")))
    pick = lc[len(lc) // 2]
    parts = sorted(glob.glob(pick + "/*.hdf5"), key=lambda s: int(s.split(".")[-2]))
    mp_ = np.concatenate([h5py.File(f, "r")["Maps/Mass"][()] for f in parts])
    hdr = dict(h5py.File(parts[0], "r")["Header"].attrs)
    fig = plt.figure(figsize=(8, 4.5))
    hp.mollview(np.log10(mp_ / mp_.mean() + 0.1), fig=fig.number, title=(
        f"shell {Path(pick).name}: {hdr['ComDistEnd']:.0f}-{hdr['ComDistStart']:.0f} Mpc/h, "
        f"a = {hdr['AscaleStart']:.3f}-{hdr['AscaleEnd']:.3f}"), unit="log10(1 + delta + 0.1)", cmap="magma")
    figs.append(("lightcone", save(fig, out, "lightcone"),
                 f"One of the {len(lc)} HEALPix mass shells (Nside = {hdr['Nside']}, the test value; production "
                 "uses 1 024)."))

    # catalogues and merger trees
    cat = run.data / "runs" / run.id / "catalogues"
    hl = sorted(glob.glob(str(cat / "hlists" / "hlist_*.list.gz")), key=lambda s: float(Path(s).name[6:-8]))
    with gzip.open(hl[-1], "rt") as f:
        head = f.readline().lstrip("#").split()
        cols = {h.split("(")[0]: i for i, h in enumerate(head)}
        rows = np.loadtxt(f, comments="#", usecols=(cols["pid"], cols["Mvir"], cols["Halfmass_Scale"],
                                                   cols["Mpeak"]))
    host = rows[:, 0] == -1
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.6))
    ax[0].scatter(rows[host, 1], rows[host, 2], s=1, alpha=0.3)
    e = np.geomspace(100 * run.mp, rows[host, 1].max(), 12)
    ix = np.digitize(rows[host, 1], e)
    ax[0].plot([np.sqrt(e[j - 1] * e[j]) for j in range(1, len(e)) if (ix == j).sum() > 10],
               [np.median(rows[host, 2][ix == j]) for j in range(1, len(e)) if (ix == j).sum() > 10], "r-o", ms=3)
    ax[0].set(xscale="log", xlim=(100 * run.mp, None), xlabel="Mvir [Msun/h]", ylabel="half-mass scale factor")
    outs = sorted(glob.glob(str(cat / "out_*.list.gz")), key=lambda s: int(Path(s).name[4:-8]))[::10]
    zs, ns = [], []
    for o in outs:
        with gzip.open(o, "rt") as f:
            a_ = next(float(x.split("=")[1]) for x in f if x.startswith("#a ="))
            ns.append(sum(1 for x in f if not x.startswith("#")))
        zs.append(1 / a_ - 1)
    ax[1].semilogy(zs, ns, "o-", ms=3)
    ax[1].set(xlabel="z", ylabel="haloes in out_<k>.list")
    figs.append(("catalogues, merger trees", save(fig, out, "catalogues"),
                 f"Left, from the merger trees (consistent-trees, {len(hl)} hlists): the scale factor at which the "
                 "distinct haloes at z = 0 had half their mass, against their mass, with the median; right, the "
                 "number of Rockstar haloes (hosts and subhaloes) in every 10th catalogue."))
    return figs


def window_n(m0, z, cosmo):
    lnm = np.log(10.0) * np.linspace(m0 - HALF, m0 + HALF, 51)
    dn = gates.tinker08(np.exp(lnm), z, cosmo)
    from colossus.lss import bias as cb

    n = np.trapezoid(dn, lnm)
    return n, np.trapezoid(dn * cb.haloBias(np.exp(lnm), z, "200m", model="tinker10"), lnm) / n


def precision(run, lin, slnc):
    """Measured and predicted fractional errors per 0.5-dex window of M200m at z = 0.25 (scripts/70)."""
    i, z, p = run.at(Z_PREC)
    om, V = run.cosmo["omega_m"], run.box**3
    k = np.geomspace(2 * np.pi / run.box, KMAX_B, 300)
    sp = np.trapezoid(V / (2 * np.pi**2) * k**2 * np.interp(k, lin.k, lin.pk) * growth(1 / (1 + z), om) ** 2, k)
    h, _ = p["hmf/200m"]
    b, _ = p["bias/200m"]
    c, _ = p["conc/200m"]
    out = {"z": z, "output": i, "box": run.box, "particle_mass": run.mp, "log10M": [], "measured": {}, "predicted": {}}
    for q in ("dn/dM", "b", "c"):
        out["measured"][q], out["predicted"][q] = [], []
    centres = np.round(np.arange(10.0, 15.6, 0.25), 2)
    for m0 in centres:
        lo, hi = 10 ** (m0 - HALF), 10 ** (m0 + HALF)
        out["log10M"].append(float(m0))
        n, bt = window_n(m0, z, run.cosmo)
        for q in ("dn/dM", "b", "c"):
            ok = lo >= NP[q] * run.mp
            meas = pred = None
            if ok and q == "dn/dM":
                s = (h["mass_edges"][:-1] >= lo * 0.999) & (h["mass_edges"][1:] <= hi * 1.001)
                N = h["counts"][s].sum()
                meas = 1 / np.sqrt(N) if N >= 10 else None
                pred = 1 / np.sqrt(n * V)
            if ok and q == "b":
                s = ((b["mean_mass"] >= lo) & (b["mean_mass"] < hi) & np.isfinite(b["b_fit_hm_err"])
                     & (b["n_halos"] >= 10))
                if s.sum():
                    w = (b["b_fit_hm"][s] / b["b_fit_hm_err"][s]) ** 2
                    meas = 1 / np.sqrt(w.sum())
                pred = np.sqrt(1 / (n * sp)) / bt
            if ok and q == "c":
                s = ((c["mean_mass"] >= lo) & (c["mean_mass"] < hi) & np.isfinite(c["err_mean_lnc"])
                     & (c["n_halos"] >= 5))
                if s.sum():
                    meas = 1 / np.sqrt((c["err_mean_lnc"][s] ** -2).sum())
                pred = np.interp(m0, *slnc) / np.sqrt(n * V)
            ok_n = n * V >= 10  # windows with at least 10 haloes expected
            out["measured"][q].append(None if meas is None else float(100 * meas))
            out["predicted"][q].append(None if (pred is None or not ok_n) else float(100 * pred))
    return out


def precision_figure(precs, out):
    suite = json.loads((FEAS / "70_suite_errors.json").read_text())
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.8), sharey=True)
    titles = {"b": "halo bias b", "dn/dM": "halo abundance dn/dM", "c": "concentration c"}
    for a_, q in zip(ax, ("b", "dn/dM", "c"), strict=False):
        for t in suite["tolerance_percent"][q]:
            a_.fill_between(t["log10M"], t["tol"][0], t["tol"][1], color="#e8a07a", alpha=0.5, lw=0)
            a_.plot(t["log10M"], [t["tol"][0] / 2] * 2, color="#1f4e79", lw=2.2)
        a_.plot(suite["log10M"], suite["amended_total_percent"][q], "k", lw=1.4, label="amended suite (all boxes)")
        for (name, pr), c, mk in zip(precs.items(), COL[1:], ("o", "s"), strict=False):
            x = np.array(pr["log10M"])
            m = np.array([np.nan if v is None else v for v in pr["measured"][q]])
            p = np.array([np.nan if v is None else v for v in pr["predicted"][q]])
            a_.plot(x, m, mk, color=c, ms=4, label=f"{name}: measured")
            a_.plot(x, p, "--", color=c, lw=0.9, label=f"{name}: formula of scripts/70")
        a_.set(yscale="log", xlim=(9.8, 15.6), ylim=(3e-3, 300), xlabel="log10 M200m [Msun/h]", title=titles[q])
    ax[0].set_ylabel(f"fractional error per 0.5 dex at z = {Z_PREC} [%]")
    ax[0].legend(fontsize=6, loc="upper left")
    return save(fig, out, "precision")


def main(argv):
    data, suite_path, run_id = argv[1], argv[2], argv[3]
    run = Run(data, suite_path, run_id)
    others = [a.split(":", 2) for a in argv[4:]]
    out = ROOT / "docs" / "validation" / run_id
    out.mkdir(parents=True, exist_ok=True)
    from types import SimpleNamespace

    lp = linear.camb_power(run.cosmo)
    lin = SimpleNamespace(k=np.asarray(lp.k), pk=np.asarray(lp.pk))
    budget = json.loads((FEAS / "33_error_budget.json").read_text())["per_mass"]
    slnc = (np.array([float(k) for k in budget]), np.array([v["sigma_lnc"] for v in budget.values()]))
    precs = {f"L{run.box:.0f}, {run.n}^3": precision(run, lin, slnc)}
    for oid, odata, osuite in others:
        o = Run(odata, osuite, oid)
        precs[f"L{o.box:.0f}, {o.n}^3"] = precision(o, lin, slnc)
    pfig = precision_figure(precs, out)
    figs = figures(run, out, lin)

    # ratios measured / predicted, where both exist
    ratio = {}
    for name, pr in precs.items():
        for q in ("dn/dM", "b", "c"):
            r = [m / p for m, p in zip(pr["measured"][q], pr["predicted"][q], strict=True) if m and p]
            ratio[f"{name} {q}"] = [float(np.min(r)), float(np.median(r)), float(np.max(r)), len(r)] if r else None
    suite = json.loads((FEAS / "70_suite_errors.json").read_text())
    rec = {"run": run_id, "box": run.box, "N": run.n, "particle_mass": run.mp, "outputs": len(run.files),
           "precision": precs, "measured_over_formula": ratio, "suite_summary": suite["summary"],
           "code_version": load(run.files[-1])["_attrs"]["code_version"]}

    emu = csst(run.cosmo)
    allruns = [(f"L{run.box:.0f}, {run.n}^3", run)] + [(f"L{o.box:.0f}, {o.n}^3", o) for o in [
        Run(odata, osuite, oid) for oid, odata, osuite in others]]
    csst_tab = {}
    for name, rr in allruns:
        for md, cmd in CSST_PAIRS:
            for npmin in (100, 500):
                for zt in (0.0, 0.5, 1.0, 2.0):
                    r = csst_ratio(rr, emu, md, cmd, zt, npmin)
                    if r is not None:
                        csst_tab[f"{name} | {md} / {cmd} | >= {npmin} particles | z = {r[3]:.2f}"] = [
                            float(np.median(r[1])), len(r[1])]
    rec["csst_median_ratio"] = csst_tab
    rec["bias_error_hh_over_hm"] = BIAS_HH_RATIO
    write_json(ROOT / "docs" / "validation" / f"{run_id}.json", rec)

    lines = [f"# Validation run {run_id}", "",
             f"This page shows every product of `{run_id}`, a run of this package on a laptop with the real codes: "
             f"the Planck cosmology c00 in a box of {run.box:g} Mpc/h with {run.n}^3 particles of "
             f"{run.mp:.3g} Msun/h, {len(run.files)} outputs from z = 49 to 0.",
             "Haloes above 500 particles start at "
             f"{500 * run.mp:.2g} Msun/h.",
             "`tools/validation_page.py` writes this page, its figures and "
             f"`docs/validation/{run_id}.json`, which holds every number quoted.",
             f"Code: {rec['code_version']}.", "",
             "## Precision against the requirement", "",
             f"![precision]({pfig})", "",
             f"Fractional statistical errors per 0.5-dex window of M200m at z = {precs[next(iter(precs))]['z']:.2f}, "
             "in the conventions of `scripts/70_suite_errors.py` of the feasibility study: a window enters a box "
             f"above {NP['dn/dM']} particles at its lower edge for dn/dM, {NP['b']} for b and {NP['c']} for c.",
             "Points are measured on the runs (Poisson counts for dn/dM, the fit errors of b0 and of <ln c> "
             "combined over the bins of the window); dashed lines are the formulas of that script for one box of "
             "the same side and particle mass.",
             "The hatched band is the tolerance of the halo layer (an S8 shift below 0.3 sigma), the blue line "
             "the goal, and the black line the error of the amended suite, all from `results/70_suite_errors.json`.",
             ""]
    for key, v in ratio.items():
        if v:
            lines.append(f"- {key}: measured / formula {v[1]:.2f} (median of {v[3]} windows, "
                         f"range {v[0]:.2f}-{v[2]:.2f}).")
    nb = []
    for f in run.files:
        with h5py.File(f, "r") as h:
            if "bias/200m" in h:
                nb.append(int(np.isfinite(h["bias/200m/b0"][()]).sum()))
    kf = 2 * np.pi / run.box
    shells = int(bias_mod.KFIT // kf)
    rec["bias_outputs_with_a_fit"] = [sum(x > 0 for x in nb), len(nb)]
    write_json(ROOT / "docs" / "validation" / f"{run_id}.json", rec)
    if not any(nb):
        lines += ["", f"The bias b0 has no value in this box: the fit b0 + b2 k^2 to k <= {bias_mod.KFIT:g} h/Mpc has "
                  f"{shells} shell(s) of width k_F = {kf:.4f} h/Mpc below that limit, fewer than the "
                  f"{bias_mod.MIN_SHELLS} it needs, at all {len(nb)} outputs with haloes."]
    lines += ["",
              "One box of this size is far from the tolerance, as expected: the requirement is met by the "
              "volume of the whole suite.",
              "What a single box tests is the error model the suite was designed with: where the measured "
              "errors follow the formulas, the suite's errors (black line) follow too.", ""]
    lines += ["## Mass function against the CSST emulator", "",
              "Median over the bins (of at least 100 haloes) of the halo counts over those of the CSST emulator "
              "(CEmulator 2.1.1), per run, mass-definition pair, particle threshold and redshift:", ""]
    for k, (v, nb_) in csst_tab.items():
        lines.append(f"- {k}: {v:.3f} ({nb_} bins)")
    lines += [""]
    lines += ["## Products", ""]
    for prod, f, cap in figs:
        lines += [f"### `{prod}`", "", f"![{prod}]({f})", "", cap, ""]
    write_text(ROOT / "docs" / "validation" / f"{run_id}.md", "\n".join(lines))
    print(json.dumps(ratio, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
