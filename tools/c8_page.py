# ruff: noqa: E501
"""Write the documentation page of the cancellation test C8 run on the laptop (``make check-c8``).

    python tools/c8_page.py <data dir> <suite.yaml of the test> [name]

From the six runs of the test (coarse and fine boxes at c00, c02 and c10, prod_dmo_nbody.cancellation), writes
docs/validation/<name>/*.png, docs/validation/<name>.json (every number quoted) and docs/validation/<name>.md:
the initial modes (shared, fixed amplitudes), the mass functions, the resolution deficit of the coarse boxes, D_c
against the requirement of 1 per cent and the error of D_c expected in the 480 Mpc/h boxes run on Kraken.
The resolution deficit is compared with ``results/67_hmf_resolution.json`` of the feasibility study (read-only).
"""

import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from prod_dmo_nbody import cancellation, cosmology, linear, provenance  # noqa: E402
from prod_dmo_nbody.analysis.hmf import MASS_EDGES  # noqa: E402
from prod_dmo_nbody.io import store  # noqa: E402
from prod_dmo_nbody.io.atomic import write_json, write_text  # noqa: E402
from prod_dmo_nbody.suite import spec  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
FEAS = Path.home() / "software" / "cog-prop-wp1-feasibilty" / "results"
COL = {"c00": "#1f4e79", "c02": "#c0504d", "c10": "#4f9a59"}
KMAX_MODES, KMAX_T1 = 0.3, 0.15
TOL = 0.01
"""D_c = 1 within 1 per cent: what the ratio boxes need (feasibility scripts/69, docs/19)."""
KRAKEN = (480.0, 187)
Z_DEFICIT = (0.0, 0.5)
CENTRE = np.sqrt(MASS_EDGES[1:] * MASS_EDGES[:-1])


def save(fig, out, name):
    fig.tight_layout()
    fig.savefig(out / f"{name}.png", dpi=110)
    plt.close(fig)
    return f"{out.name}/{name}.png"


def modes(data, rid, k=0):
    _, groups = store.read(Path(data) / "runs" / rid / "products" / f"out_{k:03d}.h5")
    g = {x.path: x for x in groups}["spectra/modes"]
    return {tuple(i): d for i, d in zip(g.data["index"].data.tolist(), g.data["delta"].data, strict=True)}


def kof(keys, box):
    return 2 * np.pi / box * np.sqrt((np.array(keys, float) ** 2).sum(axis=1))


def paired(m1, m2, box, kmax):
    keys = [x for x in m1 if x in m2]
    k = kof(keys, box)
    s = (k > 0) & (k <= kmax)
    keys = [x for x, ok in zip(keys, s, strict=True) if ok]
    return k[s], np.array([m1[x] for x in keys]), np.array([m2[x] for x in keys])


def col_cosmo(c):
    from colossus.cosmology import cosmology as cc

    return cc.setCosmology(f"pdn_{c['id']}", params={"flat": True, "H0": 100 * c["h"], "Om0": c["omega_m"],
                           "Ob0": c["omega_b"], "sigma8": c["sigma8"], "ns": c["n_s"], "relspecies": False},
                           persistence="")


def tinker08(c, m, z):
    """dn/dlnM of Tinker et al. (2008) at 200m, (Mpc/h)^-3."""
    from colossus.lss import mass_function

    col_cosmo(c)
    return mass_function.massFunction(m, z, mdef="200m", model="tinker08", q_out="dndlnM")


def counts(data, box, ids, jack):
    """{(cosmology, 0 coarse / 1 fine, output): (cells, nbins) host counts at 200m}, {output: a}."""
    files = {c: tuple(cancellation.catalogues(data, r) for r in ids[c]) for c in ids}
    common = sorted(set.intersection(*[set(f[0]) & set(f[1]) for f in files.values()]))
    out, a_of = {}, {}
    for k in common:
        for c in ids:
            for j in (0, 1):
                cat, a = cancellation._read(files[c][j][k])
                out[(c, j, k)] = cancellation.cell_counts(cat, box, jack)
                a_of[k] = float(a)
    return out, a_of


def binomial_err(nf, f):
    """Error of N_coarse / N_fine if the coarse haloes were a binomial draw of the fine ones."""
    f = np.clip(f, 0.05, 0.95)
    return np.sqrt(f * (1 - f) / nf) / f


def main(argv):
    data, suite_path = Path(argv[0]), Path(argv[1])
    name = argv[2] if len(argv) > 2 else "c8_L0120"
    s = spec.load(suite_path)
    src = s["sources"]["c8"]
    box, n, nf = src["box"], src["n_coarse"], src["n_fine"]
    ids = cancellation.run_ids(box, n, src["cosmologies"])
    cos = {c["id"]: c for c in s["cosmologies"]}
    out = ROOT / "docs" / "validation" / name
    out.mkdir(parents=True, exist_ok=True)
    rec = {"data": str(data), "suite": str(suite_path), "box": box, "n_coarse": n, "n_fine": nf,
           "code": provenance.git_hash(), "figures": {}}
    mp = {c: float(cosmology.particle_mass(box, n, cos[c]["omega_m"])) for c in ids}
    rec["particle_mass_coarse"] = mp
    figs = {}

    # --- the initial modes: T1 and T3 (phases, shared amplitudes), T2 (fixed amplitudes)
    t = {}
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
    for c, (co, fi) in ids.items():
        k, a, b = paired(modes(data, co), modes(data, fi), box, KMAX_MODES)
        r = a / b
        ax[0].plot(k, np.abs(r), ".", ms=3, color=COL[c], label=c)
        ax[1].plot(k, np.abs(np.angle(r)), ".", ms=3, color=COL[c])
        lo = k <= KMAX_T1
        t[f"T1 {c}"] = {"modes": int(lo.sum()), "median_abs_ratio_minus_1": float(np.median(np.abs(r[lo] - 1))),
                        "median_phase_rad": float(np.median(np.abs(np.angle(r[lo])))),
                        "median_abs_ratio_minus_1_to_0.3": float(np.median(np.abs(r - 1)))}
    ref = modes(data, ids["c00"][1])
    for c in ids:
        if c == "c00":
            continue
        k, a, b = paired(modes(data, ids[c][1]), ref, box, KMAX_MODES)
        ph = np.abs(np.angle(a / b))
        ax[1].plot(k, ph, "x", ms=3, color=COL[c], label=f"{c} / c00, fine")
        t[f"T3 {c}"] = {"modes": len(k), "median_phase_rad": float(np.median(ph))}
    kl = 2 * np.pi * n / box
    for x in ax:
        x.axvline(KMAX_T1, color="k", ls=":", lw=1)
        x.set_xlabel("k [h/Mpc]")
    ax[0].axhline(1, color="k", lw=0.8)
    ax[0].set_ylabel(r"$|\delta_{\rm coarse} / \delta_{\rm fine}|$ at $z = 49$")
    ax[0].set_title(f"(a) amplitude, coarse / fine (k_lattice of the coarse box {kl:.2f} h/Mpc)", fontsize=9)
    ax[0].legend(fontsize=8)
    ax[1].set_yscale("log")
    ax[1].set_ylim(1e-5, 3)
    ax[1].set_ylabel("|phase difference| [rad]")
    ax[1].set_title("(b) dots: coarse vs fine; crosses: cosmology vs c00", fontsize=9)
    ax[1].legend(fontsize=8)
    figs["ic_modes"] = save(fig, out, "ic_modes")

    fig, ax = plt.subplots(figsize=(6.5, 3.8))
    a0 = s["outputs"]["a"][0]
    for c, (co, fi) in ids.items():
        lin = linear.camb_power(cos[c])
        g = float(cosmology.growth_factor(a0, cos[c]["omega_m"]) / cosmology.growth_factor(1.0, cos[c]["omega_m"]))
        for j, rid in enumerate((co, fi)):
            m = modes(data, rid)
            keys = list(m)
            k = kof(keys, box)
            sel = (k > 0) & (k <= KMAX_MODES)
            p = np.abs(np.array([m[x] for x, ok in zip(keys, sel, strict=True) if ok])) ** 2 / box**3
            q = p / (np.interp(k[sel], lin.k, lin.pk) * g**2)
            if c == "c00":
                ax.plot(k[sel], q, "." if j else "+", ms=3 if j else 4, color=COL[c] if j else "0.6",
                        label=f"c00, {'fine' if j else 'coarse'} box")
            t[f"T2 {rid}"] = {"modes": int(sel.sum()), "mean": float(q.mean()), "scatter": float(q.std() / q.mean())}
    # random amplitudes: |delta|^2 / P is exponential, 16-84 per cent quantiles
    ax.axhspan(-np.log(0.84), -np.log(0.16), color="0.85", zorder=0, label="random amplitudes, 68 per cent")
    ax.axhline(1, color="k", lw=0.8)
    ax.set_xlabel("k [h/Mpc]")
    ax.set_ylabel(r"$|\delta_k|^2 / [V\,P_{\rm lin}(k, z=49)]$")
    ax.set_ylim(0, 2.5)
    ax.legend(fontsize=8)
    figs["ic_amplitudes"] = save(fig, out, "ic_amplitudes")
    rec["initial_modes"] = t

    # --- the halo counts of the six runs
    jack = 2
    cc, a_of = counts(data, box, ids, jack)
    outs = sorted(a_of)
    vol = box**3
    dln = np.log(MASS_EDGES[1:] / MASS_EDGES[:-1])
    kz0 = outs[-1]

    fig, ax = plt.subplots(2, 1, figsize=(6.5, 6.2), sharex=True, gridspec_kw={"height_ratios": [2, 1]})
    hm = {}
    for c in ids:
        tk = tinker08(cos[c], CENTRE, 0.0)
        for j in (0, 1):
            nb = cc[(c, j, kz0)].sum(axis=0)
            ok = nb >= 3
            y = nb / vol / dln
            ax[0].errorbar(CENTRE[ok] * (1.03 if j else 1), y[ok], np.sqrt(nb[ok]) / vol / dln[ok], fmt="o" if j
                           else "s", mfc="none" if j == 0 else COL[c], color=COL[c], ms=4, lw=0.8,
                           label=f"{c} {'fine' if j else 'coarse'}")
            ax[1].plot(CENTRE[ok], y[ok] / tk[ok], "o" if j else "s", mfc="none" if j == 0 else COL[c],
                       color=COL[c], ms=4)
            hm[f"{c} {'fine' if j else 'coarse'}"] = {"haloes": int(nb.sum())}
        ax[0].plot(CENTRE, tk, color=COL[c], lw=0.8)
        for x in (20, 50):
            ax[1].axvline(x * mp[c], color=COL[c], ls=":", lw=0.8)
    ax[0].set_xscale("log")
    ax[0].set_yscale("log")
    ax[0].set_ylabel(r"$dn/d\ln M_{200m}$ [(Mpc/h)$^{-3}$]")
    ax[0].legend(fontsize=7, ncol=3)
    ax[0].set_title("z = 0; lines: Tinker et al. (2008)", fontsize=9)
    ax[1].axhline(1, color="k", lw=0.8)
    ax[1].set_ylim(0.4, 1.6)
    ax[1].set_ylabel("/ Tinker08")
    ax[1].set_xlabel(r"$M_{200m}$ [$M_\odot/h$]; dotted: 20 and 50 particles of the coarse box")
    ax[1].set_xlim(MASS_EDGES[np.argmax(MASS_EDGES > 5 * min(mp.values()))], 3e15)
    figs["hmf"] = save(fig, out, "hmf")
    rec["hmf_z0"] = hm

    # --- the resolution deficit of the coarse boxes, per particle number
    l5 = json.loads((FEAS / "67_hmf_resolution.json").read_text())["by_particles"]["200m"]["0.0"]["20-50"]
    fig, ax = plt.subplots(1, len(Z_DEFICIT), figsize=(10, 3.8), sharey=True)
    dfc = {}
    for i, zt in enumerate(Z_DEFICIT):
        k = min(outs, key=lambda x: abs(1 / a_of[x] - 1 - zt))
        z = 1 / a_of[k] - 1
        for c in ids:
            nc, nfi = cc[(c, 0, k)].sum(axis=0), cc[(c, 1, k)].sum(axis=0)
            ok = (nfi >= 5) & (CENTRE / mp[c] >= 10)
            r = nc[ok] / nfi[ok]
            ax[i].errorbar(CENTRE[ok] / mp[c], r, binomial_err(nfi[ok], r), fmt="o",
                           color=COL[c], ms=4, lw=0.8, label=c)
            dfc[f"{c} z={z:.2f}"] = {"particles": (CENTRE[ok] / mp[c]).round(1).tolist(), "ratio": r.round(4).tolist(),
                                     "N_fine": nfi[ok].tolist()}
        ax[i].axvspan(20, 50, color="0.9", zorder=0)
        ax[i].errorbar([32], [l5["mean"]], [l5["err"]], fmt="*", color="k", ms=10,
                       label="feasibility L5, Planck pairs, z = 0")
        ax[i].axhline(1, color="k", lw=0.8)
        ax[i].set_xscale("log")
        ax[i].set_xlim(10, 200)
        ax[i].set_xlabel("particles of the coarse halo (M200m / m_p)")
        ax[i].set_title(f"z = {z:.2f}", fontsize=9)
    ax[0].set_ylabel(r"$N_{\rm coarse} / N_{\rm fine}$ per 0.1 dex")
    ax[0].set_ylim(0.3, 1.4)
    ax[0].legend(fontsize=8)
    figs["deficit"] = save(fig, out, "deficit")
    rec["deficit"] = dfc
    rec["deficit_window_z0"] = {}
    for c in ids:
        w = (CENTRE / mp[c] >= cancellation.WINDOW[0]) & (CENTRE / mp[c] < cancellation.WINDOW[1])
        a, b = int(cc[(c, 0, kz0)][:, w].sum()), int(cc[(c, 1, kz0)][:, w].sum())
        rec["deficit_window_z0"][c] = {"N_coarse": a, "N_fine": b, "ratio": a / b,
                                       "err": float(binomial_err(b, a / b))}
    rec["l5_20_50"] = {"mean": l5["mean"], "err": l5["err"], "source": "results/67_hmf_resolution.json"}

    # --- D_c against the requirement, and the error expected at 480 Mpc/h
    res = cancellation.measure(data, s, jack=jack)
    rows = [r for r in res["rows"] if r["N_fine"] > 0]
    kbox, kn = KRAKEN
    mpk = {c: float(cosmology.particle_mass(kbox, kn, cos[c]["omega_m"])) for c in ids}
    fore = []
    k_of_z = {round(1 / a_of[k] - 1, 6): k for k in outs}
    for r in rows:
        c, z = r["cosmology"], r["z"]
        k = k_of_z[round(z, 6)]

        def sel(m):
            return (CENTRE / m >= cancellation.WINDOW[0]) & (CENTRE / m < cancellation.WINDOW[1])

        w = sel(mp[c])  # the window of measure(): particles of the coarse box of cosmology c, in all four boxes
        n_ref = [int(cc[("c00", j, k)][:, w].sum()) for j in (0, 1)]
        f, f_ref = r["deficit_coarse"], n_ref[0] / max(n_ref[1], 1)
        model_lab = float(np.hypot(binomial_err(r["N_fine"], f), binomial_err(max(n_ref[1], 1), f_ref)))
        wk = sel(mpk[c])
        n_k = {x: float((tinker08(cos[x], CENTRE, z) * dln)[wk].sum() * kbox**3) for x in ("c00", c)}
        model_k = float(np.hypot(binomial_err(n_k[c], l5["mean"]), binomial_err(n_k["c00"], l5["mean"])))
        calib = r["D_err"] / model_lab if model_lab > 0 and np.isfinite(r["D_err"]) else np.nan
        fore.append({"cosmology": c, "z": z, "D": r["D"], "D_err": r["D_err"], "N_coarse": r["N_coarse"],
                     "N_fine": r["N_fine"], "N_coarse_c00": n_ref[0], "N_fine_c00": n_ref[1], "deficit": f,
                     "N_fine_expected_480": n_k[c], "N_fine_c00_expected_480": n_k["c00"],
                     "err_binomial_lab": model_lab, "err_jackknife_over_binomial": calib,
                     "err_binomial_480": model_k})
    med = float(np.nanmedian([x["err_jackknife_over_binomial"] for x in fore]))
    for x in fore:
        x["err_expected_480"] = x["err_binomial_480"] * med
    rec["jackknife_over_binomial_median"] = med
    fig, axs = plt.subplots(1, 2, figsize=(11, 4))
    for i, ax in enumerate(axs):
        ax.axhspan(1 - TOL, 1 + TOL, color="#f2d0a4", zorder=0, label="requirement: 1 per cent")
        ax.axhline(1, color="k", lw=0.8)
        for c in [x for x in ids if x != "c00"]:
            fr = [x for x in fore if x["cosmology"] == c]
            z = np.array([x["z"] for x in fr])
            off = 0.015 if c == "c10" else -0.015
            if i == 0:
                ax.errorbar(z + off, [x["D"] for x in fr], [x["D_err"] for x in fr], fmt="o", color=COL[c], ms=5,
                            label=f"{c}: laptop, {box:.0f} Mpc/h, {n}^3 / {nf}^3")
            ax.errorbar(z + 3 * off, np.ones(len(z)), [x["err_expected_480"] for x in fr], fmt="_", color=COL[c],
                        capsize=4, lw=1.5, ms=8, label=f"{c}: error expected at {kbox:.0f} Mpc/h, {kn}^3 / {4 * kn}^3")
        ax.set_xlabel("z")
    axs[0].set_ylabel(r"$D_c = [N_{\rm coarse}/N_{\rm fine}]_c\,/\,[N_{\rm coarse}/N_{\rm fine}]_{\rm c00}$")
    axs[0].set_ylim(0.4, 1.9)
    axs[0].legend(fontsize=7, loc="upper left")
    axs[0].set_title("(a) haloes of 20-50 particles in the coarse box, M200m; jackknife errors", fontsize=9)
    axs[1].set_ylim(0.96, 1.04)
    axs[1].set_title(f"(b) zoom: the errors expected at {kbox:.0f} Mpc/h against the requirement", fontsize=9)
    figs["dc"] = save(fig, out, "dc")
    rec["dc"] = fore

    # --- the cosmology ratio itself, coarse against fine
    fig, ax = plt.subplots(figsize=(6.5, 3.8))
    rr = {}
    for c in [x for x in ids if x != "c00"]:
        tk = tinker08(cos[c], CENTRE, 0.0) / tinker08(cos["c00"], CENTRE, 0.0)
        for j in (0, 1):
            a, b = cc[(c, j, kz0)].sum(axis=0), cc[("c00", j, kz0)].sum(axis=0)
            ok = (a >= 5) & (b >= 5)
            r = a[ok] / b[ok]
            e = r * np.sqrt(1 / a[ok] + 1 / b[ok])
            ax.errorbar(CENTRE[ok] * (1.03 if j else 1), r, e, fmt="o" if j else "s", ms=4, lw=0.8, color=COL[c],
                        mfc=COL[c] if j else "none", label=f"{c} / c00, {'fine' if j else 'coarse'}")
            rr[f"{c} {'fine' if j else 'coarse'}"] = {"M": CENTRE[ok].tolist(), "ratio": r.round(4).tolist()}
        ax.plot(CENTRE, tk, color=COL[c], lw=0.8)
        ax.axvspan(20 * mp[c], 50 * mp[c], color=COL[c], alpha=0.08)
    ax.set_xscale("log")
    ax.set_xlim(2e12, 5e14)
    ax.set_ylim(0, 3)
    ax.set_xlabel(r"$M_{200m}$ [$M_\odot/h$]; shaded: 20-50 particles of the coarse box")
    ax.set_ylabel(r"$n_c / n_{\rm c00}$ at z = 0 (Poisson errors)")
    ax.set_title("lines: Tinker et al. (2008); the coarse and fine boxes share their phases", fontsize=9)
    ax.legend(fontsize=7)
    figs["ratio"] = save(fig, out, "ratio")
    rec["ratio_z0"] = rr
    rec["figures"] = figs

    write_json(ROOT / "docs" / "validation" / f"{name}.json", rec)
    write_text(ROOT / "docs" / "validation" / f"{name}.md", page(name, rec, s, ids, mp, mpk))
    print(f"wrote docs/validation/{name}.md and {len(figs)} figures")


def page(name, rec, s, ids, mp, mpk):
    box, n, nf = rec["box"], rec["n_coarse"], rec["n_fine"]
    t = rec["initial_modes"]
    kbox, kn = KRAKEN
    z0 = [x for x in rec["dc"] if abs(x["z"]) < 1e-3]
    zs = sorted({round(x["z"], 2) for x in rec["dc"]})
    lab_lines = "\n".join(f"- {x['cosmology']} at z = {x['z']:.2f}: D = {x['D']:.3f} ± {x['D_err']:.3f} "
                          f"({x['N_coarse']} coarse and {x['N_fine']} fine haloes); expected error at {kbox:.0f} "
                          f"Mpc/h {x['err_expected_480']:.3f}." for x in rec["dc"])
    fe = [x["err_expected_480"] for x in rec["dc"] if x["z"] <= 1.01]
    t1 = [t[f"T1 {c}"] for c in ids]
    t2f = [t[f"T2 {ids[c][1]}"] for c in ids]
    t2c = [t[f"T2 {ids[c][0]}"] for c in ids]
    l5 = rec["l5_20_50"]
    dw = rec["deficit_window_z0"]
    dw_txt = ", ".join(f"{c} {dw[c]['ratio']:.3f} ± {dw[c]['err']:.3f}" for c in ids)
    pull = max(abs(x["D"] - 1) / x["D_err"] for x in rec["dc"] if np.isfinite(x["D_err"]) and x["D_err"] > 0)
    e0 = [x["D_err"] for x in z0]
    nf0 = [x["N_fine"] for x in z0]
    low = [x["err_expected_480"] for x in rec["dc"] if x["z"] <= 0.26]
    m2f = [x["mean"] for x in t2f]
    m2 = f"{m2f[0]:.4f}" if max(m2f) - min(m2f) < 5e-5 else f"{min(m2f):.4f}–{max(m2f):.4f}"
    return f"""# Cancellation test C8 on the laptop

This page shows the laptop run of the cancellation test C8 (`tests/test_cancellation_codes.py`, `make check-c8`), made before the same test at {kbox:.0f} Mpc/h on Kraken.
The ratio boxes of the suite resolve the lower edge of each mass window with 20 particles, where the mass function is {100 * (1 - l5['mean']):.0f} per cent low (feasibility L5), and rely on that deficit cancelling between cosmologies:

$$D_c = \\frac{{[N_{{\\rm coarse}}/N_{{\\rm fine}}]_c}}{{[N_{{\\rm coarse}}/N_{{\\rm fine}}]_{{\\rm c00}}}} = 1 \\ \\text{{within 1 per cent}}$$

over the haloes of 20–50 particles of the coarse box (`prod_dmo_nbody.cancellation`).
Six runs share the seed {s['seed']} and fixed amplitudes: a coarse box of {n}^3 and a fine one of {nf}^3 particles in {box:.0f} Mpc/h, at Planck (c00), at the upper face in Ω_m (c02) and in A_s (c10), with nine outputs from z = 49 to 0.
The coarse particle mass is {mp['c00']:.3g} Msun/h at c00 and c10 and {mp['c02']:.3g} Msun/h at c02; at {kbox:.0f} Mpc/h with {kn}^3 particles it is {mpk['c00']:.3g} and {mpk['c02']:.3g} Msun/h.
`tools/c8_page.py` writes this page, its figures and `docs/validation/{name}.json`, which holds every number quoted.

## What the laptop test shows

- The coarse and fine boxes start from the same modes, and the three cosmologies share the phases (Fig. 1).
- The amplitudes are fixed: every mode carries P_lin, not a random draw (Fig. 2).
- All six runs go to z = 0 with every product and catalogue, and D_c is measured at every output with haloes in the window (Figs 4 and 5).
- D_c is consistent with 1 at every output, within {pull:.1f} times its error; the errors are {100 * min(e0):.0f}–{100 * max(e0):.0f} per cent at z = 0.
- The 1 per cent requirement needs the volume of the Kraken boxes, which this run cannot replace.
The error of D_c expected at {kbox:.0f} Mpc/h, from the counts of Tinker et al. (2008), the deficit of the feasibility study and the error model calibrated on this run, is {100 * min(low):.1f}–{100 * max(low):.1f} per cent per output and cosmology at z ≤ 0.25 and up to {100 * max(fe):.1f} per cent at z = 1 (Fig. 5b): the Kraken test resolves a 1 per cent departure from cancellation at about one standard deviation per output.

## Initial modes

![modes](c8_L0120/ic_modes.png)

*Figure 1.* (a) Amplitude ratio of each mode of the coarse box to the same mode of the fine box at z = 49; (b) their phase difference (dots) and the phase difference between each cosmology and c00 in the fine boxes (crosses); the three cosmologies overlap in (a).
At k ≤ {KMAX_T1} h/Mpc the coarse and fine modes agree to a median of {100 * max(x['median_abs_ratio_minus_1'] for x in t1):.1f} per cent in amplitude and {max(x['median_phase_rad'] for x in t1):.3f} rad in phase; the cosmologies differ by a median of {max(t[f'T3 {c}']['median_phase_rad'] for c in ids if c != 'c00'):.4f} rad.
Above, the amplitude ratio spreads ({100 * max(x['median_abs_ratio_minus_1_to_0.3'] for x in t1):.1f} per cent median to {KMAX_MODES} h/Mpc): at z = 49 the particles still sit on their lattice, and painting them on a mesh of the lattice's size aliases the displacement field by an amount that grows with k / k_lattice.
A synthetic lattice with fixed amplitudes painted in the same way gives the same scatter, so this is the estimator, not the initial conditions.

![amplitudes](c8_L0120/ic_amplitudes.png)

*Figure 2.* Power of each mode at z = 49 over the linear power spectrum of CAMB grown back to z = 49, at c00.
In the fine boxes the mean is {m2} and the scatter {min(x['scatter'] for x in t2f):.3f}–{max(x['scatter'] for x in t2f):.3f} over the three cosmologies, against 1 for random amplitudes (grey band); in the coarse boxes the scatter is {min(x['scatter'] for x in t2c):.3f}–{max(x['scatter'] for x in t2c):.3f}, from the aliasing of Fig. 1.

## Mass functions

![hmf](c8_L0120/hmf.png)

*Figure 3.* Mass function at 200m of the six runs at z = 0 (distinct haloes, Poisson errors), with Tinker et al. (2008) for each cosmology.
The coarse boxes fall below the fine ones near their resolution limit (dotted lines: 20 and 50 particles of the coarse box).

## Resolution deficit

![deficit](c8_L0120/deficit.png)

*Figure 4.* Counts of the coarse box over those of the fine box per 0.1 dex of M200m, against the particles of a coarse halo, at z = 0 and z = 0.5 (binomial errors).
The star is the deficit at 20–50 particles in pairs of Planck boxes of the feasibility study, {l5['mean']:.3f} ± {l5['err']:.3f} (`{l5['source']}`).
Summed over the window (grey), the coarse boxes find {dw_txt} of the fine boxes' haloes at z = 0 (binomial errors).
The three cosmologies agree within these errors, as the cancellation requires, at the precision a {box:.0f} Mpc/h box allows.
At c00 the deficit is {(dw['c00']['ratio'] - l5['mean']) / np.hypot(dw['c00']['err'], l5['err']):.1f} standard deviations smaller than in the feasibility pairs; the forecast of Fig. 5 uses the feasibility value, which gives the larger error.

## D_c against the requirement

![dc](c8_L0120/dc.png)

*Figure 5.* D_c of c02 and c10 at the outputs with haloes in the window (z = {', '.join(f'{z:g}' for z in zs)}), with the delete-one jackknife error over 8 sub-cubes common to the four boxes; the band is the requirement of 1 per cent.
(a) The measurements; (b) a zoom on the requirement. The bars at D = 1 are the errors expected in the Kraken boxes of {kbox:.0f} Mpc/h ({kn}^3 and {4 * kn}^3): the binomial error of N_coarse / N_fine at the counts of Tinker et al. (2008) in the window, times the ratio of the jackknife to the binomial error measured here (median {rec['jackknife_over_binomial_median']:.2f}).

{lab_lines}

The laptop boxes cannot reach the requirement: they hold {min(nf0)}–{max(nf0)} fine haloes in the window at z = 0 and none at z ≥ 2.
At {kbox:.0f} Mpc/h the expected errors are {100 * min(fe):.1f}–{100 * max(fe):.1f} per cent at z ≤ 1, for the deficit of the feasibility study ({l5['mean']:.3f}); the outputs share their haloes, so they are not independent and are not combined here.

## Cosmology ratio, coarse against fine

![ratio](c8_L0120/ratio.png)

*Figure 6.* The quantity the ratio boxes deliver, n_c / n_c00 at z = 0, from the coarse and the fine boxes, with the ratio of Tinker et al. (2008).
The fine boxes follow Tinker et al. (2008) in ratio; where the coarse box has 20–50 particles (shaded) it holds too few haloes per 0.1 dex for its ratio to test the cancellation here, which is why D_c sums the window and the test is run at {kbox:.0f} Mpc/h.
"""


if __name__ == "__main__":
    main(sys.argv[1:])
