# ruff: noqa: E501
"""Write the documentation page of the C8 runs on Kraken: their products, the particle cut and the analysis cost.

    python tools/c8_products_page.py <C8 data dir> <particle_cut.json> <c8_joint.json> <analysis_cost.json> \
        [<cost_prediction.json>] [name, default c8_L0480]

From the products of the six runs of the cancellation test at 480 Mpc/h (188^3 and 752^3 at c00, c02 and c10),
writes docs/validation/<name>/*.png (one figure per summary statistic, and the figures of the particle cut and
of the cost), docs/validation/<name>.json (every number quoted) and docs/validation/<name>.md.
"""

import json
import sys
from pathlib import Path

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from prod_dmo_nbody.io.atomic import write_json, write_text  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
COL = {"c00": "#1f4e79", "c02": "#c0504d", "c10": "#4f9a59"}
LS = {"0188": "--", "0752": "-"}
COSMO = ("c00", "c02", "c10")
NS = ("0188", "0752")
OUT_Z0, OUT_Z1 = 8, 5


def run_id(c, n):
    return f"{c}_L0480_N{n}"


def load(data, rid, k):
    out = {}
    with h5py.File(Path(data) / "runs" / rid / "products" / f"out_{k:03d}.h5", "r") as f:
        out["_attrs"] = dict(f.attrs)

        def visit(name, obj):
            if isinstance(obj, h5py.Group) and any(isinstance(v, h5py.Dataset) for v in obj.values()):
                out[name] = ({k: v[()] for k, v in obj.items() if isinstance(v, h5py.Dataset)}, dict(obj.attrs))

        f.visititems(visit)
    return out


def save(fig, out, name):
    out.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(out / f"{name}.png", dpi=110)
    plt.close(fig)


def label(c, n):
    return f"{c} {int(n)}$^3$"


def each(p, k=OUT_Z0):
    for c in COSMO:
        for n in NS:
            yield c, n, p[(c, n, k)]


def fig_mm(p, out, rec):
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    ref = p[("c00", "0752", OUT_Z0)]["spectra/mm"][0]
    for c, n, d in each(p):
        s = d["spectra/mm"][0]
        ax[0].loglog(s["k"], s["pk"], LS[n], color=COL[c], label=label(c, n))
        if n == "0188":
            fine = p[(c, "0752", OUT_Z0)]["spectra/mm"][0]
            r = s["pk"] / np.interp(s["k"], fine["k"], fine["pk"])
            ax[1].semilogx(s["k"], r, color=COL[c], label=c)
            low = s["k"] < 0.1
            rec[f"pmm_coarse_over_fine_k01_{c}"] = float(np.mean(r[low]))
    ax[0].set(xlabel="k [h/Mpc]", ylabel="P_mm [(Mpc/h)$^3$]", title="Matter power spectrum, z = 0")
    ax[1].set(xlabel="k [h/Mpc]", ylabel="188$^3$ / 752$^3$", ylim=(0.8, 1.2), title="Coarse over fine box")
    ax[1].axhline(1, color="k", lw=0.5)
    ax[0].legend(fontsize=7, ncol=2)
    ax[1].legend(fontsize=7)
    rec["pmm_kmax_752"] = float(ref["k"].max())
    save(fig, out, "spectra_mm")


def fig_hmf(p, out, rec):
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    for c, n, d in each(p):
        h = d["hmf/200m"][0]
        mp = d["conc/200m"][1]["particle_mass"]
        ok = (h["counts"] > 0) & (h["mean_mass"] >= 20 * mp)
        ax[0].loglog(h["mean_mass"][ok], h["dndlnm"][ok], LS[n], color=COL[c], label=label(c, n))
        if n == "0188":
            f = p[(c, "0752", OUT_Z0)]["hmf/200m"][0]
            ok2 = ok & (f["counts"] > 50)
            ax[1].semilogx(h["mean_mass"][ok2], h["counts"][ok2] / f["counts"][ok2], "o-", ms=3, color=COL[c], label=c)
    ax[0].set(xlabel="M200m [Msun/h]", ylabel="dn/dlnM [(Mpc/h)$^{-3}$]", title="Mass function (200m), z = 0, above 20 particles")
    ax[1].set(xlabel="M200m [Msun/h]", ylabel="N(188$^3$) / N(752$^3$)", title="Coarse over fine counts per bin")
    ax[1].axhline(1, color="k", lw=0.5)
    ax[0].legend(fontsize=7, ncol=2)
    ax[1].legend(fontsize=7)
    save(fig, out, "hmf")


def mass_bins(d, group, want=(3e13, 1e14, 3e14)):
    e = d[group][0]["mass_edges"]
    centre = np.sqrt(e[1:] * e[:-1])
    return [int(np.argmin(abs(np.log(centre / m)))) for m in want], centre


def fig_spectra_h(p, out, kind):
    fig, ax = plt.subplots(1, 3, figsize=(13, 4))
    d0 = p[("c00", "0752", OUT_Z0)]
    idx, centre = mass_bins(d0, f"spectra/{kind}/200m")
    for j, i in enumerate(idx):
        m = centre[i]
        for c, n, d in each(p):
            s = d[f"spectra/{kind}/200m"][0]
            e = s["mass_edges"]
            b = np.searchsorted(e, m) - 1
            if 0 <= b < len(e) - 1 and s["n_halos"][b] > 0:
                pk = s["pk"][b] - (s["shot_noise"][b] if kind == "hh" else 0.0)
                ax[j].loglog(s["k"], np.abs(pk), LS[n], color=COL[c], label=label(c, n))
        ax[j].set(xlabel="k [h/Mpc]", title=f"M200m near {m:.2g} Msun/h")
    ax[0].set_ylabel("|P_hm|" if kind == "hm" else "|P_hh - V/N|")
    ax[0].legend(fontsize=7, ncol=2)
    fig.suptitle(("Halo-matter" if kind == "hm" else "Halo-halo") + " power spectra (200m), z = 0")
    save(fig, out, f"spectra_{kind}")


def fig_bias(p, out, rec):
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    for j, k in enumerate((OUT_Z0, OUT_Z1)):
        for c, n, d in each(p, k):
            b = d["bias/200m"][0]
            ok = np.isfinite(b["b_fit_hm"])
            ax[j].errorbar(b["mean_mass"][ok], b["b_fit_hm"][ok], b["b_fit_hm_err"][ok], fmt=LS[n], color=COL[c], label=label(c, n), lw=1)
        ax[j].set(xscale="log", xlabel="M200m [Msun/h]", ylabel="b (fit of b0 + b2 k$^2$ to P_hm/P_mm)",
                  title=f"Large-scale bias (200m), z = {1 / d['_attrs']['a'] - 1:.2f}")
    ax[0].legend(fontsize=7, ncol=2)
    save(fig, out, "bias")


def fig_conc(p, out, rec):
    fig, ax = plt.subplots(figsize=(6, 4))
    for c, n, d in each(p):
        g = d["conc/200m"][0]
        mp = d["conc/200m"][1]["particle_mass"]
        ok = (g["n_halos"] >= 20) & (g["mean_mass"] >= 1000 * mp)
        ax.semilogx(g["mean_mass"][ok], g["c50"][ok], LS[n], color=COL[c], label=label(c, n))
        ax.fill_between(g["mean_mass"][ok], g["c16"][ok], g["c84"][ok], color=COL[c], alpha=0.08)
    ax.set(xlabel="M200m [Msun/h]", ylabel="c200m (median, 16-84 per cent)", title="Concentration above 1 000 particles, z = 0")
    ax.legend(fontsize=7, ncol=2)
    save(fig, out, "conc")


def fig_bnl(p, out, rec):
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    for c, n, d in each(p):
        g = d["bnl/200m"][0]
        ok = g["n_halos"] > 100
        ax[0].errorbar(g["nu_mean"][ok], g["b_auto"][ok], g["b_auto_err"][ok], fmt=LS[n], color=COL[c], label=label(c, n), lw=1)
        i = np.flatnonzero(ok)
        if len(i):
            i0 = i[len(i) // 2]
            beta = g["beta"][i0, i0]
            ax[1].semilogx(g["k"], beta, LS[n], color=COL[c])
    ax[0].set(xlabel="nu", ylabel="b_auto", title="beta^NL bins: bias against peak height (200m), z = 0")
    ax[1].set(xlabel="k [h/Mpc]", ylabel="beta^NL (middle bin, auto)", ylim=(-0.5, 1.0), title="Non-linear halo bias")
    ax[1].axhline(0, color="k", lw=0.5)
    ax[0].legend(fontsize=7, ncol=2)
    save(fig, out, "bnl")


def fig_bias2(p, out, rec):
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    for c, n, d in each(p):
        g = d["halostats/bias2"][0]
        r = 1
        ok = np.isfinite(g["b2"][r]) & (g["n_halos"] >= 200)
        ax[0].plot(g["b1"][r][ok], g["b2"][r][ok], "o" if n == "0752" else "x", ms=3, color=COL[c], label=label(c, n))
        ax[1].plot(g["b1"][r][ok], g["bs2"][r][ok], "o" if n == "0752" else "x", ms=3, color=COL[c])
        rs = d["halostats/bias2"][0]["r_smooth"][r]
    ax[0].set(xlabel="b1", ylabel="b2", title=f"Quadratic bias, R = {rs:g} Mpc/h, z = 0")
    ax[1].set(xlabel="b1", ylabel="b_s2", title="Tidal bias")
    ax[0].legend(fontsize=7, ncol=2)
    save(fig, out, "halostats_bias2")


def fig_secondary(p, out, rec):
    props = p[("c00", "0752", OUT_Z0)]["halostats/secondary"][1]["properties"].split(",")
    fig, ax = plt.subplots(1, len(props), figsize=(3.2 * len(props), 3.6), sharey=True)
    for c, n, d in each(p):
        if n != "0752":
            continue
        g = d["halostats/secondary"][0]
        e = g["mass_edges"]
        m = np.sqrt(e[1:] * e[:-1])
        for j in range(len(props)):
            ok = np.isfinite(g["b"][j, :, 1]) & np.isfinite(g["b"][j, :, 2]) & np.isfinite(g["b"][j, :, 0])
            ax[j].semilogx(m[ok], g["b"][j, ok, 2] / g["b"][j, ok, 0], "-", color=COL[c], label=f"{c} upper")
            ax[j].semilogx(m[ok], g["b"][j, ok, 1] / g["b"][j, ok, 0], ":", color=COL[c], label=f"{c} lower")
            ax[j].set(title=props[j], xlabel="M200m [Msun/h]")
    ax[0].set_ylabel("b(quartile) / b(all)")
    ax[0].legend(fontsize=6)
    fig.suptitle("Secondary bias (752$^3$), z = 0")
    save(fig, out, "halostats_secondary")


def fig_alignments(p, out, rec):
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    for c, n, d in each(p):
        g = d["alignments"][0]
        e = g["mass_edges"]
        m = np.sqrt(e[1:] * e[:-1])
        ok = np.isfinite(g["b_k"][1]) & (g["n_shape"] >= 10)
        ax[0].errorbar(m[ok], g["b_k"][1][ok], g["b_k_err"][1][ok], fmt=LS[n], color=COL[c], label=label(c, n), lw=1)
        ax[1].semilogx(m[ok], g["c_to_a_median"][ok], LS[n], color=COL[c])
    ax[0].set(xscale="log", xlabel="M200m [Msun/h]", ylabel="b_K", title="Shape alignment with the tidal field, z = 0")
    ax[1].set(xlabel="M200m [Msun/h]", ylabel="median c/a", title="Halo axis ratio")
    ax[0].legend(fontsize=7, ncol=2)
    save(fig, out, "alignments")


def fig_subhalos(p, out, rec):
    fig, ax = plt.subplots(figsize=(6, 4))
    for c, n, d in each(p):
        g = d["subhalos"][0]
        mu = g["mu_edges"]
        i = int(np.argmax(g["n_hosts"] * (g["mu_complete"] < -1.5))) if np.any(g["mu_complete"] < -1.5) else len(g["n_hosts"]) - 1
        cum = g["counts"][i].sum(axis=1)[::-1].cumsum()[::-1] / max(g["n_hosts"][i], 1)
        e = g["mass_edges"]
        ax.semilogy(mu[:-1], cum, LS[n], color=COL[c], label=f"{label(c, n)}, M200m {np.sqrt(e[i] * e[i + 1]):.2g}")
    ax.set(xlabel="log10 (M_vir,sub / M200m,host)", ylabel="N(> mu) per host", title="Subhalo mass function, z = 0")
    ax.legend(fontsize=6)
    save(fig, out, "subhalos")


def fig_halotable(p, out, rec):
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    for c, n, d in each(p):
        t = d["halotable/table"][0]
        m = t["M200m"]
        e = np.logspace(np.log10(np.nanpercentile(m, 1)), np.log10(np.nanmax(m)), 15)
        idx = np.digitize(m, e) - 1
        for j, q in enumerate(("spin_bullock", "Xoff")):
            v = t[q] / (t["Rvir"] if q == "Xoff" else 1.0)
            med = [np.nanmedian(v[idx == b]) if np.sum(idx == b) > 20 else np.nan for b in range(len(e) - 1)]
            ax[j].semilogx(np.sqrt(e[1:] * e[:-1]), med, LS[n], color=COL[c], label=label(c, n))
    ax[0].set(xlabel="M200m [Msun/h]", ylabel="median spin (Bullock)", title="Halo table: spin, z = 0")
    ax[1].set(xlabel="M200m [Msun/h]", ylabel="median X_off / R_vir", title="Halo table: offset")
    ax[0].legend(fontsize=7, ncol=2)
    save(fig, out, "halotable")


def fig_profiles(p, out, rec):
    fig, ax = plt.subplots(figsize=(6, 4))
    for c, n, d in each(p):
        g, at = d["profiles/200m"]
        if len(g["mass"]) == 0:
            continue
        r = g["r_edges"]
        sel = (g["mass"] > 1e14) & (g["mass"] < 3e14)
        if sel.sum() < 5:
            continue
        shell = 4 / 3 * np.pi * (r[1:] ** 3 - r[:-1] ** 3)
        rho = (g["counts"][sel] * at["particle_mass"] / g["mass"][sel, None]).mean(axis=0) / shell
        ax.loglog(np.sqrt(r[1:] * r[:-1]), rho * np.sqrt(r[1:] * r[:-1]) ** 2, LS[n], color=COL[c], label=f"{label(c, n)} ({sel.sum()})")
    ax.set(xlabel="r / R200m", ylabel="r$^2$ rho / M200m (stacked)", title="Density profiles, 1-3e14 Msun/h, z = 0")
    ax.legend(fontsize=7)
    save(fig, out, "profiles")


def fig_cut(cut, out, rec):
    fig, ax = plt.subplots(1, 3, figsize=(15, 4))
    q = cut["quantisation_z0"]
    from prod_dmo_nbody.analysis.hmf import MASS_EDGES

    centre = np.sqrt(MASS_EDGES[1:] * MASS_EDGES[:-1])
    rows = cut["smooth_rows"]
    for c in COSMO:
        n = centre / (cut["particle_mass"][c] * cut["rockstar_mass_factor"])
        ok = (n > 10) & (n < 300)
        ax[0].semilogx(n[ok], np.array(q[c])[ok], "o-", ms=3, color=COL[c], label=c)
        rc = [r for r in rows if r["cosmology"] == c and r["z"] < 0.01]
        ax[1].semilogx([r["n"] for r in rc], [r["f"] for r in rc], "x", color=COL[c], ms=4)
        ax[1].errorbar([r["n"] for r in rc], [r["S"] for r in rc], [r["S_err"] for r in rc], fmt="o", ms=3, color=COL[c], label=c)
    nn = np.geomspace(18, 500)
    th = cut["fits"]["all"]["theta"]
    ax[1].plot(nn, 1 - th[0] * (nn / 20) ** -th[1], "k-", lw=1, label=f"1 - {th[0]:.3f} (n/20)$^{{-{th[1]:.2f}}}$")
    ax[0].set(xlabel="particles of the coarse box", ylabel="integers / width (slope-weighted)", title="Mass quantisation of 0.1-dex bins")
    ax[0].axhline(1, color="k", lw=0.5)
    ax[1].set(xlabel="particles of the coarse box", ylabel="N(188$^3$)/N(752$^3$)", ylim=(0.6, 1.15),
              title="Deficit, z = 0: raw (x), quantisation removed (o)")
    ax[1].axhline(1, color="k", lw=0.5)
    for c in ("c02", "c10"):
        w = [r for r in cut["windows"] if r["cosmology"] == c]
        x = [np.sqrt(r["window"][0] * r["window"][1]) for r in w]
        ax[2].errorbar(np.array(x) * (0.97 if c == "c02" else 1.03), [r["raw"]["mean"] for r in w], [r["raw"]["mean_err"] for r in w], fmt="x", color=COL[c], label=f"{c} raw")
        ax[2].errorbar(x, [r["corrected"]["mean"] for r in w], [r["corrected"]["mean_err"] for r in w], fmt="o", color=COL[c], label=f"{c} quantisation removed")
    ax[2].axhspan(0.99, 1.01, color="grey", alpha=0.2)
    ax[2].set(xscale="log", xlabel="window of coarse particles (geometric centre)", ylabel="D_c, mean over z <= 1", title="Cancellation by particle window")
    for a in ax[:2]:
        a.legend(fontsize=7)
    ax[2].legend(fontsize=7)
    save(fig, out, "particle_cut")
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    pr = cut["predictions"]
    for r in pr:
        ax[0].errorbar(np.log(r["sigma8"] / 0.8159), r["Delta_20"], r["Delta_20_err"], fmt="o", ms=4,
                       color={"axial": "#1f4e79", "corners": "#c0504d"}[r["stage"]])
        ax[0].annotate(r["cosmology"], (np.log(r["sigma8"] / 0.8159), r["Delta_20"]), fontsize=6)
    ax[0].axhspan(-0.01, 0.01, color="grey", alpha=0.2)
    ax[0].set(xlabel="ln (sigma_8 / sigma_8,Planck)", ylabel="Delta: D_c - 1 at 20 particles",
              title="Departure predicted per cosmology (axial blue, corners red)")
    cs = cut["costs"]
    ax[1].plot([c["cut"] for c in cs], [c["suite_core_hours_new"] for c in cs], "o-", label="uniform cut")
    ax[1].axhline(cut["tailored"]["suite_core_hours_new"], color="#c0504d", ls="--", label="cut per cosmology")
    ax[1].axhline(cs[0]["suite_core_hours"], color="k", lw=0.5, label="frozen suite")
    ax[1].set(xscale="log", yscale="log", xlabel="particles at the lower edge of a window (Planck)", ylabel="suite core-hours (GADGET-4)",
              title="Cost of the cut")
    ax[1].legend(fontsize=7)
    save(fig, out, "particle_cut_design")


def fig_cost(cost, pred, out, rec):
    fig, ax = plt.subplots(1, 2 if pred else 1, figsize=(11 if pred else 6, 4))
    ax = np.atleast_1d(ax)
    for r in cost["runs"]:
        c, n = r["run"][:3], r["run"].split("_N")[1]
        z = [1 / o["a"] - 1 for o in r["outputs"]]
        ax[0].plot(z, [o["wall_s"] for o in r["outputs"]], LS[n] + "o", ms=3, color=COL[c], label=f"{label(c, n)} measured")
        ax[0].plot(z, [o["model_wall_s"] for o in r["outputs"]], ":", color=COL[c])
    ax[0].set(yscale="log", xlabel="z", ylabel="analysis wall time per output [s]", title="Analysis on one node: measured, and the feasibility model (dotted)")
    ax[0].legend(fontsize=6, ncol=2)
    if pred:
        names = [x["layout"] for x in pred["suite"]]
        vals = [x["analysis_core_hours"] for x in pred["suite"]]
        ax[1].bar(names, vals, color="#1f4e79")
        ax[1].axhline(pred["gadget_core_hours"], color="#c0504d", label="GADGET-4 (frozen suite)")
        ax[1].set(yscale="log", ylabel="analysis core-hours of the suite", title="Predicted analysis cost of the suite")
        ax[1].legend(fontsize=7)
        ax[1].tick_params(axis="x", labelsize=7, rotation=20)
    save(fig, out, "analysis_cost")


def fmt(x, d=4):
    return f"{x:.{d}f}"


def page(name, cut, joint, cost, pred, rec):
    """Return the Markdown of the page."""
    win = {(tuple(r["window"]), r["cosmology"]): r for r in cut["windows"]}
    j = {c: v[0] for c, v in joint["joint"].items()}
    th, the = cut["fits"]["all"]["theta"], np.sqrt(np.diag(cut["fits"]["all"]["cov"]))
    thb, theb = cut["fits"]["all_beta"]["theta"], np.sqrt(np.diag(cut["fits"]["all_beta"]["cov"]))
    g = cut["gradients"]
    ge = np.sqrt(np.diag(g["cov"]))
    pr = sorted(cut["predictions"], key=lambda p: -p["n_planck"])
    costs = {c["cut"]: c for c in cut["costs"]}
    fine = [r for r in cost["runs"] if r["run"].endswith("N0752")]
    coarse = [r for r in cost["runs"] if r["run"].endswith("N0188")]
    L = []
    a = L.append
    a(f"# The cancellation runs at 480 Mpc/h ({name})")
    a("")
    a("This page shows the products of the six runs of the cancellation test C8 on Kraken, the particle cut of the ratio boxes designed from them, and the cost of their analysis.")
    a("The runs are boxes of 480 Mpc/h with 188³ and 752³ particles at Planck (c00), at the upper face in Ω_m (c02) and at the upper face in A_s (c10), from the same modes with fixed amplitudes, each analysed at nine outputs.")
    a(f"The numbers come from `{name}.json` and the JSONs it names, written by `tools/c8_products_page.py`, `tools/particle_cut.py`, `tools/c8_cancellation.py` and `tools/analysis_cost.py`.")
    a("In every figure the colour is the cosmology, solid lines the 752³ boxes and dashed lines the 188³ boxes.")
    a("")
    a("## Summary statistics")
    a("")
    for f, t in (("spectra_mm", "Matter power spectrum, and the coarse box over the fine one."),
                 ("hmf", "Mass function at 200m above 20 particles, and the coarse counts over the fine ones per bin."),
                 ("spectra_hm", "Halo-matter power spectra in three mass bins."),
                 ("spectra_hh", "Halo-halo power spectra, shot noise removed."),
                 ("bias", "Large-scale bias at z = 0 and z = 1 (fit of b0 + b2 k² to P_hm/P_mm)."),
                 ("conc", "Concentration c200m above 1 000 particles."),
                 ("bnl", "Bias against peak height in the bins of β^NL, and β^NL of the middle bin."),
                 ("halostats_bias2", "Quadratic and tidal bias against b1."),
                 ("halostats_secondary", "Secondary bias: the upper and lower quartiles of five properties."),
                 ("alignments", "Alignment of halo shapes with the tidal field, and the axis ratio c/a."),
                 ("subhalos", "Subhalo mass function per host, in the most massive bin with complete subhaloes."),
                 ("halotable", "Spin and offset of the halo table."),
                 ("profiles", "Stacked density profiles of haloes of 1-3×10¹⁴ Msun/h.")):
        a(f"![{t}]({name}/{f}.png)")
        a("")
        a(t)
        a("")
    a("## The particle cut of the ratio boxes")
    a("")
    a("### What the cancellation measured")
    a("")
    a(f"With the outputs at z ≤ 0.5 combined through their jackknife covariance ({joint['jack']}³ cells), D_c at 20-50 particles is {fmt(j['c02']['mean'])} ± {fmt(j['c02']['mean_err'])} for c02 and {fmt(j['c10']['mean'])} ± {fmt(j['c10']['mean_err'])} for c10, with χ² of D_c = 1 equal to {j['c02']['chi2']:.2f} and {j['c10']['chi2']:.2f} for three outputs.")
    a("")
    a("### Mass quantisation")
    a("")
    a(f"A halo of a box has a mass n m_p with n an integer: the masses of the 188³ catalogues are multiples of {cut['rockstar_mass_factor']} m_p.")
    a("A bin of 0.1 dex therefore holds a number of integers that differs from its width in particles, and at 20-50 particles that changes its count by -13 to +11 per cent against a box of continuous masses (left panel).")
    a("The pattern depends only on m_p and the bin edges, so it is the same in c00 and c10 and different in c02.")
    a("Dividing the coarse counts by it leaves a smooth deficit (middle panel), and changes D_c as the right panel shows:")
    a("")
    a("| Window (particles) | c02 raw | c02 quantisation removed | c10 raw | c10 quantisation removed |")
    a("|---|---|---|---|---|")
    for w in ((20, 50), (50, 100), (100, 200), (200, 400)):
        r2, r10 = win[(w, "c02")], win[(w, "c10")]
        a(f"| {w[0]}-{w[1]} | {fmt(r2['raw']['mean'])} ± {fmt(r2['raw']['mean_err'])} | {fmt(r2['corrected']['mean'])} ± {fmt(r2['corrected']['mean_err'])} | {fmt(r10['raw']['mean'])} ± {fmt(r10['raw']['mean_err'])} | {fmt(r10['corrected']['mean'])} ± {fmt(r10['corrected']['mean_err'])} |")
    a("")
    a(f"(Means over the {len(win[((20, 50), 'c02')]['D_raw'])} outputs at z ≤ {cut['zmax']:g}, {cut['jack']}³ jackknife cells.)")
    a("The correction is arithmetic on the bin edges and costs no precision, so the design applies it.")
    a("")
    a("![Quantisation, deficit and D_c by particle window](" + name + "/particle_cut.png)")
    a("")
    a("### The smooth deficit")
    a("")
    a(f"Above {cut['n_min_fit']:g} particles the deficit of the coarse boxes is S = 1 - A (n/20)^-α with A = {fmt(th[0])} ± {fmt(the[0])} and α = {th[1]:.3f} ± {the[1]:.3f} (χ² = {cut['fits']['all']['chi2']:.1f} for {cut['fits']['all']['dof']} degrees of freedom).")
    a(f"A term in peak height, (ν/2)^β, gives β = {thb[2]:.3f} ± {theb[2]:.3f}: the deficit does not follow ν.")
    a(f"Fitted per cosmology, A is {fmt(cut['fits']['c00']['theta'][0])} for c00, {fmt(cut['fits']['c02']['theta'][0])} for c02 and {fmt(cut['fits']['c10']['theta'][0])} for c10.")
    a("")
    a("### The departure across the suite")
    a("")
    a("What the correction leaves is modelled as D_c - 1 = Δ (n/20)^-α, with the α of the smooth deficit and Δ = g_s Δln σ_8 + g_m ΔΩ_m.")
    a(f"The two faces fix g_s = {g['g_sigma8']:.3f} ± {ge[0]:.3f} and g_m = {g['g_omega_m']:.3f} ± {ge[1]:.3f}; Ω_b, h and n_s are assumed to act through σ_8 alone.")
    a(f"The corners lie far beyond the two faces in σ_8 (from {min(p['sigma8'] for p in pr):.3f} to {max(p['sigma8'] for p in pr):.3f}, against 0.898 and 0.973 for c10 and c02), so their Δ is an extrapolation.")
    a("The cosmologies that need the most particles at the lower edge of a window, for |D_c - 1| plus one standard error within 1 per cent, are:")
    a("")
    a("| Cosmology | σ_8 | Ω_m | Δ at 20 particles | Particles needed (Planck) |")
    a("|---|---|---|---|---|")
    for p_ in pr[:8]:
        a(f"| {p_['cosmology']} | {p_['sigma8']:.3f} | {p_['omega_m']:.2f} | {p_['Delta_20']:+.4f} ± {p_['Delta_20_err']:.4f} | {p_['n_planck']:.0f} |")
    a("")
    a("![Departure per cosmology and cost of the cut](" + name + "/particle_cut_design.png)")
    a("")
    a("### Cost")
    a("")
    a("At fixed box the particles of a ratio box scale with the cut, and its GADGET-4 core-hours as N³ (taken from the predicted core-hours of the frozen suite):")
    a("")
    a("| Cut (particles) | Ratio boxes (core-h) | Suite (core-h) |")
    a("|---|---|---|")
    for x, c in sorted(costs.items()):
        a(f"| {x} | {c['ratio_core_hours_new']:.3g} | {c['suite_core_hours_new']:.3g} |")
    t = cut["tailored"]
    a(f"| per cosmology | {t['ratio_core_hours_new']:.3g} | {t['suite_core_hours_new']:.3g} |")
    a("")
    a("A cut per cosmology is possible because N-GenIC gives two boxes of the same side and seed the same modes below the smaller Nyquist frequency (the coarse and fine boxes of C8 start so); each level then needs its own Planck boxes, included above.")
    a("")
    a("## Analysis cost")
    a("")
    a(f"On one node the analysis of the nine outputs took {min(r['analysis_wall_h'] for r in fine):.2f}-{max(r['analysis_wall_h'] for r in fine):.2f} h for the 752³ runs and {min(r['analysis_wall_h'] for r in coarse):.2f}-{max(r['analysis_wall_h'] for r in coarse):.2f} h for the 188³ runs, {min(r['ratio_to_model'] for r in cost['runs']):.1f}-{max(r['ratio_to_model'] for r in cost['runs']):.1f} times the cost model of the feasibility study.")
    a("Most of it is the halo meshes: the halo power spectra take one mesh per mass bin, mass definition and fold, β^NL one per bin of peak height, all on rank 0 and, in those runs, on one FFT thread.")
    if pred:
        cal = pred["calibration"]
        a(f"The model of `prod_dmo_nbody.costmodel`, with mesh times measured on a Kraken node and the other parts from these runs ({cal['read_s_per_particle_node'] * 752**3:.0f} s per output to read and transform 752³ particles, {cal['rockstar_s_per_particle_node'] * 752**3:.0f} s of Rockstar), predicts the analysis of the suite:")
        a("")
        a("| Layout | Analysis (core-h) | Over GADGET-4 |")
        a("|---|---|---|")
        for x in pred["suite"]:
            a(f"| {x['layout']} | {x['analysis_core_hours']:.3g} | {x['analysis_core_hours'] / pred['gadget_core_hours']:.2f} |")
        a("")
        a(f"`distributed` spreads the halo meshes over {pred['procs']} processes on every node of a run.")
    a("")
    a("![Analysis time per output and its prediction](" + name + "/analysis_cost.png)")
    a("")
    return "\n".join(L) + "\n"


def main(argv):
    data, cut_p, joint_p, cost_p = argv[1:5]
    pred_p = argv[5] if len(argv) > 5 and argv[5].endswith(".json") else None
    name = argv[-1] if not argv[-1].endswith(".json") else "c8_L0480"
    out = ROOT / "docs" / "validation" / name
    p = {(c, n, k): load(data, run_id(c, n), k) for c in COSMO for n in NS for k in (OUT_Z0, OUT_Z1)}
    cut, joint, cost = (json.loads(Path(x).read_text()) for x in (cut_p, joint_p, cost_p))
    pred = json.loads(Path(pred_p).read_text()) if pred_p else None
    rec = {"data": str(data), "particle_cut": cut_p, "joint": joint_p, "analysis_cost": cost_p, "cost_prediction": pred_p}
    for f in (fig_mm, fig_hmf, fig_bias, fig_conc, fig_bnl, fig_bias2, fig_secondary, fig_alignments, fig_subhalos,
              fig_halotable, fig_profiles):
        f(p, out, rec)
    fig_spectra_h(p, out, "hm")
    fig_spectra_h(p, out, "hh")
    fig_cut(cut, out, rec)
    fig_cost(cost, pred, out, rec)
    write_json(ROOT / "docs" / "validation" / f"{name}.json", rec)
    write_text(ROOT / "docs" / "validation" / f"{name}.md", page(name, cut, joint, cost, pred, rec))
    print(json.dumps({"figures": sorted(x.name for x in out.glob("*.png"))}))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
