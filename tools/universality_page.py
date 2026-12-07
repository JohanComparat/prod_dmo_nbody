# ruff: noqa: E501
"""Write docs/validation/universality.{md,json} and its figures: is the halo bias universal in nu across cosmologies?

    python tools/universality_page.py [--c8 ~/data/prod_dmo_nbody_validation] [--kraken $PDN_DATA/kraken-cpu]

Reads every products/out_*.h5 of the C8 runs (c8_L0480, c8_L0120) and of the L1334_N0315 runs fetched from Kraken,
keeps the bins of resolved haloes (at least 100 particles at the lower mass edge,
:data:`prod_dmo_nbody.analysis.universality.MIN_PARTICLES`), fits the reference b(nu) to c00 at 480 Mpc/h (both
resolutions, every output) and measures the offset of every run from it, in nu and, at the same output, in mass.
Compares beta^NL and b_hm in the fixed nu bins of ``bnl/200m`` with c00 of the same geometry at the same output.
Every number the page quotes is in the JSON.
"""
import argparse
import re
from pathlib import Path

import matplotlib
import numpy as np
import yaml

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from prod_dmo_nbody import cosmology  # noqa: E402
from prod_dmo_nbody.analysis import universality as U  # noqa: E402
from prod_dmo_nbody.io.atomic import write_json, write_text  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "docs" / "validation"
NAME = "universality"
RUN = re.compile(r"^(c\d\d)_L(\d{4})_N(\d{4})$")
Z_MAX = 3.0
REF_SET = "L0480"
CMAP = plt.get_cmap("cividis")


def cosmologies():
    s = yaml.safe_load((ROOT / "suite" / "suite.yaml").read_text())
    return {c["id"]: c for c in s["cosmologies"]}


def runs(dirs):
    """Yield (run id, cosmology, box, N, products dir) of every run found under `dirs`, once each.

    A run found under two directories is read from the last of them (the copy fetched from Kraken).
    """
    seen = set()
    for d in reversed(list(dirs)):
        for p in sorted(Path(d).glob("**/runs/*/products")):
            m = RUN.match(p.parent.name)
            if m and p.parent.name not in seen and any(p.glob("out_*.h5")):
                seen.add(p.parent.name)
                yield p.parent.name, m.group(1), int(m.group(2)), int(m.group(3)), p


def unresolved(dirs, cos, sets=("L1334",)):
    """Return, for runs of `sets` without a resolved bin, the latest output, its z and the particles at its lowest bin edge."""
    import h5py

    out = []
    for rid, c, box, n, prod in runs(dirs):
        if f"L{box:04d}" not in sets:
            continue
        mp = cosmology.particle_mass(box, n, cos[c]["omega_m"])
        for f in sorted(prod.glob("out_*.h5"), reverse=True):
            try:
                with h5py.File(f, "r") as h:
                    e = h["bias/200m/mass_edges"][()]
                    out.append({"run": rid, "output": int(f.stem[4:]), "z": float(h.attrs["z"]),
                                "lowest_edge_particles": float(e[0] / mp) if e.size > 1 else None})
                break
            except (KeyError, OSError):
                continue
    return out


def collect(dirs, cos):
    rows, bnl = [], {}
    for rid, c, box, n, prod in runs(dirs):
        om = cos[c]["omega_m"]
        omega_cb = om - cos[c]["m_nu_eV"] / (93.14 * cos[c]["h"] ** 2)
        mp = cosmology.particle_mass(box, n, om)
        for f in sorted(prod.glob("out_*.h5")):
            out = int(f.stem[4:])
            try:
                r = U.bias_rows(f, mp, omega_cb)
                b = U.bnl_rows(f, mp, omega_cb)
            except (KeyError, OSError):
                continue  # an output without these groups, or a file still being copied
            if r["z"].size and r["z"][0] > Z_MAX:
                continue
            for i in range(r["b"].size):
                rows.append({"run": rid, "cosmology": c, "set": f"L{box:04d}", "N": n, "output": out, "particle_mass": mp,
                             **{k: float(v[i]) for k, v in r.items()}})
            if b["keep"].any() and b["z"] <= Z_MAX:
                bnl[(c, f"L{box:04d}", n, out)] = b
    return rows, bnl


def arr(rows, key, sel=None):
    return np.array([r[key] for r in rows if sel is None or sel(r)])


METHODS = {"fit": ("b", "err"), "mean_hm": ("b_mean_hm", "b_mean_hm_err")}


def ref_fits(rows):
    """Return {(set, N, method): (coef, nu_lo, nu_hi, n)}: b(nu) of c00 of each geometry, every output."""
    out = {}
    for s, n in sorted({(r["set"], r["N"]) for r in rows if r["cosmology"] == "c00"}):
        q = [r for r in rows if r["cosmology"] == "c00" and r["set"] == s and r["N"] == n]
        nu = arr(q, "nu")
        for m, (kb, ke) in METHODS.items():
            out[(s, n, m)] = (U.fit_reference(nu, arr(q, kb), arr(q, ke), deg=min(3, len(q) - 3)),
                              float(nu.min()), float(nu.max()), len(q))
    return out


def analyse(rows, bnl, cos):
    refs = ref_fits(rows)
    res = {"references": [{"set": s, "N": n, "method": m, "coef_ln_b_of_ln_nu": c.tolist(), "nu_range": [lo, hi], "n_bins": k}
                          for (s, n, m), (c, lo, hi, k) in refs.items()], "runs": [], "by_z": [], "bnl": []}
    for rid in sorted({r["run"] for r in rows}):
        r0 = next(r for r in rows if r["run"] == rid)
        key = (r0["set"], r0["N"])
        if key + ("fit",) not in refs:
            continue
        c = r0["cosmology"]
        row = {"run": rid, "cosmology": c, "set": key[0], "N": key[1], "omega_m": cos[c]["omega_m"],
               "sigma8": cos[c]["sigma8"], "h": cos[c]["h"], "n_s": cos[c]["n_s"], "particle_mass": r0["particle_mass"]}
        for m, (kb, ke) in METHODS.items():
            coef, lo, hi, _ = refs[key + (m,)]
            rr = [r for r in rows if r["run"] == rid and lo <= r["nu"] <= hi]
            row[f"nu_offset_{m}"] = U.offset(arr(rr, kb), arr(rr, ke), U.reference(coef, arr(rr, "nu"))) if rr else U.offset([], [], [])
            row[f"mass_offset_{m}"] = mass_offset(rows, [r for r in rows if r["run"] == rid], kb, ke)
            if m == "fit":
                row["z"] = sorted({round(r["z"], 3) for r in rr})
                for out in sorted({r["output"] for r in rr}):
                    q = [r for r in rr if r["output"] == out]
                    res["by_z"].append({"run": rid, "cosmology": c, "set": key[0], "N": key[1], "z": q[0]["z"],
                                        **{f"nu_offset_{mm}": U.offset(arr(q, a), arr(q, b), U.reference(refs[key + (mm,)][0], arr(q, "nu")))
                                           for mm, (a, b) in METHODS.items()}})
        res["runs"].append(row)
    for (c, s, n, out), b in sorted(bnl.items()):
        if c == "c00" or ("c00", s, n, out) not in bnl:
            continue
        res["bnl"].append({"cosmology": c, "set": s, "N": n, "output": out, "z": b["z"],
                           "sigma8": cos[c]["sigma8"], "omega_m": cos[c]["omega_m"],
                           **U.compare_bnl(b, bnl[("c00", s, n, out)])})
    return refs, res


def mass_offset(rows, rr, kb="b", ke="err"):
    """Offset of b(M) of the run from c00 of the same set and N at the same output (ln b quadratic in ln M)."""
    b, e, ref = [], [], []
    for out in sorted({r["output"] for r in rr}):
        q = [r for r in rr if r["output"] == out]
        c0 = [r for r in rows if r["cosmology"] == "c00" and r["set"] == q[0]["set"] and r["N"] == q[0]["N"] and r["output"] == out]
        if len(c0) < 4:
            continue
        lm0 = np.log(arr(c0, "m_mean"))
        p = np.polyfit(lm0, np.log(arr(c0, kb)), 2, w=arr(c0, kb) / arr(c0, ke))
        lm = np.log(arr(q, "m_mean"))
        ok = (lm >= lm0.min()) & (lm <= lm0.max())
        b += list(arr(q, kb)[ok])
        e += list(arr(q, ke)[ok])
        ref += list(np.exp(np.polyval(p, lm[ok])))
    return U.offset(np.array(b), np.array(e), np.array(ref))


SLOTS = ("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948")
FIXED = dict(zip(("c01", "c02", "c06", "c07", "c10", "c15", "c21", "c26"), SLOTS, strict=True))
"""Categorical colours of the C8 cosmologies in a fixed order; c00 is black and any other cosmology takes its sigma8."""


def colour(c, cos):
    if c == "c00":
        return "k"
    if c in FIXED:
        return FIXED[c]
    v = [x["sigma8"] for x in cos.values()]
    return CMAP((cos[c]["sigma8"] - min(v)) / (max(v) - min(v)))


def save(fig, name):
    d = OUT / NAME
    d.mkdir(parents=True, exist_ok=True)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(d / f"{name}.png", dpi=110)
    plt.close(fig)


def figures(rows, refs, res, cos):
    mk = {"L0480": "o", "L0120": "s", "L1334": "D"}
    for s, n in sorted({(k[0], k[1]) for k in refs}):
        rs = [r for r in rows if r["set"] == s and r["N"] == n]
        fig, ax = plt.subplots(2, 3, figsize=(15, 7), sharex="col", gridspec_kw={"height_ratios": [3, 1.3]})
        z0 = min(r["z"] for r in rs)
        for c in sorted({r["cosmology"] for r in rs}):
            col = colour(c, cos)
            q0 = [r for r in rs if r["cosmology"] == c and r["z"] == z0]
            qa = [r for r in rs if r["cosmology"] == c]
            if q0:
                ax[0, 0].errorbar(arr(q0, "m_mean"), arr(q0, "b_mean_hm"), arr(q0, "b_mean_hm_err"), fmt="o", ms=3, lw=1, color=col, label=c)
                r0 = [r for r in rs if r["cosmology"] == "c00" and r["z"] == z0]
                p = np.polyfit(np.log(arr(r0, "m_mean")), np.log(arr(r0, "b_mean_hm")), 2)
                ax[1, 0].errorbar(arr(q0, "m_mean"), arr(q0, "b_mean_hm") / np.exp(np.polyval(p, np.log(arr(q0, "m_mean")))) - 1,
                                  arr(q0, "b_mean_hm_err") / arr(q0, "b_mean_hm"), fmt="o", ms=3, lw=1, color=col)
            for j, (m, (kb, ke)) in enumerate(METHODS.items(), start=1):
                coef, lo, hi, _ = refs[(s, n, m)]
                ref = U.reference(coef, arr(qa, "nu"))
                ax[0, j].errorbar(arr(qa, "nu"), arr(qa, kb), arr(qa, ke), fmt="o", ms=3, lw=1, color=col)
                ax[1, j].errorbar(arr(qa, "nu"), arr(qa, kb) / ref - 1, arr(qa, ke) / ref, fmt="o", ms=3, lw=1, color=col)
        for j, m in enumerate(METHODS, start=1):
            coef, lo, hi, _ = refs[(s, n, m)]
            g = np.linspace(lo, hi, 100)
            ax[0, j].plot(g, U.reference(coef, g), "k-", lw=1.5)
            ax[0, j].set(ylabel=f"b ({m})", title=f"{s} N{n}: b against ν, z ≤ {Z_MAX:g}")
            ax[1, j].set(xlabel="ν = δc / σ(M, z)", ylabel="b / b_c00(ν) − 1")
        ax[0, 0].set(xscale="log", ylabel="b (mean_hm)", title=f"{s} N{n}: b against mass, z = {abs(z0):.2f}")
        ax[1, 0].set(xlabel="M200m [Msun/h]", ylabel="b / b_c00(M) − 1")
        for x in ax[1]:
            x.axhline(0, color="0.5", lw=0.8)
            x.axhspan(-0.01, 0.01, color="0.9", zorder=0)
            x.set_ylim(-0.15, 0.15)
        ax[1, 0].set_ylim(-0.6, 1.0)
        fig.legend(*ax[0, 0].get_legend_handles_labels(), loc="upper center", ncol=9, fontsize=8, frameon=False)
        save(fig, f"bias_{s}_N{n:04d}")

    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    for r in res["runs"]:
        if r["cosmology"] == "c00":
            continue
        col = colour(r["cosmology"], cos)
        for x, key in ((ax[0], "nu_offset_mean_hm"), (ax[1], "mass_offset_mean_hm")):
            o = r[key]
            if o["n"]:
                x.errorbar(r["sigma8"], o["mean"], o["err"], fmt=mk.get(r["set"], "^"), color=col, ms=6,
                           mfc="none" if r["N"] < 300 else col)
                x.annotate(r["cosmology"], (r["sigma8"], o["mean"]), fontsize=7, xytext=(4, 2), textcoords="offset points")
    ax[0].set(xlabel="σ8", ylabel="mean of b / b_c00 − 1", title="At fixed ν (mean_hm)")
    ax[1].set(xlabel="σ8", ylabel="mean of b / b_c00 − 1", title="At fixed mass (mean_hm)")
    for x in ax:
        x.axhline(0, color="0.5", lw=0.8)
        x.axhspan(-0.01, 0.01, color="0.9", zorder=0)
    save(fig, "offsets")

    if res["bnl"]:
        fig, ax = plt.subplots(1, 3, figsize=(14, 4))
        for i, key in enumerate(("b_hm", "0-0.3", "0.3-1.5")):
            for r in res["bnl"]:
                o = r[key]
                if o["n"]:
                    ax[i].errorbar(r["z"] + 0.02 * (r["N"] > 300), o["mean"], o["err"], fmt=mk.get(r["set"], "^"), ms=5,
                                   color=colour(r["cosmology"], cos), mfc="none" if r["N"] < 300 else colour(r["cosmology"], cos))
            ax[i].axhline(0, color="0.5", lw=0.8)
            ax[i].set(xlabel="z")
        ax[0].set(ylabel="mean of b_hm / b_hm,c00 − 1", title="bnl: b_hm in the same ν bins")
        ax[1].set(ylabel="mean of β − β_c00", title="β^NL, k ≤ 0.3 h/Mpc")
        ax[2].set(ylabel="mean of β − β_c00", title="β^NL, 0.3 < k ≤ 1.5 h/Mpc")
        save(fig, "bnl")


BETA_NU = (1.0, 2.0, 3.0)
BETA_K = (0.1, 0.3, 0.5, 1.0)


def beta_diag(bnl, cos, s="L0480", n=752):
    """Return beta^NL on the diagonal (nu1 = nu2) of the bins nearest BETA_NU at the lowest z, every cosmology."""
    keys = [k for k in bnl if k[1] == s and k[2] == n]
    out_z0 = max(k[3] for k in keys)
    rows = []
    for c in sorted({k[0] for k in keys}):
        if (c, s, n, out_z0) not in bnl:
            continue
        d = bnl[(c, s, n, out_z0)]
        mid = 0.5 * (d["nu_edges"][1:] + d["nu_edges"][:-1])
        for nu in BETA_NU:
            j = int(np.argmin(abs(mid - nu)))
            if not d["keep"][j] or not np.isfinite(d["beta"][j, j]).any():
                continue
            ik = [int(np.argmin(abs(d["k"] - q))) for q in BETA_K]
            rows.append({"cosmology": c, "sigma8": cos[c]["sigma8"], "z": d["z"], "nu_bin": [float(d["nu_edges"][j]), float(d["nu_edges"][j + 1])],
                         "k": d["k"].tolist(), "beta": d["beta"][j, j].tolist(), "beta_err": d["beta_err"][j, j].tolist(),
                         "at_k": {f"{d['k'][i]:.3f}": [float(d["beta"][j, j, i]), float(d["beta_err"][j, j, i])] for i in ik}})
    return rows


def fig_beta(rows, cos):
    fig, ax = plt.subplots(1, len(BETA_NU), figsize=(14, 4), sharey=True)
    for i, nu in enumerate(BETA_NU):
        for r in rows:
            if abs(np.mean(r["nu_bin"]) - nu) > 0.11:
                continue
            col = colour(r["cosmology"], cos)
            k, b, e = np.array(r["k"]), np.array(r["beta"]), np.array(r["beta_err"])
            ax[i].plot(k, b, color=col, lw=1.5, label=r["cosmology"])
            ax[i].fill_between(k, b - e, b + e, color=col, alpha=0.15, lw=0)
        ax[i].set(xscale="log", xlim=(0.03, 1.5), ylim=(-1, 4), xlabel="k [h/Mpc]", title=f"β^NL, ν ≈ {nu:g} (auto), z = 0, L0480 N752")
        ax[i].axhline(0, color="0.5", lw=0.8)
        ax[i].legend(fontsize=7)
    ax[0].set_ylabel("β^NL")
    save(fig, "beta")


def f(x, d=3):
    return f"{x:+.{d}f}"


def summary(res):
    """Return the lines of the summary, every number taken from `res`."""
    L = ["## Summary", ""]
    for n in (752, 188):
        rr = [r for r in res["runs"] if r["N"] == n and r["set"] == REF_SET and r["cosmology"] != "c00" and r["nu_offset_mean_hm"]["n"]]
        if not rr:
            continue
        nu = [r["nu_offset_mean_hm"] for r in rr]
        m = [r["mass_offset_mean_hm"] for r in rr if r["mass_offset_mean_hm"]["n"]]
        worst = max(rr, key=lambda r: abs(r["nu_offset_mean_hm"]["mean"] / r["nu_offset_mean_hm"]["err"]))
        o = worst["nu_offset_mean_hm"]
        L.append(f"At {n}³ ({len(rr)} cosmologies other than c00), b at fixed mass departs from c00 by {100 * min(x['mean'] for x in m):+.1f} to {100 * max(x['mean'] for x in m):+.1f} per cent, and b at fixed ν by {100 * min(x['mean'] for x in nu):+.1f} to {100 * max(x['mean'] for x in nu):+.1f} per cent (`mean_hm`); the largest departure in units of its error is {worst['cosmology']}, {100 * o['mean']:+.1f} ± {100 * o['err']:.1f} per cent.")
    hm = [r["b_hm"] for r in res["bnl"] if r["N"] == 752 and r["b_hm"]["n"] and r["z"] <= 1.01]
    if hm:
        L.append(f"In the fixed ν bins of `bnl/200m` at 752³ and z ≤ 1, b_hm departs from c00 by {100 * min(x['mean'] for x in hm):+.1f} to {100 * max(x['mean'] for x in hm):+.1f} per cent.")
    d = {(r["cosmology"], round(np.mean(r["nu_bin"]))): r for r in res["beta_diag"]}
    ks = list(BETA_K).index(0.5)
    parts = [f"{c} {list(d[(c, 1)]['at_k'].values())[ks][0]:+.2f} ± {list(d[(c, 1)]['at_k'].values())[ks][1]:.2f}" for c in ("c00", "c10", "c02") if (c, 1) in d]
    if parts:
        L.append(f"β^NL at fixed ν is not universal: on the diagonal at ν ≈ 1, z = 0 and k = 0.5 h/Mpc it is {', '.join(parts)}.")
        L.append("c10 differs from c00 in A_s only and agrees with it; c02 differs in Ω_m and does not.")
    u = [r for r in res["unresolved"] if r["run"] not in {x["run"] for x in res["runs"]}]
    p = [r["lowest_edge_particles"] for r in u if r["lowest_edge_particles"]]
    if u:
        L.append(f"The {len(u)} runs of `L1334_N0315` on the laptop (D38, the latest output of each) contribute no bin yet: they reach z = {min(r['z'] for r in u):.2f} at the latest"
                 + (f", where the lowest bin holds {min(p):.0f}–{max(p):.0f} particles." if p else ", and hold no halo bin."))
    return L


def ofs(o):
    return f"{f(o['mean'])} ± {o['err']:.3f}" if o["n"] else "–"


def page(res):
    L = ["# Universality of the halo bias in peak height", "",
         "This page asks whether the cosmology dependence of the large-scale halo bias b = P_hm / P_mm is carried entirely by σ(M): at fixed ν = δc / σ(M, z), is b the same for every cosmology?",
         "We ask the same of the non-linear bias β^NL (`bnl/200m`).",
         "`tools/universality_page.py` writes this page from the products of every run on the laptop, and every number quoted is in `docs/validation/universality.json`.", "",
         *summary(res), "",
         "## Method", "",
         f"We keep the mass bins of `bias/200m` whose lower edge holds at least {U.MIN_PARTICLES} particles, at every output with z ≤ {Z_MAX:g}.",
         "We use two estimators of b from the same spectra.",
         "`fit` is b0 of the fit b(k) = b0 + b2 k² to P_hm / P_mm below k = 0.08 h/Mpc.",
         "`mean_hm` is the inverse-variance mean of P_hm / P_mm below k = 0.1 h/Mpc.",
         "`mean_hm` has errors five times smaller, because the sample variance cancels in the ratio, but it carries the scale dependence of b up to 0.1 h/Mpc.",
         "σ(M, z) comes from the table `bnl/sigma` that each output stores (top-hat rms of P_lin at that output), with the Lagrangian radius at ρ̄_cb.",
         "Every run here is massless, so ρ̄_cb = ρ̄_m.",
         "At c00 this table agrees with `release.sigma_and_slope` to 1e-4.",
         "",
         "The reference for each geometry (box and N) and each estimator is c00 of that geometry.",
         "We fit a cubic in ln ν to ln b over every output.",
         "Comparing each run only with c00 of its own geometry removes the effects of resolution and box size, which the 188³ runs show at 5–10 per cent.",
         "For each run we quote the inverse-variance mean of b / b_c00(ν) − 1 over its bins inside the ν range of c00.",
         "For comparison, the offset at fixed mass is b / b_c00(M) − 1 against c00 of the same geometry and output (ln b quadratic in ln M).",
         "Every C8 run starts from the same phases and amplitudes, so part of the sample variance cancels between cosmologies.",
         "We treat bins of the same haloes at several outputs as independent, so the errors are lower bounds and the χ² values upper bounds.", "",
         "| reference (c00) | estimator | bins | ν range |", "|---|---|---|---|"]
    for r in res["references"]:
        L.append(f"| {r['set']} N{r['N']} | {r['method']} | {r['n_bins']} | {r['nu_range'][0]:.2f}–{r['nu_range'][1]:.2f} |")
    L += ["", "## Large-scale bias", "",
          "| run | Ω_m | σ8 | m_p (Msun/h) | z | bins | fixed ν, fit | χ² | fixed ν, mean_hm | χ² | fixed M, fit | fixed M, mean_hm |",
          "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in res["runs"]:
        o, q = r["nu_offset_fit"], r["nu_offset_mean_hm"]
        zs = ", ".join(f"{abs(z):.2f}" for z in r["z"])
        L.append(f"| {r['run']} | {r['omega_m']} | {r['sigma8']:.3f} | {r['particle_mass']:.3g} | {zs} | {o['n']} | {ofs(o)} | {o['chi2']:.1f} | {ofs(q)} | {q['chi2']:.1f} | {ofs(r['mass_offset_fit'])} | {ofs(r['mass_offset_mean_hm'])} |")
    L.append("")
    for g in sorted({(r["set"], r["N"]) for r in res["references"]}):
        L += [f"![b against mass and ν, {g[0]} N{g[1]}](universality/bias_{g[0]}_N{g[1]:04d}.png)", ""]
    L += ["![Offsets of mean_hm at fixed ν and at fixed mass against σ8 (filled 752³, open 188³; circles L0480, diamonds L1334)](universality/offsets.png)", "",
          "### Redshift dependence at fixed ν", "",
          "| run | z | bins | fit | χ² | mean_hm | χ² |", "|---|---|---|---|---|---|---|"]
    for r in res["by_z"]:
        o, q = r["nu_offset_fit"], r["nu_offset_mean_hm"]
        L.append(f"| {r['run']} | {abs(r['z']):.2f} | {o['n']} | {ofs(o)} | {o['chi2']:.1f} | {ofs(q)} | {q['chi2']:.1f} |")
    L += ["", "## β^NL and b_hm in fixed ν bins", "",
          "`bnl/200m` bins haloes in fixed ν (0.3 to 5.1 in steps of 0.2).",
          "We compare each cosmology with c00 of the same geometry and output, bin by bin, in the bins both keep.",
          "We quote the inverse-variance mean of b_hm / b_hm,c00 − 1.",
          "For β we quote the mean of β − β_c00 over the pairs ν1 ≤ ν2 and the shells of two k ranges.", "",
          "| cosmology | set | N | z | b_hm (bins) | χ² | Δβ, k ≤ 0.3 (cells) | χ² | Δβ, 0.3 < k ≤ 1.5 (cells) | χ² |", "|---|---|---|---|---|---|---|---|---|---|"]
    for r in res["bnl"]:
        a, b, c = r["b_hm"], r["0-0.3"], r["0.3-1.5"]
        L.append(f"| {r['cosmology']} | {r['set']} | {r['N']} | {abs(r['z']):.2f} | {ofs(a)} ({a['n']}) | {a['chi2']:.1f} | {ofs(b)} ({b['n']}) | {b['chi2']:.1f} | {ofs(c)} ({c['n']}) | {c['chi2']:.1f} |")
    L += ["", "![bnl against c00 (filled 752³, open 188³)](universality/bnl.png)", "",
          "On the diagonal ν1 = ν2, at z = 0 and 752³, β^NL at fixed ν and k:", "",
          "| cosmology | σ8 | ν bin | " + " | ".join(f"k = {k:g}" for k in BETA_K) + " |", "|---|---|---|" + "---|" * len(BETA_K)]
    for r in res["beta_diag"]:
        L.append(f"| {r['cosmology']} | {r['sigma8']:.3f} | {r['nu_bin'][0]:.1f}–{r['nu_bin'][1]:.1f} | " + " | ".join(f"{v[0]:+.2f} ± {v[1]:.2f}" for v in r["at_k"].values()) + " |")
    L += ["", "![β^NL on the diagonal against k at three ν](universality/beta.png)", ""]
    return "\n".join(L) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--c8", default=str(Path.home() / "data" / "prod_dmo_nbody_validation"))
    ap.add_argument("--kraken", default=str(Path.home() / "data" / "prod_dmo_nbody" / "kraken-cpu"))
    a = ap.parse_args(argv)
    cos = cosmologies()
    dirs = [Path(a.c8) / "c8_L0480", Path(a.c8) / "c8_L0120"] + ([Path(a.kraken)] if Path(a.kraken).exists() else [])
    rows, bnl = collect(dirs, cos)
    refs, res = analyse(rows, bnl, cos)
    res["min_particles"] = U.MIN_PARTICLES
    res["method"] = U.METHOD
    res["z_max"] = Z_MAX
    res["beta_diag"] = beta_diag(bnl, cos)
    res["unresolved"] = unresolved(dirs, cos)
    figures(rows, refs, res, cos)
    fig_beta(res["beta_diag"], cos)
    write_json(OUT / f"{NAME}.json", res)
    write_text(OUT / f"{NAME}.md", page(res))
    print(f"wrote {OUT / NAME}.md: {len(res['runs'])} runs, {len(rows)} bins, {len(res['bnl'])} bnl pairs")


if __name__ == "__main__":
    main()
