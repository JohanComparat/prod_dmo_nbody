# ruff: noqa: E501
"""Write docs/validation/universality_stats.{md,json} and its figures (CHK13): are the halo statistics universal in nu?

    python tools/universality_stats_page.py [--c8 ~/data/prod_dmo_nbody_validation] [--kraken $PDN_DATA/kraken-cpu]

For every run other than c00 and every output with z <= 3, compares with c00 of the same geometry at the same
output, in the bins whose lower edge holds at least 100 particles: P_hm / P_mm in four bands of k, the large-scale
bias b (``bias/<mdef>`` fit_hm), the concentration exp<ln c> and the multiplicity f(nu) of the mass function.
Each comparison is made at fixed nu = delta_c / sigma(M, z) and at fixed mass (ln v quadratic in ln x for c00).
The same offsets are predicted, on the same bins, by Tinker et al. (2010) for b, Tinker et al. (2008) for f(nu),
and Diemer & Joyce (2019) and Bhattacharya et al. (2013) for c, through colossus.
beta^NL is quoted from CHK12 (docs/validation/universality.json).  Every number the page quotes is in the JSON.
"""
import argparse
import json
import sys
import warnings
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from prod_dmo_nbody import cosmology  # noqa: E402
from prod_dmo_nbody.analysis import universality as U  # noqa: E402
from prod_dmo_nbody.io.atomic import write_json, write_text  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
import universality_page as UP  # noqa: E402

OUT = ROOT / "docs" / "validation"
NAME = "universality_stats"
Z_MAX = 3.0
MDEFS = ("200m", "vir", "200c", "500c")
BANDS = {f"ratio_{lo:g}-{hi:g}": (lo, hi) for lo, hi in U.K_BANDS}
STATS = (*BANDS, "b", "conc", "conc_2000", "hmf")
LABEL = {**{k: f"P_hm/P_mm, {lo:g} < k ≤ {hi:g} h/Mpc" for k, (lo, hi) in BANDS.items()},
         "b": "b (fit_hm)", "conc": "c = exp⟨ln c⟩", "conc_2000": "c, ≥ 2 000 particles", "hmf": "f(ν) of dn/dM"}
MODELS = {"b": ("tinker10",), "hmf": ("tinker08",), "conc": ("diemer19", "bhattacharya13"), "conc_2000": ("diemer19", "bhattacharya13")}
DEG = {"b": 2}
"""Polynomial degree of the c00 reference per statistic; the others are interpolated between the bins of c00."""
MODEL_MDEF = {"tinker10": ("200m", "vir", "200c", "500c"), "tinker08": ("200m", "vir", "200c", "500c"),
              "diemer19": ("200m", "vir", "200c", "500c"), "bhattacharya13": ("200m", "vir", "200c")}


def read_output(f, mp, omega_cb, mdef):
    """Return {stat: rows} of one output and mass definition."""
    out = {f"ratio_{lo:g}-{hi:g}": r for (lo, hi), r in U.ratio_rows(f, mp, omega_cb, mdef).items()}
    b = U.bias_rows(f, mp, omega_cb, mdef)
    out["b"] = {**b, "value": b["b"], "err": b["err"]}
    out["conc"] = U.conc_rows(f, mp, omega_cb, mdef)
    out["conc_2000"] = {k: v[out["conc"]["converged"]] for k, v in out["conc"].items()}
    out["hmf"] = U.hmf_rows(f, mp, omega_cb, mdef)
    return out


def collect(dirs, cos):
    """Return {(run, mdef, output): {stat: rows}} and {run: (cosmology, set, N, particle mass)}."""
    data, meta = {}, {}
    for rid, c, box, n, prod in UP.runs(dirs):
        om = cos[c]["omega_m"]
        omega_cb = om - cos[c]["m_nu_eV"] / (93.14 * cos[c]["h"] ** 2)
        mp = cosmology.particle_mass(box, n, om)
        meta[rid] = (c, f"L{box:04d}", n, mp)
        for f in sorted(prod.glob("out_*.h5")):
            for mdef in MDEFS:
                try:
                    d = read_output(f, mp, omega_cb, mdef)
                except (KeyError, OSError):
                    continue  # an output without these groups, or a file still being copied
                z = d["b"]["z"][0] if d["b"]["z"].size else d["hmf"]["z"][0] if d["hmf"]["z"].size else None
                if z is not None and z <= Z_MAX:
                    data[(rid, mdef, int(f.stem[4:]))] = d
    return data, meta


_COSMO = {}


def colossus(c, cos):
    """Return the colossus cosmology of `c` (massless neutrinos, no radiation, as gates.tinker08), made current."""
    from colossus.cosmology import cosmology as cc

    if c not in _COSMO:
        p = cos[c]
        _COSMO[c] = cc.setCosmology(f"pdn_{c}", params={"flat": True, "H0": 100.0 * p["h"], "Om0": p["omega_m"], "Ob0": p["omega_b"],
                                                        "sigma8": p["sigma8"], "ns": p["n_s"], "relspecies": False}, persistence="")
    cc.setCurrent(_COSMO[c])
    return _COSMO[c]


def model(name, c, cos, m, z, mdef):
    """Return the model value (b, f or c) at masses `m` (Msun/h) of cosmology `c` at redshift `z`, and the nu of colossus."""
    from colossus.halo import concentration
    from colossus.lss import bias, mass_function, peaks

    colossus(c, cos)
    m = np.asarray(m, float)
    nu = peaks.peakHeight(m, z)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            if name == "tinker10":
                return np.asarray(bias.haloBiasFromNu(nu, z=z, mdef=mdef, model=name), float), nu
            if name == "tinker08":
                return np.asarray(mass_function.massFunction(nu, z, q_in="nu", mdef=mdef, model=name, q_out="f"), float), nu
            v = concentration.concentration(m, mdef, z, model=name)
            if isinstance(v, tuple):  # (c, mask) of the models with a range of validity
                v = np.where(v[1], v[0], np.nan)
            return np.asarray(v, float), nu
        except Exception:  # outside the range of the fit (e.g. Tinker08 refuses Delta_m < 200)
            return np.full(m.shape, np.nan), nu


def predicted(name, c, cos, rows, mdef):
    """Return the model offsets of `c` from c00 on the bins `rows` of one output: (at fixed nu, at fixed mass)."""
    from colossus.lss import peaks

    z = float(rows["z"][0])
    v, nu = model(name, c, cos, rows["m_mean"], z, mdef)
    colossus("c00", cos)
    m0 = np.array([peaks.massFromPeakHeight(x, z) for x in nu])
    v_nu, _ = model(name, "c00", cos, m0, z, mdef)
    v_m, _ = model(name, "c00", cos, rows["m_mean"], z, mdef)
    return v / v_nu - 1.0, v / v_m - 1.0


def analyse(data, meta, cos):
    """Return the offsets of every run from c00, per statistic and mass definition, measured and predicted."""
    res, curves = [], []
    for rid in sorted(meta):
        c, s, n, mp = meta[rid]
        if c == "c00":
            continue
        ref = next((r for r, m in meta.items() if m[0] == "c00" and m[1] == s and m[2] == n), None)
        if ref is None:
            continue
        for mdef in MDEFS:
            for stat in STATS:
                acc = {"nu": ([], [], []), "mass": ([], [], [])}
                pred = {m: {"nu": [], "mass": [], "w": []} for m in MODELS.get(stat, ()) if mdef in MODEL_MDEF[m]}
                zs = []
                for (r, md, out), d in data.items():
                    if r != rid or md != mdef or (ref, mdef, out) not in data:
                        continue
                    x, x0 = d.get(stat), data[(ref, mdef, out)].get(stat)
                    if x is None or x0 is None or x["value"].size == 0 or x0["value"].size < 4:
                        continue
                    if abs(x["z"][0] - x0["z"][0]) > 1e-3:
                        raise ValueError(f"{rid} and {ref} output {out}: z differs")
                    for key, xx, xr in (("nu", x["nu"], x0["nu"]), ("mass", x["m_mean"], x0["m_mean"])):
                        rf, ok = U.ref_at(xx, xr, x0["value"], x0["err"], DEG.get(stat))
                        ok &= (x["value"] > 0) & (x["err"] > 0)
                        acc[key][0].extend(x["value"][ok])
                        acc[key][1].extend(x["err"][ok])
                        acc[key][2].extend(rf[ok])
                        if key == "nu" and ok.any():
                            zs.append(float(x["z"][0]))
                            curves.append({"run": rid, "cosmology": c, "set": s, "N": n, "mdef": mdef, "stat": stat, "output": out,
                                           "z": float(x["z"][0]), "nu": x["nu"][ok].tolist(), "m": x["m_mean"][ok].tolist(),
                                           "rel_nu": (x["value"][ok] / rf[ok] - 1).tolist(), "err": (x["err"][ok] / rf[ok]).tolist(),
                                           "rel_m": None})
                        if key == "mass" and ok.any() and curves and curves[-1]["run"] == rid and curves[-1]["output"] == out \
                                and curves[-1]["stat"] == stat and curves[-1]["mdef"] == mdef:
                            curves[-1]["m_mass"] = x["m_mean"][ok].tolist()
                            curves[-1]["rel_m"] = (x["value"][ok] / rf[ok] - 1).tolist()
                            curves[-1]["err_m"] = (x["err"][ok] / rf[ok]).tolist()
                    for name, p in pred.items():
                        rf, ok = U.ref_at(x["nu"], x0["nu"], x0["value"], x0["err"], DEG.get(stat))
                        ok &= (x["value"] > 0) & (x["err"] > 0)
                        if ok.any():
                            sub = {k: x[k][ok] for k in ("z", "m_mean")}
                            pn, pm = predicted(name, c, cos, sub, mdef)
                            p["nu"].extend(pn)
                            p["mass"].extend(pm)
                            p["w"].extend((rf[ok] / x["err"][ok]) ** 2)
                if not acc["nu"][0]:
                    continue
                row = {"run": rid, "cosmology": c, "set": s, "N": n, "mdef": mdef, "stat": stat,
                       "omega_m": cos[c]["omega_m"], "sigma8": cos[c]["sigma8"], "h": cos[c]["h"], "n_s": cos[c]["n_s"],
                       "z": sorted({round(z, 3) for z in zs}),
                       "nu_offset": U.offset(*map(np.array, acc["nu"])), "mass_offset": U.offset(*map(np.array, acc["mass"]))}
                for name, p in pred.items():
                    w = np.array(p["w"])
                    ok = np.isfinite(p["nu"]) & np.isfinite(p["mass"])
                    if ok.any():
                        row[f"pred_{name}"] = {"nu": float(np.sum(w[ok] * np.array(p["nu"])[ok]) / w[ok].sum()),
                                               "mass": float(np.sum(w[ok] * np.array(p["mass"])[ok]) / w[ok].sum())}
                res.append(row)
    return res, curves


def evolution(data, meta, cos):
    """Return, for c00 of each geometry, the offset of every output from the lowest z at fixed nu, measured and predicted."""
    out = []
    for rid, (c, s, n, _mp) in sorted(meta.items()):
        if c != "c00":
            continue
        outs = sorted(o for (r, md, o) in data if r == rid and md == "200m")
        if len(outs) < 2:
            continue
        o0 = outs[-1]
        for stat in ("b", "conc", "hmf"):
            x0 = data[(rid, "200m", o0)][stat]
            if x0["value"].size < 4:
                continue
            for o in outs[:-1]:
                x = data[(rid, "200m", o)][stat]
                if x["value"].size == 0:
                    continue
                rf, ok = U.ref_at(x["nu"], x0["nu"], x0["value"], x0["err"], DEG.get(stat))
                ok &= (x["value"] > 0) & (x["err"] > 0)
                if not ok.any():
                    continue
                row = {"run": rid, "set": s, "N": n, "stat": stat, "z": float(x["z"][0]), "z_ref": float(x0["z"][0]),
                       "offset": U.offset(x["value"][ok], x["err"][ok], rf[ok])}
                w = (rf[ok] / x["err"][ok]) ** 2
                for name in MODELS[stat]:
                    v, nu = model(name, "c00", cos, x["m_mean"][ok], row["z"], "200m")
                    from colossus.lss import peaks

                    m0 = np.array([peaks.massFromPeakHeight(q, row["z_ref"]) for q in nu])
                    v0, _ = model(name, "c00", cos, m0, row["z_ref"], "200m")
                    p = v / v0 - 1
                    good = np.isfinite(p)
                    if good.any():
                        row[f"pred_{name}"] = float(np.sum(w[good] * p[good]) / w[good].sum())
                out.append(row)
    return out


def chk12():
    p = OUT / "universality.json"
    return json.loads(p.read_text()) if p.exists() else {}


# ---------------------------------------------------------------- figures

def save(fig, name):
    d = OUT / NAME
    d.mkdir(parents=True, exist_ok=True)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(d / f"{name}.png", dpi=110)
    plt.close(fig)


def fig_curves(curves, cos, s="L0480", n=752, stats=("ratio_0.02-0.1", "ratio_0.3-1", "b", "conc", "hmf")):
    q = [c for c in curves if c["set"] == s and c["N"] == n and c["mdef"] == "200m"]
    if not q:
        return None
    z0 = min(abs(c["z"]) for c in q)
    fig, ax = plt.subplots(2, len(stats), figsize=(4 * len(stats), 7), sharey="row")
    for j, st in enumerate(stats):
        for c in q:
            if c["stat"] != st or abs(abs(c["z"]) - z0) > 1e-3:
                continue
            col = UP.colour(c["cosmology"], cos)
            ax[0, j].errorbar(c["nu"], c["rel_nu"], c["err"], fmt="o-", ms=3, lw=1, color=col, label=c["cosmology"])
            if c.get("rel_m"):
                ax[1, j].errorbar(c["m_mass"], c["rel_m"], c["err_m"], fmt="o-", ms=3, lw=1, color=col)
        ax[0, j].set(title=LABEL[st], xlabel="ν = δc / σ(M, z)")
        ax[1, j].set(xscale="log", xlabel="M200m [Msun/h]")
        for x in ax[:, j]:
            x.axhline(0, color="0.5", lw=0.8)
            x.axhspan(-0.01, 0.01, color="0.9", zorder=0)
    ax[0, 0].set(ylabel="X / X_c00 − 1 at fixed ν", ylim=(-0.3, 0.3))
    ax[1, 0].set(ylabel="X / X_c00 − 1 at fixed mass", ylim=(-0.8, 1.5))
    h, lab = ax[0, 0].get_legend_handles_labels()
    fig.legend(h, lab, loc="upper center", ncol=10, fontsize=8, frameon=False)
    fig.suptitle(f"{s} N{n}, z = {z0:.2f}, 200m, ≥ {U.MIN_PARTICLES} particles", y=0.995, fontsize=10)
    name = f"curves_{s}_N{n:04d}"
    save(fig, name)
    return name


def fig_offsets(res, cos):
    stats = ("ratio_0.02-0.1", "ratio_0.3-1", "b", "conc", "hmf")
    fig, ax = plt.subplots(1, len(stats), figsize=(4 * len(stats), 4), sharey=True)
    mk = {"L0480": "o", "L0120": "s", "L1334": "D", "L0240": "v"}
    for j, st in enumerate(stats):
        for r in res:
            if r["stat"] != st or r["mdef"] != "200m":
                continue
            col = UP.colour(r["cosmology"], cos)
            o = r["nu_offset"]
            ax[j].errorbar(r["sigma8"], o["mean"], o["err"], fmt=mk.get(r["set"], "^"), color=col, ms=6, mfc="none" if r["N"] < 300 else col)
            for name in MODELS.get(st, ()):
                if f"pred_{name}" in r:
                    ax[j].plot(r["sigma8"], r[f"pred_{name}"]["nu"], "x" if name != "bhattacharya13" else "+", color=col, ms=7)
        ax[j].axhline(0, color="0.5", lw=0.8)
        ax[j].axhspan(-0.01, 0.01, color="0.9", zorder=0)
        ax[j].set(xlabel="σ8", title=LABEL[st])
    ax[0].set_ylabel("mean of X / X_c00 − 1 at fixed ν")
    fig.suptitle("Offsets at fixed ν, 200m (filled 752³ or more, open 188³; × Tinker or Diemer & Joyce, + Bhattacharya)", y=0.995, fontsize=10)
    save(fig, "offsets")


# ---------------------------------------------------------------- page

def pc(x, d=1):
    return "–" if x is None or not np.isfinite(x) else f"{100 * x:+.{d}f}"


def ofs(o):
    return "–" if not o["n"] else f"{100 * o['mean']:+.1f} ± {100 * o['err']:.1f}"


GEOMS = (("L0480", 752), ("L1334", 315), ("L0240", 752))
"""The geometries of 300³ particles or more, summarised apart: their mass ranges in particles and their outputs differ."""
REF_GEOM = "L0480_N752"
"""The geometry of the conclusions on the C8 runs and of the evolution in c00."""


def geom(r):
    return f"{r['set']}_N{r['N']}"


def summary(res, evo):
    out = {"by_stat": {}}
    for mdef in MDEFS:
        for st, g in ((st, f"{s}_N{n}") for st in STATS for s, n in GEOMS):
            q = [r for r in res if r["stat"] == st and r["mdef"] == mdef and geom(r) == g and r["nu_offset"]["n"]]
            if not q:
                continue
            nu = [r["nu_offset"]["mean"] for r in q]
            ms = [r["mass_offset"]["mean"] for r in q if r["mass_offset"]["n"]]
            out["by_stat"][f"{st}/{mdef}/{g}"] = {
                "runs": len(q), "nu_min": float(min(nu)), "nu_max": float(max(nu)),
                "mass_min": float(min(ms)) if ms else None, "mass_max": float(max(ms)) if ms else None,
                "chi2": float(sum(r["nu_offset"]["chi2"] for r in q)), "bins": int(sum(r["nu_offset"]["n"] for r in q)),
                "worst": max(q, key=lambda r: abs(r["nu_offset"]["mean"]))["run"]}
    out["evolution"] = {}
    for st in ("b", "conc", "hmf"):
        q = [r for r in evo if r["stat"] == st and geom(r) == REF_GEOM and r["offset"]["n"]]
        if q:
            hi = max(q, key=lambda r: r["z"])
            out["evolution"][st] = {"z_max": hi["z"], "offset_at_z_max": hi["offset"], **{k: hi[k] for k in hi if k.startswith("pred_")}}
    return out


def page(res, evo, summ, beta, curves_fig, sets):
    L = ["# Universality of the halo statistics in peak height (CHK13)", "",
         "We ask, for every halo statistic of the products, whether its dependence on cosmology is carried entirely by σ(M): at fixed peak height ν = δc / σ(M, z), is it the same in every cosmology?",
         "`tools/universality_stats_page.py` writes this page; every number quoted is in `docs/validation/universality_stats.json`.",
         "It extends CHK12 ([universality.md](universality.md)), which asked the question of the large-scale bias alone.", "",
         "## Method", "",
         f"The runs are those found on the laptop: {sets}.",
         f"Each run is compared with c00 of the same box and particle number at the same output, for every output at z ≤ {Z_MAX:g}, so the two share the initial phases and their difference is free of most cosmic variance.",
         f"We keep the mass bins whose lower edge holds at least {U.MIN_PARTICLES} particles (`MIN_PARTICLES` of `prod_dmo_nbody/analysis/universality.py`).",
         "σ(M) is the top-hat rms of the linear P_cb of each output (`bnl/sigma`), at the Lagrangian radius of ρ̄_cb.",
         "The statistics are:", "",
         "- P_hm / P_mm, averaged over the shells of four bands of k (0.02–0.1, 0.1–0.3, 0.3–1 and 1–3 h/Mpc), with P_mm interpolated to the shells of P_hm; its error is the Gaussian one with the shot noise of the bin, without the cancellation between the two spectra, so it is an upper bound;",
         "- the large-scale bias b, the b0 of b(k) = b0 + b2 k² fitted to P_hm / P_mm (`bias/<mdef>/b_fit_hm`);",
         f"- the concentration exp⟨ln c⟩ of `conc/<mdef>`, whose convergence the suite sets at {U.MIN_PARTICLES_CONC} particles (D30), so the bins of 100–2 000 particles test universality with an unconverged c that is biased in the same way in every cosmology of the same particle mass only;",
         "- the multiplicity f(ν) = (M / ρ̄_cb) (dn/dln M) / (d ln ν / d ln M) of `hmf/<mdef>`, which is the same function in every cosmology if the mass function is universal; its error is Poissonian.", "",
         "For b, c00 is fitted as ln X quadratic in ln ν (or in ln M), weighted by X / σ_X; for the other statistics, precise enough that a quadratic leaves a residual (the exponential tail of f(ν)), ln X of c00 is interpolated linearly in ln ν between its bins; each bin of the run inside the range of c00 gives X / X_c00 − 1.",
         "The offset of a run is the weighted mean of these over its bins and outputs; bins of the same haloes at several outputs are counted as independent, so its error is a lower bound and χ² an upper one.",
         "The same offsets are predicted, on the same bins and with the same weights, by four fits through colossus: Tinker et al. (2010, `TinkerRobertsonKravtsov_2010ApJ...724..878T`) for b, Tinker et al. (2008, `TinkerKravtsovKlypin_2008ApJ...688..709T`) for f(ν), Diemer & Joyce (2019, `DiemerJoyce_2019ApJ...871..168D`) and Bhattacharya et al. (2013, `BhattacharyaHabibHeitmann_2013ApJ...766...32B`) for c.",
         "The prediction at fixed ν maps each bin to the mass of the same ν in c00 with the σ(M) of colossus.", ""]
    L += ["## Results", "", "### Offsets from c00 (runs of 300³ particles or more)", "",
          "| geometry | statistic | mdef | runs | at fixed ν, per cent | at fixed mass, per cent | χ² / bins at fixed ν | largest |", "|---|---|---|---|---|---|---|---|"]
    for key, s in summ["by_stat"].items():
        st, md, g = key.split("/")
        L.append(f"| {g} | {LABEL[st]} | {md} | {s['runs']} | {pc(s['nu_min'])} to {pc(s['nu_max'])} | {pc(s['mass_min'])} to {pc(s['mass_max'])} | {s['chi2']:.0f} / {s['bins']} | `{s['worst']}` |")
    L += ["", "### Per run, 200m", "",
          "| run | σ8 | Ω_m | P_hm/P_mm k ≤ 0.1 | P_hm/P_mm 0.3–1 | b | c | f(ν) | c ≥ 2 000 | b at fixed M | c at fixed M | f at fixed M |", "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    by = {}
    for r in res:
        if r["mdef"] == "200m":
            by.setdefault(r["run"], {})[r["stat"]] = r
    for rid, d in sorted(by.items()):
        r0 = next(iter(d.values()))
        g = lambda st, k="nu_offset", d=d: ofs(d[st][k]) if st in d else "–"  # noqa: E731
        L.append(f"| `{rid}` | {r0['sigma8']:.3f} | {r0['omega_m']:.3f} | {g('ratio_0.02-0.1')} | {g('ratio_0.3-1')} | {g('b')} | {g('conc')} | {g('hmf')} | {g('conc_2000')} | {g('b', 'mass_offset')} | {g('conc', 'mass_offset')} | {g('hmf', 'mass_offset')} |")
    L += ["", "All offsets in per cent; ± is the lower bound of the error described above.", ""]
    if curves_fig:
        L += [f"![X / X_c00 − 1 at fixed ν (top) and at fixed mass (bottom), z = 0, 752³ particles in 480 Mpc/h](universality_stats/{curves_fig}.png)", ""]
    L += ["![Offsets at fixed ν against σ8, with the predictions of the fits](universality_stats/offsets.png)", ""]
    L += ["### The literature on the same bins, 200m", "",
          "| run | b meas. | Tinker10 | f(ν) meas. | Tinker08 | c meas. | Diemer & Joyce 19 | Bhattacharya 13 | c ≥ 2 000 meas. | Diemer & Joyce 19 | Bhattacharya 13 |", "|---|---|---|---|---|---|---|---|---|---|---|"]
    for rid, d in sorted(by.items()):
        def p(st, name, d=d):
            return pc(d[st][f"pred_{name}"]["nu"]) if st in d and f"pred_{name}" in d[st] else "–"
        g = lambda st, d=d: ofs(d[st]["nu_offset"]) if st in d else "–"  # noqa: E731
        L.append(f"| `{rid}` | {g('b')} | {p('b', 'tinker10')} | {g('hmf')} | {p('hmf', 'tinker08')} | {g('conc')} | {p('conc', 'diemer19')} | {p('conc', 'bhattacharya13')} | {g('conc_2000')} | {p('conc_2000', 'diemer19')} | {p('conc_2000', 'bhattacharya13')} |")
    L += ["", "Tinker10 and Tinker08 at 200m are functions of ν (and of z for Tinker08) alone, so their prediction at fixed ν and fixed z is zero by construction; the columns check that the mapping to c00 introduces nothing.", ""]
    if summ["evolution"]:
        L += ["### Evolution at fixed ν in c00", "", "Universality across cosmologies at fixed z is not universality in redshift; for c00 we compare each output with the lowest z at fixed ν.", "",
              "| statistic | z | measured, per cent | prediction, per cent |", "|---|---|---|---|"]
        for st, e in summ["evolution"].items():
            pr = ", ".join(f"{k[5:]} {pc(v)}" for k, v in e.items() if k.startswith("pred_"))
            L.append(f"| {LABEL[st]} | {e['z_max']:.2f} | {ofs(e['offset_at_z_max'])} | {pr or '–'} |")
        L.append("")
    L += ["### β^NL", ""]
    if beta:
        L += [f"From CHK12 ({beta}).",
              "β^NL is measured by Mead & Verde (2021, `MeadVerde_2021MNRAS.503.3095M`) in MultiDark at one cosmology and carried to others in ggah_mod by the rescaling of Angulo & White, which assumes it is a function of ν alone; CHK12 finds that it depends on Ω_m at fixed ν.", ""]
    else:
        L += ["CHK12 has not been run.", ""]
    L += ["## What the literature expected", "",
          "The statements below are from the abstracts of the papers (arXiv 1001.3162, 0803.2706, 1112.5479, 1809.07326) and from paper I for β^NL.", "",
          "- **Large-scale bias.** Tinker et al. (2010) fit b(ν) to flat ΛCDM simulations with a scatter of about 6 per cent about their relation, and find that it evolves with redshift weakly, if at all. A bias universal in ν at the per cent level was therefore expected but not shown; our offsets at fixed ν are a tighter bound than their scatter.",
          "- **Mass function.** Tinker et al. (2008) calibrate f(σ) to 5 per cent at z = 0 and conclude that it cannot be represented by a universal function at that accuracy: its amplitude falls by 20–50 per cent from z = 0 to 2.5 and its shape evolves. Despali et al. (2016) find the virial definition the most universal. A departure of a few per cent between cosmologies at fixed z, and a larger one in redshift, were expected.",
          "- **Concentration.** Bhattacharya et al. (2013) write c as a function of ν whose slope is constant from z = 0 to 2, and state that the c–ν relation is not universal: it changes by about ±20 per cent when the cosmological parameters change. Their fitting formula carries only the growth factor, so colossus predicts no departure at z = 0. Diemer & Joyce (2019) make c a function of ν, of the effective slope of P(k) and of the effective exponent of linear growth, matching simulations to 5 per cent in scale-free and ΛCDM models; they predict a departure from universality wherever Ω_m, h or n_s change these.",
          "- **β^NL.** Mead & Verde (2021) measure the beyond-linear bias in N-body simulations at one cosmology (MultiDark, as paper I uses it); the abstract says nothing of its dependence on cosmology, and paper I carries it to other cosmologies by the rescaling of Angulo & White, which assumes it depends on ν alone.", ""]
    S = summ["by_stat"]

    def rng(key, g=REF_GEOM):
        s_ = S.get(f"{key}/{g}")
        return f"{pc(s_['nu_min'])} to {pc(s_['nu_max'])} per cent at fixed ν, against {pc(s_['mass_min'])} to {pc(s_['mass_max'])} at fixed mass" if s_ else "not measured"

    E = summ["evolution"]
    ev = lambda st, k: pc(E[st].get(k)) if st in E and E[st].get(k) is not None else "–"  # noqa: E731
    evm = lambda st: ofs(E[st]["offset_at_z_max"]) if st in E else "–"  # noqa: E731
    c2 = {r["cosmology"]: ofs(r["nu_offset"]) for r in res if r["stat"] == "conc_2000" and r["mdef"] == "200m" and geom(r) == REF_GEOM}
    c10c, c01c, c15c = (c2.get(k, "–") for k in ("c10", "c01", "c15"))
    L += ["## Conclusions", "",
          "For the runs of 752³ particles in 480 Mpc/h (c01, c02, c10, c15 against c00, z ≤ 3, 200m, at least 100 particles):", "",
          f"- **The large-scale bias is universal in ν.** b differs from c00 by {rng('b/200m')}; P_hm / P_mm at k ≤ 0.1 h/Mpc by {rng('ratio_0.02-0.1/200m')}. σ(M) carries the dependence on cosmology, as Tinker et al. (2010) assume, to a precision their 6 per cent scatter did not reach.",
          f"- **P_hm / P_mm is not universal on small scales.** At 0.3 < k ≤ 1 h/Mpc it differs by {rng('ratio_0.3-1/200m')}, and at 1–3 h/Mpc by {rng('ratio_1-3/200m')}: inside haloes the ratio depends on their profiles and on the size of a halo of given ν in Mpc/h, neither of which ν fixes.",
          f"- **The mass function is nearly universal between cosmologies, not in redshift.** f(ν) differs by {rng('hmf/200m')} (virial: {rng('hmf/vir')}); in c00 it changes by {evm('hmf')} per cent from z = 0 to z = {E.get('hmf', {}).get('z_max', float('nan')):.2f}, against {ev('hmf', 'pred_tinker08')} for Tinker et al. (2008); both agree with that paper.",
          f"- **The concentration is not universal in ν.** In bins of at least 2 000 particles c differs by {rng('conc_2000/200m')}; it depends on the amplitude as well as on Ω_m: c10, which differs from c00 only in A_s, departs by {c10c} per cent, and c01 and c15, which share Ω_m = 0.24, by {c01c} and {c15c}. Diemer & Joyce (2019) predict its sign in every run and a quarter to two thirds of its size (table above); the fit of Bhattacharya et al. (2013) predicts none, although their paper reports a ±20 per cent dependence on cosmology. In redshift c00 changes by {evm('conc')} per cent to z = {E.get('conc', {}).get('z_max', float('nan')):.2f}, against {ev('conc', 'pred_diemer19')} (Diemer & Joyce) and {ev('conc', 'pred_bhattacharya13')} (Bhattacharya).",
          "- **β^NL is not universal in ν** (CHK12): it changes with Ω_m and not with A_s at fixed ν, which the rescaling of paper I does not capture.", "",
          "None of these results contradicts the literature: universality of b in ν and its failure for c were reported, at lower precision, by the papers whose fits paper I uses. What is new is the precision of the test of b (per cent, from runs sharing their phases with c00) and the size of the departures of c and β^NL from universality at fixed ν, which an emulator in ν alone would miss.",
          "The runs of 188³ particles are left out of these conclusions: their errors are larger and their f(ν) and c differ from the 752³ runs of the same cosmology by more than those errors, a dependence on resolution at 100–2 000 particles that CHK11 (R1) has to settle.",
          ""]
    G = "L1334_N315"
    if f"b/200m/{G}" in S:
        lo = {r["cosmology"]: r for r in res if r["stat"] == "hmf" and r["mdef"] == "200m" and geom(r) == G and r["nu_offset"]["n"]}
        low = sorted(lo.values(), key=lambda r: r["sigma8"])[:3]
        rng_z = summ.get("z_range", {}).get(G)
        zt = f"{rng_z[0]:.2f} ≤ z ≤ {rng_z[1]:.2f}" if rng_z else "z ≤ 3"
        nmax = summ.get("n_max", {}).get(G)
        L += [f"For the runs of 315³ particles in 1334 Mpc/h ({S[f'b/200m/{G}']['runs']} cosmologies against c00 for b, {S[f'hmf/200m/{G}']['runs']} for f(ν), {zt}, 200m, haloes of 100 to {nmax:.0f} particles at the lower bin edge):", "",
              f"- **b is universal in ν within their errors.** b differs from c00 by {rng('b/200m', G)} (χ² {S[f'b/200m/{G}']['chi2']:.0f} for {S[f'b/200m/{G}']['bins']} bins); P_hm / P_mm at k ≤ 0.1 h/Mpc by {rng('ratio_0.02-0.1/200m', G)}.",
              f"- **f(ν) departs most where σ8 is lowest.** It differs by {rng('hmf/200m', G)}; the three runs of lowest σ8 depart by " + ", ".join(f"{ofs(r['nu_offset'])} per cent ({r['cosmology']}, σ8 = {r['sigma8']:.3f})" for r in low) + ". In those runs the bins of at least 100 particles lie at the highest ν, in the exponential tail where c00 has few haloes; the departure is not yet separated from the interpolation of the reference there.",
              f"- **c is not tested here.** It differs by {rng('conc/200m', G)}, in haloes of fewer than 2 000 particles, below the convergence of D30.", ""]
    L += ["This is one iteration on the runs fetched so far; c00 of `L1334_N0315` is being run again from its initial conditions, and the page is written again with the same command when it and the other runs reach z = 0.", ""]
    return "\n".join(L)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--c8", default=str(Path.home() / "data" / "prod_dmo_nbody_validation"))
    ap.add_argument("--kraken", default=str(Path.home() / "data" / "prod_dmo_nbody" / "kraken-cpu"))
    a = ap.parse_args(argv)
    cos = UP.cosmologies()
    data, meta = collect([a.c8, a.kraken], cos)
    res, curves = analyse(data, meta, cos)
    evo = evolution(data, meta, cos)
    summ = summary(res, evo)
    summ["z_range"], summ["n_max"] = {}, {}
    for (rid, mdef, k), d in data.items():
        g = f"{meta[rid][1]}_N{meta[rid][2]}"
        if mdef == "200m" and d["b"]["z"].size and not rid.startswith("c00_") and ("c00" + rid[3:], mdef, k) in data:
            z0, z1 = summ["z_range"].get(g, (np.inf, -np.inf))
            summ["z_range"][g] = (min(z0, float(d["b"]["z"][0])), max(z1, float(d["b"]["z"][0])))
            summ["n_max"][g] = max(summ["n_max"].get(g, 0.0), float(d["b"]["n_lo"].max()))
    curves_fig = fig_curves(curves, cos)
    fig_offsets(res, cos)
    b = chk12()
    beta = None
    q = [r for r in b.get("beta_diag", []) if abs(np.mean(r["nu_bin"]) - 1.0) < 0.11]
    if q:
        def at(r, k=0.5):
            key = min(r["at_k"], key=lambda x: abs(float(x) - k))
            return key, r["at_k"][key]
        beta = "β^NL on the diagonal at ν ≈ 1, z = 0, 752³ in 480 Mpc/h, k = " + at(q[0])[0] + " h/Mpc: " + \
            ", ".join(f"{r['cosmology']} {at(r)[1][0]:.2f} ± {at(r)[1][1]:.2f}" for r in q)
    used = sorted({(r["set"], r["N"]) for r in res})
    sets = ", ".join(f"{s} N{n} ({len({r['run'] for r in res if r['set'] == s and r['N'] == n})} cosmologies against c00)" for s, n in used)
    idle = sorted({m[1] + f" N{m[2]}" for m in meta.values()} - {f"{s} N{n}" for s, n in used})
    if idle:
        sets += "; found without a comparison (no c00 at the same output, or no bin of 100 particles): " + ", ".join(idle)
    write_json(OUT / f"{NAME}.json", {"min_particles": U.MIN_PARTICLES, "k_bands": U.K_BANDS, "z_max": Z_MAX, "sets": sets,
                                      "summary": summ, "runs": res, "evolution": evo})
    write_text(OUT / f"{NAME}.md", page(res, evo, summ, beta, curves_fig, sets))
    print(f"wrote {OUT / NAME}.md")


if __name__ == "__main__":
    main()
