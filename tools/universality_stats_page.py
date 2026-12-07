# ruff: noqa: E501
"""Write docs/validation/universality_stats.{md,json} and its figures (CHK13): are the halo statistics universal in nu?

    python tools/universality_stats_page.py [--c8 ~/data/prod_dmo_nbody_validation] [--kraken $PDN_DATA/kraken-cpu]

For every run other than c00 and every output with z <= 3, compares with c00 of the same geometry at the same
output, in the bins whose lower edge holds at least 100 particles: P_hm / P_mm in four bands of k, the large-scale
bias b (``bias/<mdef>`` fit_hm), the concentration exp<ln c>, its scatter, the multiplicity f(nu) of the mass
function, (P_hh - V/N) / P_mm, and, in bins of M_200m, the quadratic, tidal and secondary bias, the medians of the
halo properties, the subhaloes per host and the alignments; the matter boost P_mm / P_lin is compared at fixed k.
Each comparison is made at fixed nu = delta_c / sigma(M, z) and at fixed mass (ln v quadratic in ln x for c00).
The offsets of the runs of one geometry are then regressed on the five cosmological parameters of the suite.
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
Z_MAX = 5.5
MDEFS = ("200m", "vir", "200c", "500c")
BANDS = {f"ratio_{lo:g}-{hi:g}": (lo, hi) for lo, hi in U.K_BANDS}
HH = {f"hh_{lo:g}-{hi:g}": (lo, hi) for lo, hi in U.HH_BANDS}
PROP = {"c200m": "c", "spin_bullock": "λ'", "xoff_rvir": "X_off/R_vir", "c_to_a": "c/a", "t_u": "T/|U|"}
HALO = ("b2", "bs2", *(f"dbias_{p}" for p in PROP), *(f"med_{p}" for p in PROP), "nsub", "b_k", "b_to_a", "c_to_a")
"""Statistics of ``halostats/*``, ``subhalos`` and ``alignments``: bins of M_200m only."""
DIFF = {"b2", "bs2", "b_k", *(f"dbias_{p}" for p in PROP)}
"""Statistics that change sign: compared with c00 by their difference, not their ratio."""
NOERR = {"b_to_a", "c_to_a", *(f"med_{p}" for p in PROP)}
"""Medians stored without an error: the bins are weighted equally and the error is their scatter."""
STATS = (*BANDS, "b", "conc", "conc_2000", "hmf", *HH, "scat", "scat_2000", *HALO)
LABEL = {**{k: f"P_hm/P_mm, {lo:g} < k ≤ {hi:g} h/Mpc" for k, (lo, hi) in BANDS.items()},
         "b": "b (fit_hm)", "conc": "c = exp⟨ln c⟩", "conc_2000": "c, ≥ 2 000 particles", "hmf": "f(ν) of dn/dM",
         **{k: f"(P_hh − V/N)/P_mm, {lo:g} < k ≤ {hi:g} h/Mpc" for k, (lo, hi) in HH.items()},
         "scat": "σ(ln c)", "scat_2000": "σ(ln c), ≥ 2 000 particles", "b2": "b2 (R = 5 Mpc/h)", "bs2": "b_s² (R = 5 Mpc/h)",
         **{f"dbias_{p}": f"Δb of the quartiles of {v}" for p, v in PROP.items()},
         **{f"med_{p}": f"median {v}" for p, v in PROP.items()},
         "nsub": "subhaloes per host, μ ≥ 0.01", "b_k": "alignment b_K (R = 5 Mpc/h)", "b_to_a": "median b/a (≥ 500 particles)",
         "c_to_a": "median c/a (≥ 500 particles)"}
BOOST = {f"boost_{lo:g}-{hi:g}": (lo, hi) for lo, hi in U.K_BANDS[:3]}
Z_BINS = ((0.0, 0.25), (0.25, 0.75), (0.75, 1.5), (1.5, 3.0), (3.0, 5.5))
NU_BINS = ((0.0, 1.0), (1.0, 1.5), (1.5, 2.0), (2.0, 3.0), (3.0, 9.0))
PARAMS = (("omega_m", "Ω_m"), ("omega_b", "Ω_b"), ("h", "h"), ("n_s", "n_s"), ("ln10A_s", "ln A_s"))
"""The five parameters the suite varies; an offset is regressed on their differences from c00 over their range."""
MIN_RUNS = 8
"""Fewest runs of one geometry for the regression on the five parameters."""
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
    out.update({f"hh_{lo:g}-{hi:g}": r for (lo, hi), r in U.hh_rows(f, mp, omega_cb, mdef).items()})
    out["scat"] = U.scatter_rows(f, mp, omega_cb, mdef)
    out["scat_2000"] = {k: v[out["scat"]["converged"]] for k, v in out["scat"].items()}
    if mdef == "200m":
        out.update(U.halostat_rows(f, mp, omega_cb))
    return out


def collect(dirs, cos):
    """Return {(run, mdef, output): {stat: rows}} and {run: (cosmology, set, N, particle mass)}."""
    data, meta, boost = {}, {}, {}
    for rid, c, box, n, prod in UP.runs(dirs):
        om = cos[c]["omega_m"]
        omega_cb = om - cos[c]["m_nu_eV"] / (93.14 * cos[c]["h"] ** 2)
        mp = cosmology.particle_mass(box, n, om)
        meta[rid] = (c, f"L{box:04d}", n, mp)
        for f in sorted(prod.glob("out_*.h5")):
            try:
                b = U.boost_rows(f)
            except (KeyError, OSError):
                b = {}
            if b and next(iter(b.values()))[0] <= Z_MAX:
                boost[(rid, int(f.stem[4:]))] = b
            for mdef in MDEFS:
                try:
                    d = read_output(f, mp, omega_cb, mdef)
                except (KeyError, OSError):
                    continue  # an output without these groups, or a file still being copied
                z = d["b"]["z"][0] if d["b"]["z"].size else d["hmf"]["z"][0] if d["hmf"]["z"].size else None
                if z is not None and z <= Z_MAX:
                    data[(rid, mdef, int(f.stem[4:]))] = d
    return data, meta, boost


def deviations(stat, x, x0, key):
    """Return (d, e, ok, ref): the deviation of `x` from c00 (`x0`) per bin, its error, the bins kept, the reference.

    The deviation is X / X_c00 - 1, or X - X_c00 for the statistics of ``DIFF``; `key` is ``nu`` or ``mass``.
    """
    xx, xr = (x["nu"], x0["nu"]) if key == "nu" else (x["m_mean"], x0["m_mean"])
    if stat in DIFF:
        rf, ok = U.ref_linear(xx, xr, x0["value"])
        d, e = x["value"] - rf, x["err"]
        ok &= np.isfinite(x["value"])
    else:
        rf, ok = U.ref_at(xx, xr, x0["value"], np.abs(x0["value"]) if stat in NOERR else x0["err"], DEG.get(stat))
        with np.errstate(invalid="ignore", divide="ignore"):
            d, e = x["value"] / rf - 1.0, x["err"] / rf
        ok &= x["value"] > 0
    if stat not in NOERR:
        ok &= e > 0
    return d, e, ok, rf


def split(d, e, x, bins):
    """Return {"lo-hi": offset} of the deviations whose `x` falls in each of `bins`."""
    d, e, x = (np.asarray(a, float) for a in (d, e, x))
    out = {}
    for lo, hi in bins:
        s = (x >= lo) & (x < hi)
        if s.any():
            out[f"{lo:g}-{hi:g}"] = U.difference(d[s], e[s], 0.0)
    return out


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


SKIPPED = set()
"""(run, output, z, z of c00) of the outputs left out because their redshift differs from that of c00 by more than 0.001."""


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
                if stat in HALO and mdef != "200m":
                    continue
                acc = {"nu": ([], [], [], []), "mass": ([], [], [], [])}
                pred = {m: {"nu": [], "mass": [], "w": []} for m in MODELS.get(stat, ()) if mdef in MODEL_MDEF[m]}
                zs = []
                for (r, md, out), d in data.items():
                    if r != rid or md != mdef or (ref, mdef, out) not in data:
                        continue
                    x, x0 = d.get(stat), data[(ref, mdef, out)].get(stat)
                    if x is None or x0 is None or x["value"].size == 0 or x0["value"].size < (3 if stat in DIFF else 4):
                        continue
                    if abs(x["z"][0] - x0["z"][0]) > 1e-3:
                        SKIPPED.add((rid, out, round(float(x["z"][0]), 3), round(float(x0["z"][0]), 3)))
                        continue  # an output GADGET-4 wrote at another step than c00's
                    for key in ("nu", "mass"):
                        dv, ev, ok, rf = deviations(stat, x, x0, key)
                        acc[key][0].extend(dv[ok])
                        acc[key][1].extend(ev[ok])
                        acc[key][2].extend(x["z"][ok])
                        acc[key][3].extend(x["nu"][ok])
                        if key == "nu" and ok.any():
                            zs.append(float(x["z"][0]))
                            curves.append({"run": rid, "cosmology": c, "set": s, "N": n, "mdef": mdef, "stat": stat, "output": out,
                                           "z": float(x["z"][0]), "nu": x["nu"][ok].tolist(), "m": x["m_mean"][ok].tolist(),
                                           "rel_nu": dv[ok].tolist(), "err": np.nan_to_num(ev[ok]).tolist(),
                                           "rel_m": None})
                        if key == "mass" and ok.any() and curves and curves[-1]["run"] == rid and curves[-1]["output"] == out \
                                and curves[-1]["stat"] == stat and curves[-1]["mdef"] == mdef:
                            curves[-1]["m_mass"] = x["m_mean"][ok].tolist()
                            curves[-1]["rel_m"] = dv[ok].tolist()
                            curves[-1]["err_m"] = np.nan_to_num(ev[ok]).tolist()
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
                       "omega_b": cos[c]["omega_b"], "ln10A_s": cos[c]["ln10A_s"], "kind": "difference" if stat in DIFF else "ratio",
                       "z": sorted({round(z, 3) for z in zs}),
                       "nu_offset": U.difference(acc["nu"][0], acc["nu"][1], 0.0),
                       "mass_offset": U.difference(acc["mass"][0], acc["mass"][1], 0.0),
                       "by_z": split(acc["nu"][0], acc["nu"][1], acc["nu"][2], Z_BINS),
                       "by_nu": split(acc["nu"][0], acc["nu"][1], acc["nu"][3], NU_BINS)}
                for name, p in pred.items():
                    w = np.array(p["w"])
                    ok = np.isfinite(p["nu"]) & np.isfinite(p["mass"])
                    if ok.any():
                        row[f"pred_{name}"] = {"nu": float(np.sum(w[ok] * np.array(p["nu"])[ok]) / w[ok].sum()),
                                               "mass": float(np.sum(w[ok] * np.array(p["mass"])[ok]) / w[ok].sum())}
                res.append(row)
    return res, curves


def analyse_boost(boost, meta, cos):
    """Return, per run and band of k, the offset of P_mm / P_lin from c00 at the same output and k."""
    res = []
    for rid in sorted(meta):
        c, s, n, _mp = meta[rid]
        ref = next((r for r, m in meta.items() if m[0] == "c00" and m[1] == s and m[2] == n), None)
        if c == "c00" or ref is None:
            continue
        for name, band in BOOST.items():
            d, z = [], []
            for (r, out), b in boost.items():
                b0 = boost.get((ref, out), {})
                if r == rid and band in b and band in b0 and abs(b[band][0] - b0[band][0]) < 1e-3:
                    d.append(b[band][1] / b0[band][1] - 1.0)
                    z.append(b[band][0])
            if d:
                e = np.full(len(d), np.nan)
                res.append({"run": rid, "cosmology": c, "set": s, "N": n, "mdef": "matter", "stat": name, "kind": "ratio",
                            "sigma8": cos[c]["sigma8"], "omega_m": cos[c]["omega_m"],
                            "nu_offset": U.difference(d, e, 0.0), "by_z": split(d, e, z, Z_BINS)})
    return res


def delta_parameters(c, cos):
    """Return the differences of the five parameters of `c` from c00, each over the range of the suite."""
    return [(cos[c][p] - cos["c00"][p]) / (max(x[p] for x in cos.values()) - min(x[p] for x in cos.values())) for p, _ in PARAMS]


def sensitivities(res, cos):
    """Regress the offsets of the runs of each geometry on the five parameters (:func:`U.sensitivity`).

    One row per geometry, mass definition, statistic and selection: every output at fixed nu (``nu``), at fixed
    mass (``mass``), and at fixed nu in each bin of redshift (``z lo-hi``) and of nu (``nu lo-hi``).  A selection
    with fewer than ``MIN_RUNS`` runs, or whose runs do not span the five parameters, is left out.
    """
    out, groups = [], {}
    for r in res:
        groups.setdefault((geom(r), r["mdef"], r["stat"]), []).append(r)
    for (g, mdef, stat), q in groups.items():
        sel = {"nu": [(r, r["nu_offset"]) for r in q]}
        if "mass_offset" in q[0]:
            sel["mass"] = [(r, r["mass_offset"]) for r in q]
        for k in {k for r in q for k in r.get("by_z", {})}:
            sel[f"z {k}"] = [(r, r["by_z"][k]) for r in q if k in r["by_z"]]
        for k in {k for r in q for k in r.get("by_nu", {})}:
            sel[f"nu {k}"] = [(r, r["by_nu"][k]) for r in q if k in r["by_nu"]]
        for name, pairs in sorted(sel.items()):
            pairs = [(r, o) for r, o in pairs if o["n"] and np.isfinite(o["mean"]) and np.isfinite(o["err"]) and o["err"] > 0]
            if len(pairs) < MIN_RUNS:
                continue
            a = np.array([delta_parameters(r["cosmology"], cos) for r, _ in pairs])
            if np.linalg.matrix_rank(a) < len(PARAMS):
                continue
            fit = U.sensitivity([o["mean"] for _, o in pairs], [o["err"] for _, o in pairs], a)
            amp = float(np.sqrt(np.mean([o["mean"] ** 2 for _, o in pairs])))
            out.append({"geometry": g, "mdef": mdef, "stat": stat, "selection": name, "runs": len(pairs),
                        "parameters": [p for p, _ in PARAMS], "rms_offset": amp, **fit})
    return out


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


def ofs(o, st=None):
    """Format an offset: per cent for a ratio, the difference itself for the statistics of ``DIFF``."""
    if not o or not o["n"] or not np.isfinite(o["mean"]):
        return "–"
    f, d = (1.0, 2) if st in DIFF else (100.0, 1)
    return f"{f * o['mean']:+.{d}f}" + (f" ± {f * o['err']:.{d}f}" if np.isfinite(o["err"]) else "")


def val(x, st=None):
    if x is None or not np.isfinite(x):
        return "–"
    return f"{x:+.2f}" if st in DIFF else f"{100 * x:+.1f}"


def fig_sensitivity(sens, g):
    """Draw the regression coefficients at fixed nu and at fixed mass of geometry `g` (200m), coloured by their significance."""
    panels = [[r for r in sens if r["geometry"] == g and r["mdef"] in ("200m", "matter") and r["selection"] == sel] for sel in ("nu", "mass")]
    if not panels[0]:
        return None
    fig, axes = plt.subplots(1, 2, figsize=(13, 0.42 * len(panels[0]) + 2.0))
    for ax, q, title in zip(axes, panels, ("at fixed ν (matter boost: at fixed k)", "at fixed mass"), strict=True):
        q = sorted(q, key=lambda r: (*STATS, *BOOST).index(r["stat"]))
        if not q:
            ax.axis("off")
            continue
        sig = np.array([[a / b if b > 0 else 0.0 for a, b in zip(r["g"], r["g_err"], strict=True)] for r in q])
        ax.imshow(np.clip(sig, -5, 5), cmap="RdBu_r", vmin=-5, vmax=5, aspect="auto", alpha=0.6)
        for i, r in enumerate(q):
            for j, a in enumerate(r["g"]):
                ax.text(j, i, val(a, r["stat"]), ha="center", va="center", fontsize=7)
        ax.set_xticks(range(len(PARAMS)), [lab for _, lab in PARAMS])
        ax.set_yticks(range(len(q)), [{**LABEL, **BOOST_LABEL}[r["stat"]] for r in q], fontsize=7)
        ax.set_title(title, fontsize=9)
    fig.suptitle(f"{g}: change of each statistic across the range of a parameter (per cent, or the difference for b2, b_s², Δb, b_K); colour: coefficient over its error, ±5", y=0.995, fontsize=9)
    name = f"sensitivity_{g}"
    save(fig, name)
    return name


BOOST_LABEL = {k: f"P_mm/P_lin, {lo:g} < k ≤ {hi:g} h/Mpc" for k, (lo, hi) in BOOST.items()}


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
                "chi2": float(np.nansum([r["nu_offset"]["chi2"] for r in q])) if st not in NOERR else None,
                "bins": int(sum(r["nu_offset"]["n"] for r in q)),
                "worst": max(q, key=lambda r: abs(r["nu_offset"]["mean"]))["run"]}
    out["evolution"] = {}
    for st in ("b", "conc", "hmf"):
        q = [r for r in evo if r["stat"] == st and geom(r) == REF_GEOM and r["offset"]["n"]]
        if q:
            hi = max(q, key=lambda r: r["z"])
            out["evolution"][st] = {"z_max": hi["z"], "offset_at_z_max": hi["offset"], **{k: hi[k] for k in hi if k.startswith("pred_")}}
    return out


MAIN = ("ratio_0.02-0.1", "ratio_0.3-1", "hh_0.02-0.1", "b", "hmf", "conc", "scat", "b2", "bs2", "dbias_c200m", "dbias_spin_bullock",
        "med_spin_bullock", "med_c_to_a", "med_t_u", "nsub", "b_k")
"""Statistics of the tables in redshift and in peak height (the JSON holds every one)."""
SHORT = {"ratio_0.02-0.1": "P_hm/P_mm k ≤ 0.1", "ratio_0.3-1": "P_hm/P_mm 0.3–1", "hh_0.02-0.1": "P_hh/P_mm k ≤ 0.1", "b": "b", "hmf": "f(ν)",
         "conc": "c", "scat": "σ(ln c)", "b2": "b2", "bs2": "b_s²", "dbias_c200m": "Δb(c)", "dbias_spin_bullock": "Δb(λ')",
         "med_spin_bullock": "λ'", "med_c_to_a": "c/a", "med_t_u": "T/|U|", "nsub": "N_sub", "b_k": "b_K"}


def span(q, st):
    """Format the smallest and largest offset of the list of offsets `q`."""
    v = [o["mean"] for o in q if o and o["n"] and np.isfinite(o["mean"])]
    return f"{val(min(v), st)} to {val(max(v), st)}" if v else "–"


def page(res, evo, summ, beta, figs, sets, sens, bres):
    all_label = {**LABEL, **BOOST_LABEL}
    L = ["# Universality of the halo statistics in peak height (CHK13)", "",
         "We ask, for every statistic the products tabulate against mass and redshift, how it depends on cosmology, and whether that dependence is carried entirely by σ(M): at fixed peak height ν = δc / σ(M, z), is it the same in every cosmology?",
         "`tools/universality_stats_page.py` writes this page; every number quoted is in `docs/validation/universality_stats.json`.",
         "It extends CHK12 ([universality.md](universality.md)), which asked the question of the large-scale bias alone.", "",
         "## Method", "",
         f"The runs are those found on the laptop: {sets}.",
         f"Each run is compared with c00 of the same box and particle number at the same output, for every output at z ≤ {Z_MAX:g}, so the two share the initial phases and their difference is free of most cosmic variance.",
         f"We keep the mass bins whose lower edge holds at least {U.MIN_PARTICLES} particles (`MIN_PARTICLES` of `prod_dmo_nbody/analysis/universality.py`).",
         "σ(M) is the top-hat rms of the linear P_cb of each output (`bnl/sigma`), at the Lagrangian radius of ρ̄_cb.",
         "The statistics tabulated at the four mass definitions are:", "",
         "- P_hm / P_mm, averaged over the shells of four bands of k (0.02–0.1, 0.1–0.3, 0.3–1 and 1–3 h/Mpc), with P_mm interpolated to the shells of P_hm; its error is the Gaussian one with the shot noise of the bin, without the cancellation between the two power spectra, so it is an upper bound;",
         "- (P_hh − V/N) / P_mm in the two bands below 0.3 h/Mpc, with the Gaussian error of the auto power spectrum;",
         "- the large-scale bias b, the b0 of b(k) = b0 + b2 k² fitted to P_hm / P_mm (`bias/<mdef>/b_fit_hm`);",
         f"- the concentration exp⟨ln c⟩ of `conc/<mdef>` and its scatter σ(ln c), whose convergence the suite sets at {U.MIN_PARTICLES_CONC} particles (D30), so the bins of 100–2 000 particles test universality with an unconverged c that is biased in the same way in every cosmology of the same particle mass only;",
         "- the multiplicity f(ν) = (M / ρ̄_cb) (dn/dln M) / (d ln ν / d ln M) of `hmf/<mdef>`, which is the same function in every cosmology if the mass function is universal; its error is Poissonian.", "",
         "The statistics tabulated in bins of M_200m only are:", "",
         "- the quadratic bias b2 and the tidal bias b_s² of `halostats/bias2`, at the smoothing radius of 5 Mpc/h, with the errors of their covariance;",
         "- the secondary bias of `halostats/secondary`, as the bias of the upper quartile minus that of the lower quartile of c_200m, of the Bullock spin λ', of X_off / R_vir, of c/a and of T/|U|, and the median of each property (the geometric mean of the medians of the two quartiles);",
         f"- the subhaloes per host with M_vir,sub / M_200m,host ≥ {10 ** U.SUB_LOG_MU:g} inside R_200m (`subhalos`), in the host bins complete to that ratio, with the Poisson error;",
         "- the alignment b_K of the major axis with the tidal field at 5 Mpc/h and the median b/a and c/a of the haloes above 500 particles (`alignments`).", "",
         "b2, b_s², the secondary bias and b_K change sign, so we quote their difference from c00; every other statistic is quoted as X / X_c00 − 1.",
         "The medians carry no error in the products: their bins are weighted equally and the error of an offset is the scatter of its bins.",
         "For b, c00 is fitted as ln X quadratic in ln ν (or in ln M), weighted by X / σ_X; for the other statistics ln X of c00 (X itself for the differences) is interpolated linearly in ln ν between its bins; each bin of the run inside the range of c00 gives one deviation.",
         "The offset of a run is the weighted mean of these over its bins and outputs; bins of the same haloes at several outputs are counted as independent, so its error is a lower bound and χ² an upper one.",
         "The matter boost P_mm / P_lin is compared with c00 at the same output in three bands of k (0.02–0.1, 0.1–0.3, 0.3–1 h/Mpc), at fixed k, over the shells where P_mm is at least 20 times the shot noise V/N_p of the particles.",
         f"For each geometry with at least {MIN_RUNS} cosmologies, the offsets of the runs are regressed on the differences from c00 of Ω_m, Ω_b, h, n_s and ln A_s, each divided by its range in the suite (0.24–0.40, 0.040–0.060, 0.60–0.80, 0.92–1.00, A_s = 1.7–2.5 × 10⁻⁹), by weighted least squares without a constant (`sensitivity`).",
         "A coefficient is the change of the statistic across the range of one parameter, the others fixed; its error is scaled by √(χ² / dof) where that exceeds 1, and the rms of the residuals measures what a linear dependence leaves.",
         "The same offsets are predicted, on the same bins and with the same weights, by four fits through colossus: Tinker et al. (2010, `TinkerRobertsonKravtsov_2010ApJ...724..878T`) for b, Tinker et al. (2008, `TinkerKravtsovKlypin_2008ApJ...688..709T`) for f(ν), Diemer & Joyce (2019, `DiemerJoyce_2019ApJ...871..168D`) and Bhattacharya et al. (2013, `BhattacharyaHabibHeitmann_2013ApJ...766...32B`) for c.",
         "The prediction at fixed ν maps each bin to the mass of the same ν in c00 with the σ(M) of colossus.", ""]
    L += ["## Results", "", "### Offsets from c00 (runs of 300³ particles or more)", "",
          "Offsets are in per cent, except for b2, b_s², Δb and b_K, which are differences.", "",
          "| geometry | statistic | mdef | runs | at fixed ν | at fixed mass | χ² / bins at fixed ν | largest |", "|---|---|---|---|---|---|---|---|"]
    for key, s in summ["by_stat"].items():
        st, md, g = key.split("/")
        chi = "–" if s["chi2"] is None else f"{s['chi2']:.0f}"
        L.append(f"| {g} | {LABEL[st]} | {md} | {s['runs']} | {val(s['nu_min'], st)} to {val(s['nu_max'], st)} | {val(s['mass_min'], st)} to {val(s['mass_max'], st)} | {chi} / {s['bins']} | `{s['worst']}` |")
    q = [r for r in bres if r["N"] >= 300]
    if q:
        L += ["", "### Matter boost at fixed k", "", "| geometry | band | runs | offset from c00, per cent | largest |", "|---|---|---|---|---|"]
        for g in sorted({geom(r) for r in q}):
            for st in BOOST:
                qq = [r for r in q if geom(r) == g and r["stat"] == st]
                if qq:
                    L.append(f"| {g} | {BOOST_LABEL[st]} | {len(qq)} | {span([r['nu_offset'] for r in qq], st)} | `{max(qq, key=lambda r: abs(r['nu_offset']['mean']))['run']}` |")
    L += ["", "### Dependence on the cosmological parameters", "",
          "Change of each statistic across the range of one parameter (per cent, or the difference for b2, b_s², Δb and b_K), 200m, every output pooled.", ""]
    for g in sorted({r["geometry"] for r in sens}):
        for sel, title in (("nu", "at fixed ν (the matter boost at fixed k)"), ("mass", "at fixed mass")):
            q = sorted((r for r in sens if r["geometry"] == g and r["mdef"] in ("200m", "matter") and r["selection"] == sel),
                       key=lambda r: (*STATS, *BOOST).index(r["stat"]))
            if not q:
                continue
            L += [f"{g}, {title}:", "", "| statistic | runs | " + " | ".join(lab for _, lab in PARAMS) + " | rms of the offsets | rms of the residuals | χ² / dof |", "|---|---|" + "---|" * (len(PARAMS) + 3)]
            for r in q:
                cells = " | ".join(f"{val(a, r['stat'])} ± {val(b, r['stat']).lstrip('+')}" for a, b in zip(r["g"], r["g_err"], strict=True))
                L.append(f"| {all_label[r['stat']]} | {r['runs']} | {cells} | {val(r['rms_offset'], r['stat']).lstrip('+')} | {val(r['rms'], r['stat']).lstrip('+')} | {r['chi2']:.0f} / {r['dof']} |")
            L.append("")
    for g, f in figs["sensitivity"].items():
        L += [f"![Coefficients of the regression of {g}, at fixed ν and at fixed mass](universality_stats/{f}.png)", ""]
    for split_key, title, bins, unit in (("by_z", "In redshift", Z_BINS, "z"), ("by_nu", "In peak height", NU_BINS, "ν")):
        L += [f"### {title}", "",
              f"Smallest to largest offset at fixed ν over the cosmologies of a geometry, in bins of {unit}, 200m (per cent, or the difference).", "",
              "| geometry | statistic | " + " | ".join(f"{lo:g} ≤ {unit} < {hi:g}" for lo, hi in bins) + " |", "|---|---|" + "---|" * len(bins)]
        for s_, n_ in GEOMS:
            g = f"{s_}_N{n_}"
            for st in MAIN:
                q = [r for r in res if geom(r) == g and r["stat"] == st and r["mdef"] == "200m"]
                if q:
                    L.append(f"| {g} | {SHORT[st]} | " + " | ".join(span([r[split_key].get(f"{lo:g}-{hi:g}") for r in q], st) for lo, hi in bins) + " |")
        L.append("")
    by = {}
    for r in res:
        if r["mdef"] == "200m":
            by.setdefault(r["run"], {})[r["stat"]] = r
    L += ["### Per run, 200m", "",
          "| run | σ8 | Ω_m | P_hm/P_mm k ≤ 0.1 | P_hm/P_mm 0.3–1 | b | c | f(ν) | c ≥ 2 000 | b at fixed M | c at fixed M | f at fixed M |", "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for rid, d in sorted(by.items()):
        r0 = next(iter(d.values()))
        g = lambda st, k="nu_offset", d=d: ofs(d[st][k], st) if st in d else "–"  # noqa: E731
        L.append(f"| `{rid}` | {r0['sigma8']:.3f} | {r0['omega_m']:.3f} | {g('ratio_0.02-0.1')} | {g('ratio_0.3-1')} | {g('b')} | {g('conc')} | {g('hmf')} | {g('conc_2000')} | {g('b', 'mass_offset')} | {g('conc', 'mass_offset')} | {g('hmf', 'mass_offset')} |")
    cols = ("hh_0.02-0.1", "scat", "b2", "bs2", "dbias_c200m", "dbias_spin_bullock", "med_spin_bullock", "med_c_to_a", "med_t_u", "nsub", "b_k")
    L += ["", "The other statistics at fixed ν, runs of 300³ particles or more:", "",
          "| run | " + " | ".join(SHORT[c] for c in cols) + " |", "|---|" + "---|" * len(cols)]
    for rid, d in sorted(by.items()):
        if next(iter(d.values()))["N"] >= 300 and any(c in d for c in cols[1:]):
            L.append(f"| `{rid}` | " + " | ".join(ofs(d[c]["nu_offset"], c) if c in d else "–" for c in cols) + " |")
    L += ["", "Offsets in per cent, differences for b2, b_s², Δb and b_K; ± is the lower bound of the error described above.", ""]
    for g, f in figs["curves"].items():
        L += [f"![X / X_c00 − 1 at fixed ν (top) and at fixed mass (bottom), {g}, lowest common redshift](universality_stats/{f}.png)", ""]
    L += ["![Offsets at fixed ν against σ8, with the predictions of the fits](universality_stats/offsets.png)", ""]
    L += ["### The literature on the same bins, 200m", "",
          "| run | b meas. | Tinker10 | f(ν) meas. | Tinker08 | c meas. | Diemer & Joyce 19 | Bhattacharya 13 | c ≥ 2 000 meas. | Diemer & Joyce 19 | Bhattacharya 13 |", "|---|---|---|---|---|---|---|---|---|---|---|"]
    for rid, d in sorted(by.items()):
        def pr(st, name, d=d):
            return pc(d[st][f"pred_{name}"]["nu"]) if st in d and f"pred_{name}" in d[st] else "–"
        g = lambda st, d=d: ofs(d[st]["nu_offset"]) if st in d else "–"  # noqa: E731
        L.append(f"| `{rid}` | {g('b')} | {pr('b', 'tinker10')} | {g('hmf')} | {pr('hmf', 'tinker08')} | {g('conc')} | {pr('conc', 'diemer19')} | {pr('conc', 'bhattacharya13')} | {g('conc_2000')} | {pr('conc_2000', 'diemer19')} | {pr('conc_2000', 'bhattacharya13')} |")
    L += ["", "Tinker10 and Tinker08 at 200m are functions of ν (and of z for Tinker08) alone, so their prediction at fixed ν and fixed z is zero by construction; the columns check that the mapping to c00 introduces nothing.", ""]
    if summ["evolution"]:
        L += ["### Evolution at fixed ν in c00", "", "Universality across cosmologies at fixed z is not universality in redshift; for c00 we compare each output with the lowest z at fixed ν.", "",
              "| statistic | z | measured, per cent | prediction, per cent |", "|---|---|---|---|"]
        for st, e in summ["evolution"].items():
            prd = ", ".join(f"{k[5:]} {pc(v)}" for k, v in e.items() if k.startswith("pred_"))
            L.append(f"| {LABEL[st]} | {e['z_max']:.2f} | {ofs(e['offset_at_z_max'])} | {prd or '–'} |")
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
    L += ["## Conclusions", ""] + CONCLUSIONS(res, summ, sens, bres) + [""]
    return "\n".join(L)


def CONCLUSIONS(res, summ, sens, bres):
    """Return the lines of the conclusions; every number comes from the lists the JSON holds."""
    S = summ["by_stat"]
    A, B, C = "L0480_N752", "L0240_N752", "L1334_N315"
    names = {A: "752³ particles in 480 Mpc/h", B: "752³ particles in 240 Mpc/h", C: "315³ particles in 1334 Mpc/h"}

    def row(g, st, sel="nu"):
        return next((r for r in sens if r["geometry"] == g and r["stat"] == st and r["selection"] == sel and r["mdef"] in ("200m", "matter")), None)

    def co(g, st, sel="nu", which=None):
        """The coefficients of one regression, as "Ω_m +1.0 ± 0.2, ..."; `which` restricts the parameters."""
        r = row(g, st, sel)
        if r is None:
            return "not fitted"
        keep = [k for k, (p_, _) in enumerate(PARAMS) if which is None or p_ in which]
        return ", ".join(f"{PARAMS[k][1]} {val(r['g'][k], st)} ± {val(r['g_err'][k], st).lstrip('+')}" for k in keep)

    def res_(g, st, sel="nu"):
        r = row(g, st, sel)
        return "–" if r is None else f"rms of the residuals {val(r['rms'], st).lstrip('+')}, of the offsets {val(r['rms_offset'], st).lstrip('+')}"

    def rng(key, g):
        s_, st = S.get(f"{key}/{g}"), key.split("/")[0]
        return f"{val(s_['nu_min'], st)} to {val(s_['nu_max'], st)} at fixed ν, against {val(s_['mass_min'], st)} to {val(s_['mass_max'], st)} at fixed mass" if s_ else "not measured"

    def nrun(g):
        return len({r["run"] for r in res if geom(r) == g})

    zr = summ.get("z_range", {})
    span_z = lambda g: f"{zr[g][0]:.2f} ≤ z ≤ {zr[g][1]:.2f}" if g in zr else "no common output"  # noqa: E731
    E = summ["evolution"]
    ev = lambda st, k: pc(E[st].get(k)) if st in E and E[st].get(k) is not None else "–"  # noqa: E731
    evm = lambda st: ofs(E[st]["offset_at_z_max"]) if st in E else "–"  # noqa: E731
    ezm = lambda st: f"{E[st]['z_max']:.2f}" if st in E else "–"  # noqa: E731
    dj = [(r["nu_offset"], r["pred_diemer19"]["nu"]) for r in res if r["stat"] == "conc_2000" and r["mdef"] == "200m"
          and geom(r) in (A, B) and "pred_diemer19" in r and r["nu_offset"]["n"] and abs(r["nu_offset"]["mean"]) > 3 * r["nu_offset"]["err"]]
    same = sum(1 for o, p_ in dj if o["mean"] * p_ > 0)
    frac = sorted(p_ / o["mean"] for o, p_ in dj if o["mean"] * p_ > 0)
    djt = f"Diemer & Joyce (2019) predict the sign of the offset in {same} of the {len(dj)} runs where it is measured at 3σ, and {100 * frac[0]:.0f} to {100 * frac[-1]:.0f} per cent of its size in those (median {100 * frac[len(frac) // 2]:.0f})" if frac else "Diemer & Joyce (2019) are not compared"
    lo = sorted((r for r in res if r["stat"] == "hmf" and r["mdef"] == "200m" and geom(r) == C and r["nu_offset"]["n"]), key=lambda r: r["sigma8"])[:3]
    L = [f"The conclusions rest on three geometries, each against its own c00: {names[A]} ({nrun(A)} cosmologies, {span_z(A)}), {names[B]} ({nrun(B)} cosmologies, {span_z(B)}, the set of CHK14, whose c00 has not reached lower redshift yet) and {names[C]} ({nrun(C)} cosmologies, {span_z(C)}, haloes of 100 to {summ.get('n_max', {}).get(C, float('nan')):.0f} particles at the lower bin edge).",
         "The coefficients quoted are the change of a statistic across the range of a parameter of the suite, at 200m, in per cent unless stated.", "",
         f"- **The large-scale bias is universal in ν within its errors.** At {names[A]} b differs from c00 by {rng('b/200m', A)}, and no coefficient of its regression departs from zero ({co(A, 'b')}). P_hm / P_mm at k ≤ 0.1 h/Mpc changes by a few per cent at most across a parameter: {co(A, 'ratio_0.02-0.1')} at {names[A]}; {co(B, 'ratio_0.02-0.1')} at {names[B]}; {co(C, 'ratio_0.02-0.1')} at {names[C]}. At {names[C]} b keeps a dependence on h and A_s at fixed ν ({co(C, 'b', which=('h', 'ln10A_s'))}), to compare with {co(C, 'b', 'mass', which=('h', 'ln10A_s'))} at fixed mass.",
         f"- **(P_hh − V/N) / P_mm follows b at k ≤ 0.1 h/Mpc only where it is measured well.** At {names[B]} no coefficient departs from zero ({co(B, 'hh_0.02-0.1', which=('omega_m', 'h'))}); at {names[C]} the bins hold a few hundred haloes and the offsets reach {rng('hh_0.02-0.1/200m', C)} ({res_(C, 'hh_0.02-0.1')}).",
         f"- **P_hm / P_mm is not universal on small scales.** At 0.3 < k ≤ 1 h/Mpc it depends on every parameter at fixed ν ({co(A, 'ratio_0.3-1')} at {names[A]}; {co(B, 'ratio_0.3-1')} at {names[B]}), with {res_(A, 'ratio_0.3-1')} and {res_(B, 'ratio_0.3-1')}.",
         f"- **The mass function is nearly universal between cosmologies, not in redshift.** f(ν) differs by {rng('hmf/200m', A)} at {names[A]}; the departure at fixed ν is carried by all five parameters ({co(A, 'hmf')}; {co(B, 'hmf')} at {names[B]}). In c00 it changes by {evm('hmf')} per cent from z = 0 to z = {ezm('hmf')}, against {ev('hmf', 'pred_tinker08')} for Tinker et al. (2008).",
         f"- **The concentration is not universal in ν, and its dependence is linear in the five parameters.** In bins of at least 2 000 particles: {co(A, 'conc_2000')} at {names[A]} ({res_(A, 'conc_2000')}) and {co(B, 'conc_2000')} at {names[B]} ({res_(B, 'conc_2000')}). At fixed mass the coefficients are larger ({co(A, 'conc_2000', 'mass', which=('omega_m', 'h'))} at {names[A]}), so ν removes part of the dependence. {djt}; the fit of Bhattacharya et al. (2013) predicts none. In redshift c00 changes by {evm('conc')} per cent to z = {ezm('conc')}, against {ev('conc', 'pred_diemer19')} (Diemer & Joyce) and {ev('conc', 'pred_bhattacharya13')} (Bhattacharya).",
         f"- **The scatter of ln c is universal in ν once converged.** In bins of at least 2 000 particles it differs by {rng('scat_2000/200m', A)} ({co(A, 'scat_2000', which=('omega_m', 'h', 'ln10A_s'))}; {co(B, 'scat_2000', which=('omega_m', 'h', 'ln10A_s'))} at {names[B]}); below 2 000 particles it depends on cosmology as strongly as c ({co(B, 'scat', which=('omega_m', 'h'))}), an effect of resolution.",
         f"- **b2 and b_s² show no dependence at fixed ν at 752³ particles.** Differences across the range: {co(B, 'b2', which=('omega_m', 'h', 'ln10A_s'))} for b2 and {co(B, 'bs2', which=('omega_m', 'h', 'ln10A_s'))} for b_s² at {names[B]}; {co(A, 'b2', which=('omega_m', 'h', 'ln10A_s'))} and {co(A, 'bs2', which=('omega_m', 'h', 'ln10A_s'))} at {names[A]}. At {names[C]} both depend on Ω_m, h and A_s ({co(C, 'b2', which=('omega_m', 'h', 'ln10A_s'))} for b2) in bins of 100 to a few hundred particles, which we do not take as resolved.",
         f"- **The secondary bias depends weakly on cosmology.** The difference of bias between the quartiles of c changes with Ω_m and h ({co(B, 'dbias_c200m', which=('omega_m', 'h'))} at {names[B]}; {co(A, 'dbias_c200m', which=('omega_m', 'h'))} at {names[A]}); that of the quartiles of λ' does not at {names[B]} ({co(B, 'dbias_spin_bullock', which=('omega_m', 'h'))}).",
         f"- **Spin and shape are universal in ν at the per cent level; the virial ratio and the subhaloes are not.** Median λ': {co(B, 'med_spin_bullock', which=('omega_m', 'h'))}; median c/a: {co(B, 'med_c_to_a', which=('omega_m', 'h'))}; median T/|U|: {co(B, 'med_t_u', which=('omega_m', 'h'))} ({names[B]}). The subhaloes per host above μ = 0.01 depend on Ω_m and h ({co(A, 'nsub', which=('omega_m', 'h'))} at {names[A]}; {co(B, 'nsub', which=('omega_m', 'h'))} at {names[B]}). The alignment b_K changes by {co(B, 'b_k', which=('omega_m', 'h'))} at {names[B]}.",
         f"- **The matter boost at fixed k depends on cosmology above 0.3 h/Mpc.** P_mm / P_lin changes by {co(B, 'boost_0.02-0.1', which=('omega_m', 'h', 'ln10A_s'))} at k ≤ 0.1 h/Mpc and by {co(B, 'boost_0.3-1')} at 0.3 < k ≤ 1 h/Mpc ({names[B]}).",
         "- **β^NL is not universal in ν** (CHK12): it changes with Ω_m and not with A_s at fixed ν, which the rescaling of paper I does not capture.",
         f"- **X_off / R_vir is not usable.** The offsets of its median from c00 are {rng('med_xoff_rvir/200m', A)} at {names[A]}: the median falls steeply with mass and exceeds 1 in the bins of fewest particles (`halostats/secondary/property_median`), which an offset of the density peak inside the halo does not allow. We have not identified the cause in the products, and the rows of X_off above are kept only to show it.", "",
         "None of these results contradicts the literature: universality of b in ν and its failure for c were reported, at lower precision, by the papers whose fits paper I uses.",
         "What is new is the precision of the test of b, the linear dependence of c at fixed ν on the five parameters, and the list of statistics an emulator in ν alone would reproduce (b, P_hm / P_mm at k ≤ 0.1 h/Mpc, the converged σ(ln c), b2, b_s², λ', c/a) or miss (c, f(ν) at the 5–10 per cent level, P_hm / P_mm above 0.3 h/Mpc, T/|U|, the subhaloes, β^NL).",
         "The runs of 188³ particles are left out of these conclusions: their f(ν) and c differ from the 752³ runs of the same cosmology by more than their errors, a dependence on resolution at 100–2 000 particles that CHK11 (R1) has to settle.", ""]
    if lo:
        L += [f"At {names[C]}, f(ν) departs most where σ8 is lowest: " + ", ".join(f"{ofs(r['nu_offset'])} per cent ({r['cosmology']}, σ8 = {r['sigma8']:.3f})" for r in lo) + ".",
              f"In those runs the bins of at least 100 particles lie in the exponential tail where c00 has few haloes, and the regression on the parameters removes nothing ({res_(C, 'hmf')}): the departure is not separated from the interpolation of the reference there.", ""]
    L += ["This is one iteration on the runs fetched so far; the page is written again with the same command when c00 and the other 22 runs of the c(M) set reach z = 0."]
    return L


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--c8", default=str(Path.home() / "data" / "prod_dmo_nbody_validation"))
    ap.add_argument("--kraken", default=str(Path.home() / "data" / "prod_dmo_nbody" / "kraken-cpu"))
    a = ap.parse_args(argv)
    cos = UP.cosmologies()
    data, meta, boost = collect([a.c8, a.kraken], cos)
    res, curves = analyse(data, meta, cos)
    bres = analyse_boost(boost, meta, cos)
    sens = sensitivities([r for r in res + bres if r["N"] >= 300], cos)
    evo = evolution(data, meta, cos)
    summ = summary(res, evo)
    summ["z_range"], summ["n_max"] = {}, {}
    for (rid, mdef, k), d in data.items():
        g = f"{meta[rid][1]}_N{meta[rid][2]}"
        q = d["b"] if d["b"]["z"].size else d["ratio_0.02-0.1"]  # boxes below 314 Mpc/h have no b of fit_hm
        if mdef == "200m" and q["z"].size and not rid.startswith("c00_") and ("c00" + rid[3:], mdef, k) in data:
            z0, z1 = summ["z_range"].get(g, (np.inf, -np.inf))
            summ["z_range"][g] = (min(z0, float(q["z"][0])), max(z1, float(q["z"][0])))
            summ["n_max"][g] = max(summ["n_max"].get(g, 0.0), float(q["n_lo"].max()))
    figs = {"curves": {}, "sensitivity": {}}
    for s_, n_ in GEOMS:
        f = fig_curves(curves, cos, s_, n_)
        if f:
            figs["curves"][f"{s_}_N{n_}"] = f
        f = fig_sensitivity(sens, f"{s_}_N{n_}")
        if f:
            figs["sensitivity"][f"{s_}_N{n_}"] = f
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
    if SKIPPED:
        sets += "; left out, their redshift differing from that of c00 by more than 0.001: " + \
            ", ".join(f"`{r}` output {o} (z = {z} against {z0})" for r, o, z, z0 in sorted(SKIPPED))
    if idle:
        sets += "; found without a comparison (no c00 at the same output, or no bin of 100 particles): " + ", ".join(idle)
    write_json(OUT / f"{NAME}.json", {"min_particles": U.MIN_PARTICLES, "k_bands": U.K_BANDS, "z_max": Z_MAX, "sets": sets,
                                      "z_bins": Z_BINS, "nu_bins": NU_BINS, "summary": summ, "runs": res, "boost": bres,
                                      "sensitivity": sens, "evolution": evo, "skipped_outputs": sorted(SKIPPED)})
    write_text(OUT / f"{NAME}.md", page(res, evo, summ, beta, figs, sets, sens, bres))
    print(f"wrote {OUT / NAME}.md")


if __name__ == "__main__":
    main()
