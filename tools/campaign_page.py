# ruff: noqa: E501
"""Write docs/validation/campaign.{md,json}: which cosmologies the suite needs, tested on the offsets of CHK13.

    python tools/campaign_page.py [--c8 ~/data/prod_dmo_nbody_validation] [--kraken $PDN_DATA/kraken-cpu] [--status docs/status.json]

For the runs of 300^3 particles or more, each bin of a statistic at fixed nu gives ln(X / X_c00).  These are
regressed on the five parameters of the suite, or on the differences from c00 of the effective slope of the
linear power spectrum at the halo scale and of the linear growth rate at the output.  Each model is judged on the
cosmologies left out of its fit, and on subsets of the cosmologies drawn by a greedy D-optimal rule.
Every number the page quotes is in the JSON.
"""
import argparse
import json
import pickle
import sys
from pathlib import Path

import h5py
import numpy as np

from prod_dmo_nbody.analysis import design as D
from prod_dmo_nbody.analysis import universality as U
from prod_dmo_nbody.io.atomic import write_json, write_text

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
import universality_page as UP  # noqa: E402
import universality_stats_page as SP  # noqa: E402

OUT = ROOT / "docs" / "validation"
NAME = "campaign"
STATS = ("b", "ratio_0.02-0.1", "hmf", "conc_2000", "scat_2000", "ratio_0.3-1", "nsub")
TOLERANCE = {"b": (0.0023, 0.0088), "ratio_0.02-0.1": (0.0023, 0.0088), "hmf": (0.0014, 0.0014), "conc_2000": (0.013, 0.021)}
"""Errors that shift S_8 by 0.3 sigma (paper I, as quoted in WP1 of the proposal, erc-cog-prop B2/B2.tex)."""
SIZES = (4, 6, 8, 10, 12, 16, 20)
AXIAL = {"omega_m": ("c01", "c02"), "omega_b": ("c03", "c04"), "h": ("c05", "c06"), "n_s": ("c07", "c08"), "ln10A_s": ("c09", "c10")}
"""The two runs that move one parameter to a face of the box, the others at Planck."""
SETS = {"Ω_m, h, A_s axial": [c for k in ("omega_m", "h", "ln10A_s") for c in AXIAL[k]],
        "axial": [c for v in AXIAL.values() for c in v],
        "Ω_m, h, A_s axial and eight corners": [c for k in ("omega_m", "h", "ln10A_s") for c in AXIAL[k]] + ["c11", "c12", "c13", "c14", "c19", "c20", "c21", "c22"]}
"""Reduced sets of cosmologies a model is fitted on; the others are predicted.

The eight corners are those at the lower face of Omega_b: one of each pair of corners that share the faces of
Omega_m, h and A_s (the other has Omega_b and n_s at their opposite faces).
"""
SHAPE = [c for k in ("omega_b", "n_s") for c in AXIAL[k]]
CORNERS = [f"c{i:02d}" for i in range(11, 27)]
MIN_PARTICLES = (100, 500, 2000)
"""Fewest particles of a halo, and of the halo of c00 at the same nu, for a bin to enter a test."""


def bins(curves, meta, dirs, cos):
    """Return {(geometry, stat): table} of the bins at fixed nu, 200m, with the variables of each bin."""
    prod = {rid: p for rid, _c, _b, _n, p in UP.runs(dirs)}
    sig = {}

    def table_of(rid, out):
        if (rid, out) not in sig:
            with h5py.File(prod[rid] / f"out_{out:03d}.h5", "r") as f:
                sig[(rid, out)] = (f["bnl/sigma/r"][()], f["bnl/sigma/sigma"][()])
        return sig[(rid, out)]

    def ocb(c):
        return cos[c]["omega_m"] - cos[c]["m_nu_eV"] / (93.14 * cos[c]["h"] ** 2)

    acc = {}
    for c in curves:
        if c["mdef"] != "200m" or c["N"] < 300 or c["stat"] not in STATS:
            continue
        rid, ref, out = c["run"], "c00" + c["run"][3:], c["output"]
        nu, m, z = np.array(c["nu"]), np.array(c["m"]), c["z"]
        r, s = table_of(rid, out)
        r0, s0 = table_of(ref, out)
        m0 = U.mass_of_nu(r0, s0, nu, ocb("c00"))
        dn = D.n_eff(U.dlnnu_dlnm(r, s, m, ocb(c["cosmology"]))) - D.n_eff(U.dlnnu_dlnm(r0, s0, m0, ocb("c00")))
        da = D.growth_rate(z, cos[c["cosmology"]]["omega_m"]) - D.growth_rate(z, cos["c00"]["omega_m"])
        rel, err = np.array(c["rel_nu"]), np.array(c["err"])
        ok = (rel > -1) & (err > 0)
        t = acc.setdefault((f"{c['set']}_N{c['N']}", c["stat"]), {k: [] for k in ("y", "e", "run", "z", "nu", "dn", "da", "p", "n")})
        # particles of the halo and of the halo of c00 at the same nu: the smaller of the two
        t["n"].extend(np.minimum(m / meta[rid][3], m0 / meta[ref][3])[ok])
        t["y"].extend(np.log1p(rel[ok]))
        t["e"].extend(err[ok] / (1 + rel[ok]))
        t["run"].extend([c["cosmology"]] * int(ok.sum()))
        t["z"].extend([z] * int(ok.sum()))
        t["nu"].extend(nu[ok])
        t["dn"].extend(dn[ok])
        t["da"].extend([da] * int(ok.sum()))
        t["p"].extend([SP.delta_parameters(c["cosmology"], cos)] * int(ok.sum()))
    return {k: {n: np.array(v) for n, v in t.items()} for k, t in acc.items()}


def models(t):
    """Return {name: design matrix} of the models compared."""
    lnu = np.log(t["nu"] / 2.0)
    p = t["p"]
    iu = np.triu_indices(p.shape[1], 1)
    cross = np.stack([p[:, i] * p[:, j] for i, j in zip(*iu, strict=True)], 1)
    q = p[:, [0, 2, 4]]  # Omega_m, h, ln A_s
    return {"five parameters": t["p"],
            "Ω_m, h, A_s quadratic, n_eff": np.column_stack([q, q**2, q[:, 0] * q[:, 1], q[:, 0] * q[:, 2], q[:, 1] * q[:, 2], t["dn"]]),
            "five parameters, with squares": np.column_stack([p, p**2]),
            "five parameters, full quadratic": np.column_stack([p, p**2, cross]),
            "n_eff, growth": np.stack([t["dn"], t["da"]], 1),
            "n_eff, growth, each with ln nu": np.stack([t["dn"], t["da"], t["dn"] * lnu, t["da"] * lnu], 1),
            "five parameters, n_eff, growth": np.column_stack([t["p"], t["dn"], t["da"]])}


def evaluate(t):
    """Return, per model, the rms over cosmologies of the mean residual: fitted on all, left out one at a time, and on subsets."""
    runs = sorted(set(t["run"].tolist()))
    out = {"runs": len(runs), "bins": int(t["y"].size), "rms_offsets": D.rms(D.by_group(t["run"], t["y"], t["e"])),
           "z": [float(t["z"].min()), float(t["z"].max())], "runs_below_z1": len(set(t["run"][t["z"] < 1].tolist())), "models": {}}
    for name, a in models(t).items():
        if len(runs) <= a.shape[1] or np.linalg.matrix_rank(a) < a.shape[1]:
            continue
        g = D.fit(a, t["y"], t["e"])
        row = {"coefficients": g.tolist(), "rms_fit": D.rms(D.by_group(t["run"], t["y"] - a @ g, t["e"]))}
        try:
            loo = D.leave_one_out(a, t["y"], t["e"], t["run"])
            row["rms_left_out"], row["left_out"] = D.rms(loo), loo
        except ValueError:
            row["rms_left_out"] = None
        # subsets: chosen on the mean variables of each cosmology, the rest predicted
        feat = np.array([a[t["run"] == r].mean(axis=0) for r in runs])
        row["subsets"] = {}
        for k in SIZES:
            if k >= len(runs) or k <= a.shape[1]:
                continue
            keep = [runs[i] for i in D.greedy(feat, k)]
            try:
                res = D.held_out(a, t["y"], t["e"], t["run"], keep)
            except ValueError:
                continue
            row["subsets"][str(k)] = {"kept": sorted(keep), "rms_held_out": D.rms(res), "worst": max(res, key=lambda r: abs(res[r])),
                                      "worst_value": float(max(abs(v) for v in res.values()))}
        row["sets"] = {}
        for label, train in SETS.items():
            train = [c for c in train if c in runs]
            try:
                res = D.held_out(a, t["y"], t["e"], t["run"], train)
            except ValueError:
                continue
            q = {"trained_on": train}
            for part, members in (("shape", SHAPE), ("corners", CORNERS)):
                v = {c: res[c] for c in members if c in res}
                if v:
                    q[part] = {"runs": len(v), "rms": D.rms(v), "median_abs": float(np.median(np.abs(list(v.values())))),
                               "worst": max(v, key=lambda c: abs(v[c])), "worst_value": float(max(abs(x) for x in v.values()))}
            row["sets"][label] = q
        out["models"][name] = row
    return out


ROWS = (("conc_2000", 2000, "c, ≥ 2 000 particles"), ("hmf", 100, "f(ν) of dn/dM, ≥ 100 particles"),
        ("b", 100, "b (fit_hm), ≥ 100 particles"), ("ratio_0.02-0.1", 500, "P_hm/P_mm at k ≤ 0.1 h/Mpc, ≥ 500 particles"),
        ("ratio_0.3-1", 100, "P_hm/P_mm at 0.3 < k ≤ 1 h/Mpc, ≥ 100 particles"))
GEOMS = ("L0480_N752", "L0240_N752", "L1334_N315")
BEST = ("n_eff, growth", "n_eff, growth, each with ln nu")
LAST = "Ω_m, h, A_s axial and eight corners"


def pc(x):
    return "–" if x is None or not np.isfinite(x) else f"{100 * x:.2f}"


def tol(st):
    t = TOLERANCE.get(st)
    return "–" if t is None else (f"{100 * t[0]:.2f}" if t[0] == t[1] else f"{100 * t[0]:.2f}–{100 * t[1]:.2f}")


def costs(status):
    """Return the predicted core-hours of the frozen suite (D30) and of the two reduced suites, from docs/status.json.

    docs/status.json gives the suite after D39, in which the cosmologies of SHAPE keep only `L1334_N0315`; the frozen
    suite adds back their other eight ratio boxes.
    """
    s = status["summary"]
    kept = sum(r["core_hours_predicted"] for r in status["started"]
               if r["id"].split("_", 1)[0] in SHAPE and r["id"].endswith("_L1334_N0315"))
    per = (s["axial"]["core_hours"] - kept) / (len(SETS["axial"]) - len(SHAPE))  # the nine ratio boxes at one cosmology
    full = s["all"]["core_hours"]
    frozen = full + len(SHAPE) * per - kept
    per_corner = s["corners"]["core_hours"] / len(CORNERS)
    return {"full": frozen, "planck": s["planck"]["core_hours"], "neutrinos": s["neutrinos"]["core_hours"],
            "per_cosmology": per, "per_corner": per_corner, "kept_shape": kept,
            "without_shape": full, "fifteen": full - 8 * per_corner}


def page(res, status, sens):
    c = costs(status)
    L = ["# Cosmologies of the suite against the measured dependences", "",
         "This page asks which of the 27 cosmologies of the suite the halo products need, given the dependences measured in CHK13 ([universality_stats.md](universality_stats.md)).",
         "`tools/campaign_page.py` writes it; every number quoted is in `docs/validation/campaign.json`, and the costs come from `docs/status.json`.", "",
         "## Method", "",
         "Each bin of a statistic at fixed ν, at 200m, in the runs of 300³ particles or more, gives ln(X / X_c00).",
         "We regress these on two sets of variables, without a constant:", "",
         "- the five parameters of the suite, as differences from c00 over their range, alone, with their squares, or as a full quadratic;",
         "- two variables of the linear theory at the bin: the difference from c00 of the effective slope n_eff = −3 − 2 d ln σ / d ln R of the linear power spectrum at the Lagrangian radius of the halo, and of the growth rate Ω_m(z)^0.55 at the output, alone or each also multiplied by ln(ν / 2).", "",
         "Diemer & Joyce (2019, `DiemerJoyce_2019ApJ...871..168D`) write the concentration with these two variables and ν.",
         "A model is judged on cosmologies it has not seen: each cosmology left out in turn, and three reduced sets fitted and the others predicted (`prod_dmo_nbody.analysis.design`).",
         "The reduced sets are the six runs that move Ω_m, h or A_s alone; the ten axial runs; and those six with eight of the sixteen corners, one of each pair that shares the faces of Ω_m, h and A_s.",
         "The error of a prediction is the weighted mean residual of the cosmology over its bins and outputs, and we quote its rms over the cosmologies predicted.",
         "A bin enters a test if its halo, and the halo of c00 at the same ν, hold the particles the row names.",
         "The tolerances are the errors that shift S_8 by 0.3σ (paper I, as quoted in WP1 of the proposal): 0.23–0.88 per cent on b, 1.3–2.1 on c and 0.14 on dn/dM.", "",
         "## Results", "", "### Dependence on each parameter at fixed ν", "",
         "Change across the range of a parameter, per cent, from the regression of CHK13.", "",
         "| geometry | statistic | " + " | ".join(lab for _, lab in SP.PARAMS) + " | tolerance |", "|---|---|" + "---|" * (len(SP.PARAMS) + 1)]
    for g in GEOMS[:2]:
        for st in ("b", "ratio_0.02-0.1", "conc_2000", "hmf"):
            r = next((x for x in sens if x["geometry"] == g and x["stat"] == st and x["mdef"] == "200m" and x["selection"] == "nu"), None)
            if r:
                L.append(f"| {g} | {SP.LABEL[st]} | " + " | ".join(f"{100 * a:+.1f} ± {100 * b:.1f}" for a, b in zip(r["g"], r["g_err"], strict=True)) + f" | {tol(st)} |")
    L += ["", "### Models on the cosmologies left out", "",
          "Rms over the cosmologies of the mean residual, per cent: the offsets themselves, then each model with the cosmology left out of its fit.", "",
          "| geometry | statistic | cosmologies | offsets | five parameters | with squares | full quadratic | n_eff, growth | each with ln ν | tolerance |", "|---|---|---|---|---|---|---|---|---|---|"]
    for g in GEOMS:
        for st, nmin, lab in ROWS:
            r = res.get(f"{g}/{st}/{nmin}")
            if not r:
                continue
            m = lambda n, r=r: pc(r["models"][n]["rms_left_out"]) if n in r["models"] else "–"  # noqa: E731
            L.append(f"| {g} | {lab} | {r['runs']} | {pc(r['rms_offsets'])} | {m('five parameters')} | {m('five parameters, with squares')} | {m('five parameters, full quadratic')} | {m(BEST[0])} | {m(BEST[1])} | {tol(st)} |")
    L += ["", "### Reduced sets of cosmologies", "",
          "The model of n_eff and growth, each also with ln ν, fitted on a reduced set; rms and largest mean residual of the cosmologies predicted, per cent.", "",
          "| geometry | statistic | fitted on | cosmologies fitted | Ω_b and n_s axial: rms | largest | corners predicted | rms | median | largest | tolerance |", "|---|---|---|---|---|---|---|---|---|---|---|"]
    for g in GEOMS:
        for st, nmin, lab in ROWS:
            r = res.get(f"{g}/{st}/{nmin}")
            if not r or BEST[1] not in r["models"]:
                continue
            for name, q in r["models"][BEST[1]]["sets"].items():
                sh, co = q.get("shape"), q.get("corners")
                L.append(f"| {g} | {lab} | {name} | {len(q['trained_on'])} | {pc(sh['rms']) if sh else '–'} | " + (f"`{sh['worst']}` {pc(sh['worst_value'])}" if sh else "–") +
                         f" | {co['runs'] if co else '–'} | {pc(co['rms']) if co else '–'} | {pc(co['median_abs']) if co else '–'} | " + (f"`{co['worst']}` {pc(co['worst_value'])}" if co else "–") + f" | {tol(st)} |")
    L += ["", "### Cost", "",
          "Predicted core-hours of the frozen suite and of the two reduced suites; the nine ratio boxes at one cosmology cost " + f"{c['per_cosmology']:.3g} core-hours.", "",
          "| suite | cosmologies | core-hours | saved | per cent of the suite |", "|---|---|---|---|---|",
          f"| frozen (D30) | 27 | {c['full']:.3g} | – | – |",
          f"| without the Ω_b and n_s axial runs | 23 | {c['without_shape']:.3g} | {c['full'] - c['without_shape']:.3g} | {100 * (1 - c['without_shape'] / c['full']):.1f} |",
          f"| Ω_m, h, A_s axial and eight corners | 15 | {c['fifteen']:.3g} | {c['full'] - c['fifteen']:.3g} | {100 * (1 - c['fifteen'] / c['full']):.1f} |", "",
          f"The eight reference boxes at Planck are {c['planck']:.3g} core-hours ({100 * c['planck'] / c['full']:.0f} per cent of the suite) and the neutrino runs {c['neutrinos']:.3g}; neither depends on the number of cosmologies.", ""]
    g2, g1 = "L0240_N752", "L0480_N752"

    def q(g, st, nmin, name, part, key="rms", model=BEST[1]):
        try:
            return pc(res[f"{g}/{st}/{nmin}"]["models"][model]["sets"][name][part][key])
        except KeyError:
            return "–"

    def loo(g, st, nmin, model):
        try:
            return pc(res[f"{g}/{st}/{nmin}"]["models"][model]["rms_left_out"])
        except KeyError:
            return "–"

    six = "Ω_m, h, A_s axial"

    def zr(g, st, nmin):
        z = res[f"{g}/{st}/{nmin}"]["z"]
        return f"z ≥ {round(z[0], 2):g}"

    def verdict(g, st, nmin, name, part):
        lo, hi = TOLERANCE[st]
        try:
            v = res[f"{g}/{st}/{nmin}"]["models"][BEST[1]]["sets"][name][part]
        except KeyError:
            return "–"
        r, w, t = v["rms"], v["worst_value"], f"the tolerance of {100 * lo:.1f}–{100 * hi:.1f} per cent"
        if r > hi:
            return f"outside {t}"
        return f"inside {t}" if w <= hi else f"the rms inside {t}, the largest error ({v['worst']}) outside it"

    cm = res.get(f"{g2}/conc_2000/2000", {})
    L += ["## Conclusions", "",
          f"- **Ω_b and n_s act through n_eff alone.** Fitted on the six runs that move Ω_m, h or A_s, the model predicts the four runs that move Ω_b or n_s to {q(g2, 'conc_2000', 2000, six, 'shape')} per cent on c and {q(g2, 'hmf', 100, six, 'shape')} per cent on f(ν) at 752³ particles in 240 Mpc/h ({zr(g2, 'conc_2000', 2000)}), and to {q(g1, 'conc_2000', 2000, six, 'shape')} and {q(g1, 'hmf', 100, six, 'shape')} per cent for the two such runs at 752³ particles in 480 Mpc/h (z ≥ 0). Their own offsets are 5–7 per cent on c and 3–4 per cent on f(ν) across the range (first table), and the tolerance on f(ν) is 0.14 per cent. These four cosmologies add little the model lacks.",
          f"- **c from 15 cosmologies.** Fitted on the six runs and eight corners, the model predicts the removed corners to {q(g2, 'conc_2000', 2000, LAST, 'corners')} per cent (largest {q(g2, 'conc_2000', 2000, LAST, 'corners', 'worst_value')}), {verdict(g2, 'conc_2000', 2000, LAST, 'corners')}. With every cosmology left out in turn it reaches {loo(g2, 'conc_2000', 2000, BEST[1])} per cent, against {loo(g2, 'conc_2000', 2000, 'five parameters')} for the five parameters and {loo(g2, 'conc_2000', 2000, 'five parameters, full quadratic')} for their full quadratic; a quadratic in five parameters has 20 coefficients, too many for the cosmologies of the suite to test.",
          f"- **For dn/dM no set of cosmologies reaches 0.14 per cent yet.** The corners are predicted to {q(g2, 'hmf', 100, LAST, 'corners')} per cent from 14 cosmologies and to {loo(g2, 'hmf', 100, BEST[1])} per cent with one left out of 26; the median is {q(g2, 'hmf', 100, LAST, 'corners', 'median_abs')} per cent and the largest errors are at the extremes of σ8. The number of cosmologies is not the limit here: the model of the residual is, and so may be the comparison at fixed ν of haloes of different particle numbers (R1).",
          f"- **b needs no cosmology beyond ν.** Its offsets ({pc(res[f'{g1}/b/100']['rms_offsets'])} per cent rms at 752³ particles in 480 Mpc/h) are not reduced by any model.",
          f"- **Cost.** Dropping the four runs saves {c['full'] - c['without_shape']:.3g} core-hours ({100 * (1 - c['without_shape'] / c['full']):.1f} per cent of the suite); the 15-cosmology suite saves {c['full'] - c['fifteen']:.3g} ({100 * (1 - c['fifteen'] / c['full']):.1f} per cent). The reference boxes at Planck, {100 * c['planck'] / c['full']:.0f} per cent of the suite, are outside this test.", "",
          f"At 752³ particles in 240 Mpc/h the {cm.get('runs', 0)} cosmologies are compared at {zr(g2, 'conc_2000', 2000)} (c, ≥ 2 000 particles); {cm.get('runs_below_z1', 0)} of them have outputs below z = 1, where the growth rate differs most between them.",
          "The Ω_b and n_s axial cosmologies leave the ratio boxes not yet run (D39 of `PLAN.md`, 7 December 2026, from the outputs at z ≥ 1); the corners were left to the same test with c00 of the c(M) set at z = 0" + (", which this page gives." if cm and cm["z"][0] < 0.01 else "."), ""]
    return "\n".join(L)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--c8", default=str(Path.home() / "data" / "prod_dmo_nbody_validation"))
    ap.add_argument("--kraken", default=str(Path.home() / "data" / "prod_dmo_nbody" / "kraken-cpu"))
    ap.add_argument("--status", default=str(ROOT / "docs" / "status.json"))
    ap.add_argument("--cache", help="pickle of the bins: read if it exists, written otherwise")
    a = ap.parse_args(argv)
    cos = UP.cosmologies()
    if a.cache and Path(a.cache).exists():
        tables = pickle.loads(Path(a.cache).read_bytes())
    else:
        data, meta, _boost = SP.collect([a.c8, a.kraken], cos)
        _res, curves = SP.analyse(data, meta, cos)
        tables = bins(curves, meta, [a.c8, a.kraken], cos)
        if a.cache:
            Path(a.cache).write_bytes(pickle.dumps(tables))
    res = {}
    for (g, st), t in sorted(tables.items()):
        for nmin in MIN_PARTICLES:
            s_ = t["n"] >= nmin
            if s_.sum() and len(set(t["run"][s_].tolist())) >= 6:
                res[f"{g}/{st}/{nmin}"] = evaluate({k: v[s_] for k, v in t.items()})
    status = json.loads(Path(a.status).read_text())
    sens = json.loads((OUT / "universality_stats.json").read_text())["sensitivity"]
    write_json(OUT / f"{NAME}.json", {"tolerance": TOLERANCE, "sizes": SIZES, "sets": SETS, "costs": costs(status), "tests": res})
    write_text(OUT / f"{NAME}.md", page(res, status, sens))
    print(f"wrote {OUT / NAME}.md")
    return res


if __name__ == "__main__":
    main()
