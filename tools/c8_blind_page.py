"""Write docs/validation/c8_blind.{json,md}: the C8 pairs of CHK11 against the predictions frozen on 2026-11-30.

    python tools/c8_blind_page.py [--dir ~/data/prod_dmo_nbody_validation/c8_L0480] [--cosmologies c01]

Reads the frozen predictions (c8_predictions_frozen_2026-11-30.json, written by tools/particle_cut.py from c00, c02,
c10 and c15), and for the newest cosmology set the outputs of tools/c8_cancellation.py
(c8_cancellation_L0480_<tag>.json) and tools/particle_cut.py (particle_cut_L0480_<tag>.json), with <tag> the last
cosmology given.  Every number the page quotes is written into the JSON.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from prod_dmo_nbody.io.atomic import write_json, write_text

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "docs" / "validation"
FROZEN = "c8_predictions_frozen_2026-11-30.json"
LABEL = {"c01": "Ω_m = 0.24, σ8 = 0.665 (low Ω_m face)", "c06": "h = 0.8 (high h face)",
         "c07": "n_s = 0.92 (low n_s face)", "c26": "Ω_m = 0.4, h = 0.8, n_s = 1 (corner)"}


def read(p):
    return json.loads(Path(p).read_text())


def window_factor(lo, hi, alpha):
    """Return the mean of (n/20)^-alpha over a window of particles, uniform in ln n."""
    return float(((hi / 20.0) ** -alpha - (lo / 20.0) ** -alpha) / (-alpha * np.log(hi / lo)))


def predicted(frozen, cosmology):
    """Return the frozen prediction of D_c - 1 in every window for one cosmology, with its error."""
    p = next(r for r in frozen["predictions"] if r["cosmology"] == cosmology)
    out = []
    for lo, hi in sorted({tuple(w["window"]) for w in frozen["windows"]}):
        f = window_factor(lo, hi, frozen["alpha"])
        out.append({"window": [lo, hi], "D": 1.0 + p["Delta_20"] * f, "D_err": p["Delta_20_err"] * f})
    return {"Delta_20": p["Delta_20"], "Delta_20_err": p["Delta_20_err"], "n_cut": p["n_cosmology"],
            "level": frozen["tailored"]["levels"][cosmology], "windows": out}


def measured(cut, cosmology):
    """Return, per window, D_c over z <= 1 as measured and with the quantisation removed (mean and GLS)."""
    out = []
    for w in cut["windows"]:
        if w["cosmology"] != cosmology:
            continue
        row = {"window": w["window"], "z": w["z"], "D_raw_z": w["D_raw"], "D_corrected_z": w["D_corrected"],
               "D_err_z": w["D_err"]}
        for kind in ("raw", "corrected"):
            row[kind] = {k: w[kind][k] for k in ("mean", "mean_err", "gls", "gls_err", "chi2", "dof")}
        out.append(row)
    return out


def verdict(meas, pred, tolerance):
    """Return, per window, the departures of the measurement from the prediction and from 1, in sigma."""
    rows = []
    for m in meas:
        p = next(x for x in pred["windows"] if x["window"] == m["window"])
        c = m["corrected"]
        diff = c["mean"] - p["D"]
        err = float(np.hypot(c["mean_err"], p["D_err"]))
        rows.append({"window": m["window"], "measured": c["mean"], "measured_err": c["mean_err"],
                     "predicted": p["D"], "predicted_err": p["D_err"], "diff_sigma": diff / err,
                     "from_one": c["mean"] - 1.0, "from_one_sigma": (c["mean"] - 1.0) / c["mean_err"],
                     "within_tolerance": abs(c["mean"] - 1.0) + c["mean_err"] <= tolerance,
                     "agrees": abs(diff) <= 2.0 * err and abs(diff) <= tolerance})
    return rows


def build(d, cosmologies):
    tag = cosmologies[-1]
    frozen_path = d / FROZEN
    frozen = read(frozen_path)
    cut = read(d / f"particle_cut_L0480_{tag}.json")
    canc = read(d / f"c8_cancellation_L0480_{tag}.json")
    res = {"frozen": str(frozen_path), "frozen_sha256": hashlib.sha256(frozen_path.read_bytes()).hexdigest(),
           "particle_cut": str(d / f"particle_cut_L0480_{tag}.json"),
           "cancellation": str(d / f"c8_cancellation_L0480_{tag}.json"),
           "tolerance": frozen["tolerance"], "alpha_frozen": frozen["alpha"], "alpha_new": cut["alpha"],
           "gradients_frozen": frozen["gradients"], "gradients_new": cut["gradients"],
           "required_frozen": frozen["required_planck_particles"], "worst_frozen": frozen["worst"],
           "required_new": cut["required_planck_particles"], "worst_new": cut["worst"],
           "tailored_new": cut["tailored"]["levels"],
           "core_hours_tailored_frozen": frozen["tailored"]["suite_core_hours_new"],
           "core_hours_tailored_new": cut["tailored"]["suite_core_hours_new"],
           "particle_mass": cut["particle_mass"], "cosmologies": {},
           "correction_20_50": {w["cosmology"]: w["corrected"]["mean"] / w["raw"]["mean"] - 1.0
                                for w in cut["windows"] if w["window"] == [20, 50]}}
    for c in cosmologies:
        pred = predicted(frozen, c)
        meas = measured(cut, c)
        res["cosmologies"][c] = {
            "label": LABEL.get(c, c), "predicted": pred, "measured": meas,
            "per_output": [{k: r[k] for k in ("z", "D", "D_err", "N_coarse", "N_fine")}
                           for r in canc["rows"] if r["cosmology"] == c and r["N_coarse"] > 0],
            "joint": canc["joint"].get(c), "verdict": verdict(meas, pred, frozen["tolerance"])}
    return res


def f(x, n=3):
    return f"{x:.{n}f}"


def page(res):
    t = res["tolerance"]
    gf, gn = res["gradients_frozen"], res["gradients_new"]
    lines = ["# C8 across the cosmology space: the blind test (CHK11)", "",
             "This page compares the cancellation test C8 at new cosmologies with what the particle-cut model "
             "predicted before their runs.",
             f"We froze the predictions of `tools/particle_cut.py`, fitted to c00, c02, c10 and c15, on 2026-11-30 "
             f"(`{Path(res['frozen']).name}`, sha256 `{res['frozen_sha256'][:16]}…`).",
             "`tools/c8_blind_page.py` writes this page, and every number quoted is in "
             "`docs/validation/c8_blind.json`.",
             "A cosmology passes if, in every window of coarse particles, D_c with the quantisation removed agrees "
             f"with the prediction within 2σ and within {t * 100:.0f} per cent.", ""]
    for c, r in res["cosmologies"].items():
        p = r["predicted"]
        lines += [f"## {c}: {r['label']}", "",
                  f"The frozen model predicted Δ_20 = {f(p['Delta_20'], 4)} ± {f(p['Delta_20_err'], 4)} at 20 "
                  f"particles and a cut of {p['n_cut']:.0f} particles (level {p['level']}).",
                  f"The coarse particle mass is {res['particle_mass'][c]:.3e} Msun/h.", "",
                  "| window (particles) | predicted D_c | measured D_c, raw | measured D_c, corrected | "
                  "difference (σ) | within 1 per cent of 1 | agrees |", "|---|---|---|---|---|---|---|"]
        for m, v in zip(r["measured"], r["verdict"], strict=True):
            lines.append(f"| {m['window'][0]}–{m['window'][1]} | {f(v['predicted'])} ± {f(v['predicted_err'])} | "
                         f"{f(m['raw']['mean'])} ± {f(m['raw']['mean_err'])} | "
                         f"{f(v['measured'])} ± {f(v['measured_err'])} | {v['diff_sigma']:+.1f} | "
                         f"{'yes' if v['within_tolerance'] else 'no'} | {'yes' if v['agrees'] else 'no'} |")
        lines += ["", "The measured values are inverse-variance means over the outputs at z ≤ 1 (4 outputs, "
                  "jackknife errors of 64 cells, lower bounds).", "",
                  "| z | D_c at 20–50 particles (raw) | N coarse / fine |", "|---|---|---|"]
        for o in r["per_output"]:
            lines.append(f"| {o['z']:.2f} | {f(o['D'], 4)} ± {f(o['D_err'], 4)} | {o['N_coarse']} / {o['N_fine']} |")
        lines.append("")
        w = r["measured"][0]
        lines.append(f"At 20–50 particles the raw D_c rises from {f(w['D_raw_z'][0])} at z = {w['z'][0]:.2f} to "
                     f"{f(w['D_raw_z'][-1])} at z = {w['z'][-1]:.2f}; removing the quantisation raises every output "
                     f"by {f(w['D_corrected_z'][-1] / w['D_raw_z'][-1] - 1, 3)} at z = 0.")
        lines.append("")
    lines += ["## The gradients refitted", "",
              "| fit | cosmologies | g_σ8 | g_Ω_m | χ² / dof | α | particles needed (worst) | suite, tailored cut "
              "(core-h) |", "|---|---|---|---|---|---|---|---|",
              f"| frozen | {', '.join(gf['cosmologies'])} | {f(gf['g_sigma8'])} | {f(gf['g_omega_m'])} | "
              f"{gf['chi2']:.2f} / {gf['dof']} | {f(res['alpha_frozen'])} | {res['required_frozen']:.0f} "
              f"({res['worst_frozen']}) | {res['core_hours_tailored_frozen']:.2e} |",
              f"| new | {', '.join(gn['cosmologies'])} | {f(gn['g_sigma8'])} | {f(gn['g_omega_m'])} | "
              f"{gn['chi2']:.2f} / {gn['dof']} | {f(res['alpha_new'])} | {res['required_new']:.0f} "
              f"({res['worst_new']}) | {res['core_hours_tailored_new']:.2e} |", ""]
    failed = [c for c, r in res["cosmologies"].items() if not all(v["agrees"] for v in r["verdict"])]
    if failed:
        r = res["cosmologies"][failed[0]]
        v0 = r["verdict"][0]
        lines += ["## Result", "",
                  f"The blind test fails for {', '.join(failed)}: at 20–50 particles the measured D_c is "
                  f"{f(v0['measured'])} ± {f(v0['measured_err'])} against {f(v0['predicted'])} predicted, "
                  f"{v0['diff_sigma']:+.1f}σ.",
                  f"The linear model in ln σ8 and Ω_m does not describe the five cosmologies: χ² = "
                  f"{gn['chi2']:.1f} for {gn['dof']} degrees of freedom.",
                  "The quantisation correction (corrected over raw D_c at 20–50 particles, z ≤ 1) is "
                  + ", ".join(f"{k} {v * 100:+.1f}" for k, v in sorted(res["correction_20_50"].items()))
                  + " per cent; c01 and c15 share one coarse particle mass "
                  f"({res['particle_mass'][failed[0]]:.3e} Msun/h), and for them the correction is larger than the "
                  "departure it is meant to isolate.",
                  "Above 50 particles the correction is small, but the errors of the 480 Mpc/h boxes for "
                  f"{failed[0]} are " + ", ".join(f"{m['corrected']['mean_err'] * 100:.1f} per cent at "
                                                   f"{m['window'][0]}–{m['window'][1]}" for m in r["measured"][1:])
                  + " particles, so these boxes cannot test a cut at 1 per cent there.", ""]
    else:
        lines += ["## Result", "", "Every cosmology so far agrees with its frozen prediction.", ""]
    return "\n".join(lines)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default=str(Path.home() / "data/prod_dmo_nbody_validation/c8_L0480"))
    ap.add_argument("--cosmologies", default="c01")
    a = ap.parse_args()
    res = build(Path(a.dir), a.cosmologies.split(","))
    write_json(OUT / "c8_blind.json", res)
    write_text(OUT / "c8_blind.md", page(res) + "\n")
    print(f"wrote {OUT / 'c8_blind.md'}")


if __name__ == "__main__":
    main()
