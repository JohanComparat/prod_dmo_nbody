# ruff: noqa: E501
"""Write docs/validation/r1_cut.{md,json}: the particle cut of the ratio boxes (R1, D41) from runs already made.

    python tools/r1_cut_page.py [--kraken ~/data/prod_dmo_nbody/kraken-cpu] [--validation ~/data/prod_dmo_nbody_validation]

For each pair of geometries run at the same cosmologies, D = (n_c / n_c00)_coarse / (n_c / n_c00)_fine at the same
mass, from the counts of the product files (`prod_dmo_nbody.cancellation.pair_table`), per window of coarse
particles; the Poisson error is scaled by the ratio of jackknife to Poisson error measured on the cell counts of
C8 (`cancellation.calibration`).  Every number the page quotes is in the JSON.
"""
import argparse
import pickle
from pathlib import Path

import numpy as np

from prod_dmo_nbody import cancellation as C
from prod_dmo_nbody import cosmology
from prod_dmo_nbody.io.atomic import write_json, write_text
from prod_dmo_nbody.suite import spec

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "docs" / "validation"
NAME = "r1_cut"
PAIRS = (("L0480_N0188", "L0480_N0752"), ("L0480_N0752", "L0240_N0752"), ("L1334_N0315", "L0480_N0752"))
TOL_GALAXIES, TOL_CLUSTERS = 0.00157, 0.00615
"""Tolerance on dn/dM per 0.5 dex of M_200m that shifts S_8 by 0.3 sigma at every k_max, the lower edge of the
ranges 0.157-0.662 per cent (10^10.5-10^12.5 Msun/h) and 0.615-2.83 per cent (10^13.5-10^15), which span k_max and
not mass (cog-prop-wp1-feasibilty, docs/24_suite_errors.md and scripts/72_suite_redesign.py)."""


def tolerance(m):
    """Return the tolerance on dn/dM over sqrt(2) (the ratio's share) at mass `m` (Msun/h): that of the galaxy hosts
    below 10^13 Msun/h and that of the clusters above, as in the design of the feasibility study."""
    return (TOL_GALAXIES if m < 1e13 else TOL_CLUSTERS) / np.sqrt(2.0)


def geometry(g):
    """Return (box in Mpc/h, N) of a geometry name such as L0480_N0188."""
    a, b = g.split("_")
    return float(a[1:]), int(b[1:])


def counts_of(kraken, g):
    """Return {cosmology: product_counts} of the runs of geometry `g` found under `kraken`/runs."""
    out = {}
    for d in sorted((Path(kraken) / "runs").glob(f"c??_{g}/products")):
        if any(d.glob("out_*.h5")):
            out[d.parent.name[:3]] = C.product_counts(d)
    return out


MIN_HALOES = 100
"""Haloes a window needs in both geometries, summed over the outputs, to enter the comparison."""
DEFAULT_CUT = 200
"""The cut of D41 where the errors do not resolve the tolerance: the mass shift of 200-500 particles is
Delta ln M = 0.009 +- 0.009 (cog-prop-wp1-feasibilty, docs/19_hmf_resolution.md)."""


def usable(j):
    """Return True for a joint D with a mass and at least MIN_HALOES haloes in each geometry."""
    return j["mass"] is not None and min(j["N_coarse"], j["N_fine"]) >= MIN_HALOES


def verdict(j):
    """Return (passes, resolved) of a joint D: |D - 1| within the tolerance plus 2 sigma, and sigma within it."""
    t = j["tolerance"]
    return bool(abs(j["D"] - 1.0) <= t + 2.0 * j["D_err"]), bool(j["D_err"] <= t)


def measure(kraken, validation):
    cos = {c["id"]: c for c in spec.load(ROOT / "suite" / "suite.yaml")["cosmologies"]}
    cnt = pickle.loads((Path(validation) / "c8_L0480" / "particle_cut_L0480.counts.pkl").read_bytes())
    scale = C.calibration(cnt)
    cache, pairs = {}, []
    for gc, gf in PAIRS:
        for g in (gc, gf):
            cache.setdefault(g, counts_of(kraken, g))
        box, n = geometry(gc)
        mp = {c: float(cosmology.particle_mass(box, n, cos[c]["omega_m"])) for c in cache[gc]}
        t = C.pair_table(cache[gc], cache[gf], mp, scale=scale)
        for j in t["joint"]:
            lo = C.MASS_EDGES[:-1][C.window_bins(mp[j["cosmology"]], j["window"])]
            j["mass"] = float(np.sqrt(lo.min() * lo.max() * 10 ** 0.1)) if lo.size else None
            j["tolerance"] = tolerance(j["mass"]) if j["mass"] else None
            j["passes"], j["resolved"] = verdict(j) if j["mass"] else (None, None)
        pairs.append({"coarse": gc, "fine": gf, "cosmologies": sorted(set(cache[gc]) & set(cache[gf]) - {"c00"}),
                      "joint": t["joint"], "rows": t["rows"]})
    summary = []
    same = [q for q in pairs if geometry(q["coarse"])[0] == geometry(q["fine"])[0]]
    for w in C.WINDOWS:
        js = [j for q in same for j in q["joint"] if tuple(j["window"]) == w and usable(j)]
        if js:
            summary.append({"window": list(w), "n": len(js), "passes": sum(bool(j["passes"]) for j in js),
                            "resolved": sum(bool(j["resolved"]) for j in js),
                            "max_dev": float(max(abs(j["D"] - 1) for j in js)),
                            "median_err": float(np.median([j["D_err"] for j in js])),
                            "median_tol": float(np.median([j["tolerance"] for j in js])),
                            "failed": [j["cosmology"] for j in js if not j["passes"]]})
    floors = []
    for q in pairs:
        if q in same:
            continue
        top = [j for j in q["joint"] if usable(j)]
        w = max((tuple(j["window"]) for j in top), default=None)
        js = [j for j in top if tuple(j["window"]) == w]
        if js:
            floors.append({"coarse": q["coarse"], "fine": q["fine"], "window": list(w), "n": len(js),
                           "rms_dev": float(np.sqrt(np.mean([(j["D"] - 1) ** 2 for j in js]))),
                           "median_err": float(np.median([j["D_err"] for j in js]))})
    passed = next((t["window"] for t in summary if t["passes"] == t["n"]), None)
    resolved = next((t["window"] for t in summary if t["passes"] == t["n"] and t["resolved"] == t["n"]), None)
    return {"scale": {f"{w[0]:g}-{w[1]:g}": v for w, v in scale.items()}, "pairs": pairs, "summary": summary,
            "floors": floors, "first_passed": passed, "first_resolved": resolved,
            "n_cut": resolved[0] if resolved else DEFAULT_CUT}


def page(res):
    pc = lambda x: f"{100 * x:+.1f}"  # noqa: E731
    L = ["# The particle cut of the ratio boxes (R1)", "",
         "This page measures, from runs already made, how many particles a halo of a ratio box needs for the ratio of its mass function to that of c00 to equal the ratio at higher resolution.",
         "It is the test of D41 in `PLAN.md`: the cut is the lowest window of coarse particles in which every cosmology agrees within the tolerance on dn/dM over √2, and the errors resolve that tolerance.",
         "`tools/r1_cut_page.py` writes it, and every number quoted is in `docs/validation/r1_cut.json`.", "",
         "## Method", "",
         "For two geometries run at the same cosmologies we take, at the same mass M_200m and output, D = (n_c / n_c00) in the coarse geometry over (n_c / n_c00) in the fine one, from the counts of distinct haloes in the product files (bins of 0.1 dex).",
         "The windows count the particles of the coarse geometry at the bin centre, with the particle mass of each cosmology.",
         "Each ratio keeps the phases of its geometry, which cancels part of the sample variance; we scale the Poisson error of D by the ratio of the jackknife error (64 cells) to the Poisson error measured on the C8 pairs at 480 Mpc/h (c02 and c10 against c00, z ≤ 1): "
         + ", ".join(f"{k} particles {v:.2f}" for k, v in res["scale"].items()) + ".",
         "D is the inverse-variance mean over the outputs at z ≤ 1, whose error ignores the correlation of the outputs and is a lower bound.",
         "Below 50 particles the quantisation of the halo mass in particles differs between cosmologies, which the C8 page removes and this page does not.", "",
         "## Pairs of geometries", ""]
    for p in res["pairs"]:
        L += [f"### {p['coarse']} against {p['fine']}", "",
              f"Cosmologies: {', '.join(p['cosmologies'])}.", "",
              "| cosmology | window (particles) | M_200m (Msun/h) | N coarse | D − 1 (%) | error (%) | tolerance (%) | within |",
              "|---|---|---|---|---|---|---|---|"]
        for j in p["joint"]:
            if not usable(j):
                continue
            ok = "yes" if j["passes"] else "no"
            L.append(f"| {j['cosmology']} | {j['window'][0]:g}–{j['window'][1]:g} | {j['mass']:.2e} | {j['N_coarse']} | "
                     f"{pc(j['D'] - 1)} | {100 * j['D_err']:.1f} | {100 * j['tolerance']:.2f} | {ok} |")
        L.append("")
    L += ["## Resolution: the same box at two resolutions", "",
          "Only the pairs of one box at two resolutions isolate the particle number: the fine run has the same phases and the same volume, and the jackknife of C8 calibrates the error.",
          f"Over their cosmologies with at least {MIN_HALOES} haloes in each geometry, at z ≤ 1:", "",
          "| window (particles) | cases | within the tolerance plus 2σ | error below the tolerance | largest abs(D − 1) (%) | median error (%) | median tolerance (%) | outside |",
          "|---|---|---|---|---|---|---|---|"]
    for t in res["summary"]:
        L.append(f"| {t['window'][0]:g}–{t['window'][1]:g} | {t['n']} | {t['passes']} | {t['resolved']} | "
                 f"{100 * t['max_dev']:.1f} | {100 * t['median_err']:.1f} | {100 * t['median_tol']:.2f} | {', '.join(t['failed']) or '–'} |")
    L += ["", "## Two boxes of different volume", "",
          "A pair of two boxes also compares their volumes and phases; at the highest window, where the particle number no longer matters, D departs from 1 by:", "",
          "| pair | window (particles) | cosmologies | rms of D − 1 (%) | median error (%) |", "|---|---|---|---|---|"]
    for f in res["floors"]:
        L.append(f"| {f['coarse']} against {f['fine']} | {f['window'][0]:g}–{f['window'][1]:g} | {f['n']} | {100 * f['rms_dev']:.1f} | {100 * f['median_err']:.1f} |")
    ratios = ", ".join(f"{f['rms_dev'] / f['median_err']:.1f} times its error for {f['coarse']} against {f['fine']} ({f['n']} cosmologies)" for f in res["floors"])
    L += ["", f"This floor is {ratios}; the result therefore rests on the pairs of one box.", "",
          "## Result", ""]
    if res["first_passed"]:
        L.append(f"Every cosmology of the pairs of one box agrees within the tolerance plus 2σ from {res['first_passed'][0]:g} particles.")
    if res["first_resolved"]:
        L.append(f"From {res['first_resolved'][0]:g} particles the errors also resolve the tolerance, which fixes the cut there.")
    else:
        L.append("In no window do the errors resolve the tolerance, so these runs bound the cut without fixing it at the tolerance.")
        L.append(f"D41 then sets the cut at {DEFAULT_CUT} particles, where the mass shift measured in the feasibility study is Δ ln M = 0.009 ± 0.009.")
    return "\n".join(L) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--kraken", default=str(Path.home() / "data" / "prod_dmo_nbody" / "kraken-cpu"))
    ap.add_argument("--validation", default=str(Path.home() / "data" / "prod_dmo_nbody_validation"))
    a = ap.parse_args(argv)
    res = measure(a.kraken, a.validation)
    write_json(OUT / f"{NAME}.json", res)
    write_text(OUT / f"{NAME}.md", page(res))
    print(f"wrote {OUT / NAME}.md")
    return res


if __name__ == "__main__":
    main()
