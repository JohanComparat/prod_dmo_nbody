# ruff: noqa: E501
"""Write docs/validation/error_budget.{md,json}: the errors of the frozen suite against the tolerance at the particle cut of the ratio boxes (R1, proposal 4 of D41).

    python tools/error_budget_page.py [--feasibility ~/software/cog-prop-wp1-feasibilty]

The formulas are those of the feasibility study (`prod_dmo_nbody.suite.errors`, from its scripts/70), applied to
the 17 geometries of D30 at Planck and z = 0.248, with the ratio boxes entering a window above 20 particles
(D30), 100 and 200 (D41) for b and dn/dM, and to the geometries of D44 in `suite/suite.yaml` at 200.  Every number the page quotes is in the JSON.
"""
import argparse
import json
from pathlib import Path

import numpy as np

from prod_dmo_nbody import cosmology, linear
from prod_dmo_nbody.io.atomic import write_json, write_text
from prod_dmo_nbody.suite import errors as E
from prod_dmo_nbody.suite import geometry as G
from prod_dmo_nbody.suite import spec

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "docs" / "validation"
NAME = "error_budget"
A_UCHUU = 0.80122
"""Scale factor of the feasibility's error budget (z = 0.248)."""
LOG10M = np.round(np.arange(9.75, 15.76, 0.05), 2)
CASES = (("D30", 20), ("D30", 100), ("D30", 200), ("D44", 200))
"""(geometries, particle cut of the ratio boxes): those of D30 at the cut of their design and at those of D41, and the suite of D44."""
TOL = {"b": [((10.5, 13.0), (0.193, 0.451), "galaxy hosts")],
       "dn/dM": [((10.5, 12.5), (0.157, 0.662), "galaxy hosts"), ((13.5, 15.0), (0.615, 2.83), "clusters")],
       "c": [((12.0, 15.0), (0.983, 4.23), "")]}
"""Tolerance per 0.5 dex (per cent) that shifts S_8 by 0.3 sigma, constant over each mass range: its lower edge holds
at every k_max, its upper edge at the most lenient (feasibility docs/24_suite_errors.md; fig_gap_wp1_wp2 of paper I)."""


def theory(cos):
    """Return (windows, k, P) at z = 0.248 for the cosmology `cos`: abundance and bias of Tinker08 and Tinker10."""
    from colossus.cosmology import cosmology as cc
    from colossus.lss import bias, mass_function
    z = 1.0 / A_UCHUU - 1.0
    c = cc.setCosmology("pdn_budget", {"flat": True, "H0": 100 * cos["h"], "Om0": cos["omega_m"], "Ob0": cos["omega_b"],
                                       "sigma8": cos["sigma8"], "ns": cos["n_s"], "relspecies": False}, persistence="")
    win = []
    for m in LOG10M:
        lnm = np.log(10.0) * np.linspace(m - E.HALF_DEX, m + E.HALF_DEX, 51)
        dn = mass_function.massFunction(np.exp(lnm), z, mdef="200m", model="tinker08", q_out="dndlnM")
        n = np.trapezoid(dn, lnm)
        win.append((n, np.trapezoid(dn * bias.haloBias(np.exp(lnm), z, mdef="200m", model="tinker10"), lnm) / n))
    lp = linear.camb_power(cos)
    pk = np.asarray(lp.pk) * (c.growthFactor(z) / c.growthFactor(0.0)) ** 2
    return np.array(win), np.asarray(lp.k), pk


def summarise(tot):
    """Return, per quantity and mass range, the worst total, its mass, the windows above each edge of the tolerance and those unresolved."""
    out = []
    for q, rows in TOL.items():
        for rng, tl, lab in rows:
            sel = (LOG10M >= rng[0]) & (LOG10M <= rng[1])
            e = 100 * tot[q][sel]
            m = LOG10M[sel]
            fin = np.isfinite(e)
            over = [float(x) for x, v in zip(m, e, strict=True) if np.isfinite(v) and v > tl[0]]
            over_hi = [float(x) for x, v in zip(m, e, strict=True) if np.isfinite(v) and v > tl[1]]
            i = int(np.argmax(np.where(fin, e, -1))) if fin.any() else None
            out.append({"quantity": q, "range": lab, "log10M": list(rng), "tolerance": list(tl),
                        "worst": float(e[i]) if i is not None else None, "worst_at": float(m[i]) if i is not None else None,
                        "within_lower_edge": bool(fin.all() and e.max() <= tl[0]),
                        "over_tolerance": over, "over_upper_edge": over_hi, "unresolved": [float(x) for x in m[~fin]]})
    return out


def coverage(geoms, cos, n_cut):
    """Return the windows (lower and upper centre, log10 M) that each ratio geometry still serves for dn/dM and b at `n_cut`."""
    out = []
    for g in geoms:
        if g["set"] != "ratio":
            continue
        mp = float(cosmology.particle_mass(g["box"], g["N"], cos["omega_m"]))
        row = {"geometry": g["name"], "particle_mass": mp, "mass_cut": n_cut * mp}
        for w in g["masses"]:
            if w["quantity"] in ("dn/dM", "b"):
                lo = w["log10M"][0] - E.HALF_DEX
                row[w["quantity"]] = {"windows": w["log10M"], "first_kept": max(w["log10M"][0], round(np.log10(n_cut * mp) + E.HALF_DEX, 2)),
                                      "lower_edge_particles": 10 ** lo / mp}
        out.append(row)
    return out


def measure(feasibility):
    suite = spec.load(ROOT / "suite" / "suite.yaml")
    cos = {c["id"]: c for c in suite["cosmologies"]}["c00"]
    sets = {"D30": [{"name": g.name, "set": g.set, "box": g.box, "N": g.n, "masses": list(g.masses)} for g in G.geometries(d30=True)],
            "D44": suite["geometries"]}
    feas = Path(feasibility) / "results"
    budget = json.loads((feas / "33_error_budget.json").read_text())["per_mass"]
    slnc = np.interp(LOG10M, [float(k) for k in budget], [v["sigma_lnc"] for v in budget.values()])
    win, k, pk = theory(cos)
    res = {"z": 1.0 / A_UCHUU - 1.0, "mdef": "200m", "s": E.S_DESIGN, "log10M": LOG10M.tolist(), "cuts": {}}
    pct = lambda d: {q: [None if not np.isfinite(x) else float(100 * x) for x in d[q]] for q in E.QUANTITIES}  # noqa: E731
    for name, n_cut in CASES:
        geoms = sets[name]
        boxes = [(g, float(cosmology.particle_mass(g["box"], g["N"], cos["omega_m"]))) for g in geoms]
        boxes = [(g, mp, E.large_scale_sum(g["box"], k, pk)) for g, mp in boxes]
        ref = [E.box_errors(g["box"], mp, E.REFERENCE_CUTS, LOG10M, win, slnc, sp) for g, mp, sp in boxes if g["set"] == "reference"]
        rat = [E.box_errors(g["box"], mp, E.ratio_cuts(n_cut), LOG10M, win, slnc, sp) for g, mp, sp in boxes if g["set"] == "ratio"]
        r, t, tot = E.suite_errors(ref, rat)
        res["cuts"][f"{name}, {n_cut}"] = {"geometries": name, "cut": n_cut, "reference": pct(r), "ratio": pct(t), "total": pct(tot),
                                           "summary": summarise(tot), "coverage": coverage(geoms, cos, n_cut)}
    f70 = json.loads((feas / "70_suite_errors.json").read_text())["summary"]
    res["feasibility_amended"] = {k.removeprefix("amended: "): v["worst_total_percent"] for k, v in f70.items() if k.startswith("amended")}
    return res


def page(res):
    L = ["# The error budget of the suite at the particle cut (R1)", "",
         "This page gives the statistical errors of the frozen suite on b, dn/dM and c per 0.5 dex of M_200m, against the tolerance of the halo layer, when the ratio boxes contribute b and dn/dM only above a particle cut.",
         "It is proposal 4 of D41 in `PLAN.md`: the cut is 200 particles (`docs/validation/r1_cut.md`), in place of the 20 particles for which the boxes of D30 were sized; D44 then replaced seven ratio boxes to keep their windows at that cut.",
         "`tools/error_budget_page.py` writes it, and every number quoted is in `docs/validation/error_budget.json`.", "",
         "## Method", "",
         "The formulas are those of the feasibility study (`docs/24_suite_errors.md`), in `prod_dmo_nbody.suite.errors`: Poisson for dn/dM, the large-scale modes to 0.1 h/Mpc for b, and σ_ln c over the square root of the haloes for c.",
         f"We apply them to the 17 geometries of D30 and to those of D44 in `suite/suite.yaml`, at Planck and z = {res['z']:.3f}, with the abundance of Tinker et al. (2008), the bias of Tinker et al. (2010) and the CAMB spectrum of c00.",
         "A reference box enters a window at 500 particles at its lower edge for dn/dM, 200 for b and 2 000 for c.",
         f"A ratio box enters at the cut for dn/dM and b and at 2 000 for c; a same-phase ratio keeps s = {res['s']} of the noise of two independent boxes.",
         "The error of one cosmology is the reference and the ratio added in quadrature; a window that no ratio box resolves has no ratio to Planck and counts as unresolved.",
         "The tolerance is the error per 0.5 dex that shifts S_8 by 0.3σ, constant over each mass range; its lower edge holds at every k_max and is the requirement, its upper edge holds at the most lenient k_max only.", ""]
    f = res["feasibility_amended"]
    s20 = {(t["quantity"], t["range"]): t for t in res["cuts"]["D30, 20"]["summary"]}
    L += ["## The check at 20 particles", "",
          "At 20 particles, the cut of their design, the geometries of D30 give the worst errors "
          + ", ".join(f"{s20[(q, lab)]['worst']:.2f} per cent on {q}{' (' + lab + ')' if lab else ''}" for (q, lab) in s20)
          + ", against " + ", ".join(f"{v:.2f}" for v in f.values()) + " per cent in the feasibility study (its amended boxes before rounding).", ""]
    L += ["## The errors at each cut", "",
          "| geometries, cut (particles) | quantity | mass range (log10 M) | tolerance (%) | worst error (%) | at log10 M | windows above the lower edge | above the upper edge | windows unresolved |",
          "|---|---|---|---|---|---|---|---|---|"]
    rng = lambda xs: f"{min(xs):.2f}–{max(xs):.2f} ({len(xs)})" if xs else "–"  # noqa: E731
    for c, v in res["cuts"].items():
        for t in v["summary"]:
            w = "–" if t["worst"] is None else f"{t['worst']:.2f}"
            a = "–" if t["worst_at"] is None else f"{t['worst_at']:.2f}"
            L.append(f"| {c} | {t['quantity']} | {t['log10M'][0]}–{t['log10M'][1]} | {t['tolerance'][0]}–{t['tolerance'][1]} | {w} | {a} | {rng(t['over_tolerance'])} | {rng(t['over_upper_edge'])} | {rng(t['unresolved'])} |")
    L += ["", "Windows are 0.5 dex wide with centres every 0.05 dex; the brackets give their number.", "",
          "## What each ratio box keeps at 200 particles", "",
          "The windows are those of D30; the geometries of D44 replace seven ratio boxes of D30 (`PLAN.md`, `docs/validation/ratio_variants.md`).", "",
          "| geometries | geometry | particle mass (Msun/h) | 200 particles (Msun/h) | dn/dM windows (designed) | first kept | b windows (designed) | first kept |",
          "|---|---|---|---|---|---|---|---|"]
    for row in [dict(r, set="D30") for r in res["cuts"]["D30, 200"]["coverage"]] + [dict(r, set="D44") for r in res["cuts"]["D44, 200"]["coverage"]]:
        cells = []
        for q in ("dn/dM", "b"):
            if q in row:
                w = row[q]
                kept = f"{w['first_kept']:.2f}" if w["first_kept"] <= w["windows"][1] else "none"
                cells += [f"{w['windows'][0]}–{w['windows'][1]}", kept]
            else:
                cells += ["–", "–"]
        L.append(f"| {row['set']} | {row['geometry']} | {row['particle_mass']:.2e} | {row['mass_cut']:.2e} | " + " | ".join(cells) + " |")
    L += ["", "## Result", ""]
    for c in ("D30, 100", "D30, 200", "D44, 200"):
        g, n = res["cuts"][c]["geometries"], res["cuts"][c]["cut"]
        head = f"With the geometries of {g} at {n} particles the suite"
        bad = [t for t in res["cuts"][c]["summary"] if t["over_tolerance"] or t["unresolved"]]
        if not bad:
            L.append(f"{head} stays within the tolerance in every window.")
            continue
        parts = []
        for t in bad:
            lab = f"{t['quantity']}{' (' + t['range'] + ')' if t['range'] else ''}"
            bits = []
            if t["over_tolerance"]:
                bits.append(f"{len(t['over_tolerance'])} windows above the lower edge of the tolerance ({t['tolerance'][0]} per cent) at log10 M = {rng(t['over_tolerance']).split(' (')[0]}, worst {t['worst']:.2f} per cent at {t['worst_at']:.2f}")
            if t["unresolved"]:
                bits.append(f"{len(t['unresolved'])} windows without a ratio box at log10 M = {rng(t['unresolved']).split(' (')[0]}")
            parts.append(f"{lab}: " + "; ".join(bits))
        L.append(f"{head} misses the tolerance on " + "; on ".join(parts) + ".")
        hi = [t for t in res["cuts"][c]["summary"] if t["over_upper_edge"]]
        L.append(f"The resolved windows {'all ' if not hi else ''}stay within the upper edge of the tolerance, which holds at the most lenient k_max only"
                 + ("." if not hi else f", except on {', '.join(t['quantity'] for t in hi)}."))
    return "\n".join(L) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--feasibility", default=str(Path.home() / "software" / "cog-prop-wp1-feasibilty"))
    a = ap.parse_args(argv)
    res = measure(a.feasibility)
    write_json(OUT / f"{NAME}.json", res)
    write_text(OUT / f"{NAME}.md", page(res))
    print(f"wrote {OUT / NAME}.md")
    return res


if __name__ == "__main__":
    main()
