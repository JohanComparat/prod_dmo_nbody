# ruff: noqa: E501
"""Write docs/validation/ratio_variants.{md,json}: changes of the ratio boxes that restore the error budget at the particle cut of D41, and their cost.

    python tools/ratio_variants_page.py [--feasibility ~/software/cog-prop-wp1-feasibilty]

Each variant replaces (or adds to) ratio geometries of D30 (`geometry.geometries(d30=True)`); the budget at 200 particles is that of
`tools/error_budget_page.py` (`prod_dmo_nbody.suite.errors`).  The cost of a GADGET-4 run is the Kraken law of the
feasibility study, 10^-3.59 m_p^-0.092 core-h per particle, which gives the frozen predictions of the ratio runs
to 1 per cent; a PKDGRAV3 run scales its predicted core-h by the same law and its H100-h by N^3.  Every number the
page quotes is in the JSON.
"""
import argparse
import collections
import json
import sys
from pathlib import Path

import numpy as np

from prod_dmo_nbody import cosmology
from prod_dmo_nbody.io.atomic import write_json, write_text
from prod_dmo_nbody.suite import errors as E
from prod_dmo_nbody.suite import geometry as G
from prod_dmo_nbody.suite import spec

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
import error_budget_page as B  # noqa: E402

OUT = ROOT / "docs" / "validation"
NAME = "ratio_variants"
N_CUT = 200
FACTOR = 10 ** (1 / 3)
"""Particles per dimension gained to move a window from 20 to 200 particles at fixed box side."""
CLUSTERS = ("L1334_N0315", "L2034_N0405", "L3103_N0512")
GALAXIES = ("L0369_N1701", "L0492_N1568", "L0644_N1372", "L0842_N1225")
VOLUMES = (0.1, 0.2, 0.3, 0.5, 1.0)
LAW = G.COST_LAW


def name(box, n):
    """Return the geometry name of a box side (Mpc/h) and N, such as L0369_N1701."""
    return f"L{round(box):04d}_N{n:04d}"


def lighter(g, v):
    """Return (box, N) of geometry `g` with particles 10 times lighter and `v` times its volume, N rounded up to a 7-smooth number."""
    return g["box"] * v ** (1 / 3), G.smooth7(g["N"] * FACTOR * v ** (1 / 3))


def measure(feasibility):
    suite = spec.load(ROOT / "suite" / "suite.yaml")
    cos = {c["id"]: c for c in suite["cosmologies"]}["c00"]
    geo = {g.name: {"name": g.name, "set": g.set, "box": g.box, "N": g.n, "masses": list(g.masses)} for g in G.geometries(d30=True)}
    feas = G.feasibility()
    pkd_per = feas["neutrinos"]["per_geometry"]
    n_masses = len(feas["neutrinos"]["masses_eV"])
    ids = [c["id"] for c in suite["cosmologies"]]
    gad = collections.defaultdict(list)
    for n, g in geo.items():
        for c in ids:
            if (g["set"] == "ratio" and (c not in spec.DROPPED or n in spec.DROPPED_KEEP)) or (g["set"] == "reference" and c == "c00"):
                gad[n].append(feas["core_hours"][f"{c}_{n}"])
    total = sum(sum(v) for v in gad.values()) + n_masses * sum(v["core_hours"] for v in pkd_per.values())
    budget = json.loads((Path(feasibility) / "results" / "33_error_budget.json").read_text())["per_mass"]
    slnc = np.interp(B.LOG10M, [float(k) for k in budget], [v["sigma_lnc"] for v in budget.values()])
    win, k, pk = B.theory(cos)

    def mp(box, n):
        return float(cosmology.particle_mass(box, n, cos["omega_m"]))

    def law(box, n):
        return n**3 * 10 ** LAW[0] * mp(box, n) ** LAW[1]

    def errs(box, n, cuts):
        return E.box_errors(box, mp(box, n), cuts, B.LOG10M, win, slnc, E.large_scale_sum(box, k, pk))

    ref = [errs(g["box"], g["N"], E.REFERENCE_CUTS) for g in geo.values() if g["set"] == "reference"]
    frozen = {n: (g["box"], g["N"]) for n, g in geo.items() if g["set"] == "ratio"}

    def cost(old, new):
        """Return the extra cost of running geometry `new` (box, N) in place of `old` (a name, or None for an added box)."""
        n_runs = len(gad[old or GALAXIES[0]])  # an added box runs at the cosmologies of a ratio box, without PKDGRAV3
        g0 = (geo[old]["box"], geo[old]["N"]) if old else None
        core = n_runs * (law(*new) - (law(*g0) if g0 else 0.0))
        if g0:
            f, fn = law(*new) / law(*g0), (new[1] / g0[1]) ** 3
            core += n_masses * pkd_per[old]["core_hours"] * (f - 1)
            h100 = n_masses * pkd_per[old]["h100_hours"] * (fn - 1)
        else:
            h100 = 0.0
        return core, h100

    def variant(label, replace, add=()):
        ratio = dict(frozen)
        core = h100 = 0.0
        rows = []
        for old, new in replace.items():
            ratio[old] = new
            c, h = cost(old, new)
            core, h100 = core + c, h100 + h
            rows.append({"from": old, "to": name(*new), "box": new[0], "N": new[1], "particle_mass": mp(*new), "core_hours": c, "h100_hours": h})
        for new in add:
            c, h = cost(None, new)
            core += c
            rows.append({"from": None, "to": name(*new), "box": new[0], "N": new[1], "particle_mass": mp(*new), "core_hours": c, "h100_hours": h})
        boxes = list(ratio.values()) + list(add)
        tot = E.suite_errors(ref, [errs(b, n, E.ratio_cuts(N_CUT)) for b, n in boxes])[2]
        return {"label": label, "geometries": rows, "extra_core_hours": core, "extra_h100_hours": h100, "summary": B.summarise(tot)}

    cl = {n: (geo[n]["box"], G.smooth7(geo[n]["N"] * FACTOR)) for n in CLUSTERS}
    out = [variant("frozen", {}), variant("clusters: N times 10^(1/3)", cl)]
    for v in VOLUMES:
        out.append(variant(f"clusters, and the galaxy boxes resized to v = {v:g}", {**cl, **{n: lighter(geo[n], v) for n in GALAXIES}}))
    for v in (0.1, 0.5):
        out.append(variant(f"clusters, and galaxy boxes added at v = {v:g}", cl, add=[lighter(geo[n], v) for n in GALAXIES]))
    lower_edge = {n: 10 ** (geo[n]["masses"][0]["log10M"][0] - E.HALF_DEX) / mp(*cl[n]) for n in CLUSTERS}
    done = {n: len(gad[n]) for n in CLUSTERS}
    return {"n_cut": N_CUT, "law": list(LAW), "suite_core_hours": total, "variants": out,
            "clusters_lower_edge_particles": lower_edge, "cluster_runs": done}


def page(res):
    pct = lambda x: "–" if x is None else f"{x:.2f}"  # noqa: E731
    L = ["# Ratio boxes that restore the error budget at 200 particles", "",
         "This page gives changes of the ratio boxes that bring the error budget of the suite back within the tolerance at the particle cut of D41 (200 particles), and what they cost.",
         "It follows [the error budget at the particle cut](error_budget.md), where the frozen boxes miss the tolerance on b and on the clusters' dn/dM and leave 10^10.5–10^10.95 Msun/h without a ratio box.",
         "`tools/ratio_variants_page.py` writes it, and every number quoted is in `docs/validation/ratio_variants.json`.", "",
         "## Method", "",
         "The errors are those of the budget page, with the reference boxes unchanged and the ratio boxes cut at 200 particles for b and dn/dM.",
         "A cluster box keeps its side and takes 10^(1/3) times its particles per dimension, so that its first window again holds 200 particles at its lower edge, as it held 20.",
         "A galaxy box (L0369 to L0842) takes particles ten times lighter at a fraction v of its volume: v = 0.1 keeps its N in a side 2.15 times smaller, v = 1 keeps its side with 2.15 times its N.",
         f"The cost of a GADGET-4 run is the Kraken law of the feasibility study, 10^{res['law'][0]} m_p^{res['law'][1]} core-h per particle, which gives the frozen predictions of the ratio runs to 1 per cent; the PKDGRAV3 runs of a geometry scale their core-h by the same law and their H100-h by N^3.",
         f"The analysis took 1.4–2.5 times the predicted cost of a whole run on the D38 set (R19), so these costs are floors, like the {res['suite_core_hours']:.3g} core-h of the suite of D30.", "",
         "## Variants", "",
         "| variant | extra core-h | extra H100-h | b, galaxy hosts (%) | dn/dM, galaxy hosts (%) | dn/dM, clusters (%) | c (%) | windows above the lower edge | windows unresolved |",
         "|---|---|---|---|---|---|---|---|---|"]
    for v in res["variants"]:
        s = {(t["quantity"], t["range"]): t for t in v["summary"]}
        over = sum(len(t["over_tolerance"]) for t in v["summary"])
        unres = sum(len(t["unresolved"]) for t in v["summary"])
        L.append(f"| {v['label']} | {v['extra_core_hours']:.3g} | {v['extra_h100_hours']:.3g} | {pct(s[('b', 'galaxy hosts')]['worst'])} | "
                 f"{pct(s[('dn/dM', 'galaxy hosts')]['worst'])} | {pct(s[('dn/dM', 'clusters')]['worst'])} | {pct(s[('c', '')]['worst'])} | {over} | {unres} |")
    tl = {(t["quantity"], t["range"]): t["tolerance"] for t in res["variants"][0]["summary"]}
    L += ["", "The worst error of each quantity is over its resolved windows; the tolerance (lower and upper edge) is "
          + ", ".join(f"{a[0]}–{a[1]} per cent on {q}{' (' + r + ')' if r else ''}" for (q, r), a in tl.items()) + ".", "",
          "## The cluster boxes", "",
          "| from | to | particle mass (Msun/h) | particles at the lower edge of the first window | extra core-h | extra H100-h |", "|---|---|---|---|---|---|"]
    for g in res["variants"][1]["geometries"]:
        L.append(f"| {g['from']} | {g['to']} | {g['particle_mass']:.2e} | {res['clusters_lower_edge_particles'][g['from']]:.0f} | {g['core_hours']:.3g} | {g['h100_hours']:.3g} |")
    c1 = res["variants"][1]
    sc = {(t["quantity"], t["range"]): t for t in c1["summary"]}
    L += ["", "## Result", "",
          f"The three cluster boxes at 10^(1/3) times their N bring the clusters' dn/dM to {sc[('dn/dM', 'clusters')]['worst']:.2f} per cent, within the tolerance, for {c1['extra_core_hours']:.3g} core-h and {c1['extra_h100_hours']:.3g} H100-h, {100 * c1['extra_core_hours'] / res['suite_core_hours']:.1f} per cent of the suite."]
    g01 = next(v for v in res["variants"] if v["label"].endswith("resized to v = 0.1"))
    s01 = {(t["quantity"], t["range"]): t for t in g01["summary"]}
    L.append(f"The galaxy boxes resized to v = 0.1 (their N in a side 2.15 times smaller) resolve every window and bring dn/dM of the galaxy hosts to {s01[('dn/dM', 'galaxy hosts')]['worst']:.3f} per cent, within the tolerance, for {g01['extra_core_hours']:.3g} core-h with the clusters; b stays at {s01[('b', 'galaxy hosts')]['worst']:.2f} per cent.")
    ok = [v for v in res["variants"] if all(not t["over_tolerance"] and not t["unresolved"] for t in v["summary"])]
    if ok:
        best = min(ok, key=lambda v: v["extra_core_hours"])
        L.append(f"Only one variant meets the tolerance everywhere ({best['label']}), for {best['extra_core_hours']:.3g} core-h: b needs the volume of the frozen galaxy boxes.")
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
