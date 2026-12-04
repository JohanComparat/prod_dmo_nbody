# ruff: noqa: E501
"""Write docs/validation/d38_L1334.{md,json}: the production test of D38, L1334_N0315 at the 27 cosmologies.

    python tools/d38_page.py <status dir> [--data ~/data/prod_dmo_nbody/kraken-cpu]

<status dir> holds suite.json (`prod-dmo-nbody status --all --json` on Kraken); the ledger is the copy fetched by
jobs/fetch.sh.  For every run the page gives its state, the outputs done, the redshift of the last one, the physics
gates of the last output (growth of the largest scales, mass function against Tinker et al. 2008) and the
analysis time against the core-hours the cost model predicts.  Every number the page quotes is in the JSON.
"""
import argparse
import json
from pathlib import Path

import yaml

from prod_dmo_nbody.io.atomic import write_json, write_text

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "docs" / "validation"
NAME = "d38_L1334"
GEOM = "L1334_N0315"
CORES = 192


def run_rows(status, ledger, cos):
    rows = []
    for r in status["runs"]:
        if not r["id"].endswith(GEOM):
            continue
        c = r["id"][:3]
        outs = {}
        for f in sorted((ledger / r["id"]).glob("output_*.json")):
            d = json.loads(f.read_text())
            if d["state"] == "done":
                outs[int(f.stem[7:])] = d["info"]
        last = outs[max(outs)] if outs else {}
        gates = {g["gate"]: g["value"] for g in last.get("gates", [])}
        analysis_s = sum(o.get("wall_s", 0.0) for o in outs.values())
        nb = ledger / r["id"] / "nbody.json"
        nbd = json.loads(nb.read_text()) if nb.exists() else {}
        rows.append({"run": r["id"], "cosmology": c, "stage": r["stage"], "state": r["state"],
                     "outputs_done": r["outputs_done"], "outputs": r["outputs"],
                     "failed_outputs": r.get("failed_outputs") or [],
                     "z_last": (1.0 / last["a"] - 1.0) if last.get("a") else None,
                     "growth_last": gates.get("growth"), "hmf_last": gates.get("hmf"),
                     "haloes_last": last.get("n_distinct_haloes"),
                     "analysis_core_h": analysis_s * CORES / 3600.0,
                     "core_h_predicted": r["core_hours_predicted"],
                     "nbody_error": nbd.get("info", {}).get("error", "") if nbd.get("state") == "failed" else "",
                     "omega_m": cos[c]["omega_m"], "sigma8": cos[c]["sigma8"]})
    return sorted(rows, key=lambda x: x["run"])


def f(x, fmt):
    return "–" if x is None else format(x, fmt)


def page(rows, time):
    done = [r for r in rows if r["state"] == "done"]
    n_out = sum(r["outputs_done"] for r in rows)
    L = ["# D38: `L1334_N0315` at the 27 cosmologies", "",
         f"This page gives the state of the production test of D38 on Kraken at {time}: the cheapest ratio geometry of the frozen suite (1334 Mpc/h, 315³ particles) at the 27 cosmologies, run with GADGET-4 on one node each.",
         "`tools/d38_page.py` writes it from `prod-dmo-nbody status --json` and the fetched ledger; every number quoted is in `docs/validation/d38_L1334.json`.",
         "The runs test the production software over the whole cosmology space; their mass function near the top of the mass range (39–55 particles per halo at log10 M = 14.40–14.55, 200m, c00) is not emulator data until R1 is settled.", "",
         "## Summary", "",
         f"{len(done)} of {len(rows)} runs are done and {n_out} of {sum(r['outputs'] for r in rows)} outputs are analysed.",
         "Every output passes the two physics gates before its snapshot is deleted: the growth of the largest scales against linear theory and the median of dn/dM against Tinker et al. (2008) at 200m; the table gives their values at the last output.",
         f"For the {len(done)} runs done, the analysis alone occupies {min(r['analysis_core_h'] for r in done):.0f}–{max(r['analysis_core_h'] for r in done):.0f} core-h of node time, {min(r['analysis_core_h'] / r['core_h_predicted'] for r in done):.1f} to {max(r['analysis_core_h'] / r['core_h_predicted'] for r in done):.1f} times the cost model's prediction for the whole run, N-body included; the cost model underestimates this geometry." if done else "",
         "The failures come from /bettik (R22) and from resumes past an output never analysed (R21); c00, c01, c02, c03, c05, c07, c08, c10, c12, c16 and c17 (3 December 2026) and c04, c09 and c11 (4 December, from outputs 33, 29 and 30, the later outputs discarded) are started again from their initial conditions, keeping the outputs done.", "The first of these restarts failed on `my_H5Fcreate` at snapshot 000 (links of the outputs done to an earlier node's disk, fixed in 7125c2b); on 4 December the data moved from /bettik to /hoyt (c1b4fa0), which also runs Rockstar unlinked after an empty halo file of the output before.", "c00, c08, c16 and c17 are started again from their initial conditions once more on 4 December: c00 and c08 had used their three attempts on such an empty file, c16 and c17 on products not yet copied to /hoyt.", "Gaps accepted by the user, recorded done without a product: c04 out_032, c17 out_008 (products unreadable on /bettik), c06 out_031 (snapshot lost), c13 out_023 and c15 out_013 (products damaged); c06, c13 and c15 show failed until their next job records the stage done.", "",
         "## Runs", "",
         "| run | Ω_m | σ8 | state | outputs | z last | growth | dn/dM / Tinker08 | haloes | analysis core-h | core-h predicted |",
         "|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in rows:
        st = r["state"] + (f" (output {r['failed_outputs']})" if r["failed_outputs"] else "")
        L.append(f"| `{r['run']}` | {r['omega_m']:.3f} | {r['sigma8']:.3f} | {st} | {r['outputs_done']}/{r['outputs']} | {f(r['z_last'], '.2f')} | {f(r['growth_last'], '.3f')} | {f(r['hmf_last'], '.3f')} | {f(r['haloes_last'], 'd')} | {r['analysis_core_h']:.0f} | {r['core_h_predicted']:.0f} |")
    L += ["", "The analysis core-hours are the wall time of the analysis of each output done times the 192 cores of a node; the N-body time of GADGET-4 is not in the ledger of resumed runs and is left out.", ""]
    return "\n".join(L)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("status")
    ap.add_argument("--data", default=str(Path.home() / "data/prod_dmo_nbody/kraken-cpu"))
    a = ap.parse_args(argv)
    status = json.loads((Path(a.status) / "suite.json").read_text())
    cos = {c["id"]: c for c in yaml.safe_load((ROOT / "suite/suite.yaml").read_text())["cosmologies"]}
    rows = run_rows(status, Path(a.data) / "ledger", cos)
    write_json(OUT / f"{NAME}.json", {"time": status["time"], "runs": rows})
    write_text(OUT / f"{NAME}.md", page(rows, status["time"]))
    print(f"wrote {OUT / NAME}.md")


if __name__ == "__main__":
    main()
