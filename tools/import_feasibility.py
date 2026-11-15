"""Freeze the suite numbers of the WP1 feasibility study into package data.

Reads three result files of ~/software/cog-prop-wp1-feasibilty (or the directory given):
  results/65_suite_tables.json  the ten box geometries (box side, N, softening, PMGRID, nodes, mass windows)
  results/09_kraken_suite.json  sigma_8 of the 27 cosmologies (ggah_mod CambPk, ln10A_s solved at Planck)
  results/61_wp1_budget.json    the predicted Kraken core-hours of each run (route A) and the PKDGRAV3 H100 hours
and writes prod_dmo_nbody/suite/data/feasibility.json with the sha256 of each input.

Run once, from the repository root:
    python tools/import_feasibility.py [~/software/cog-prop-wp1-feasibilty]
The output is committed; prod_dmo_nbody never reads the feasibility repository at run time.
"""

import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "prod_dmo_nbody" / "suite" / "data" / "feasibility.json"


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main(feas):
    res = feas / "results"
    files = {k: res / f"{k}.json" for k in ("65_suite_tables", "09_kraken_suite", "61_wp1_budget")}
    t65, t09, t61 = (json.loads(files[k].read_text()) for k in files)

    geometries = [
        {k: g[k] for k in ("geometry", "set", "box", "N", "eps", "pmgrid", "min_particles", "masses", "nodes")}
        for g in t65["geometries"]
    ]
    sigma8 = {c["id"]: c["sigma8"] for c in t09["cosmologies"]}
    core_hours = {}
    for run, r in t61["per_run"].items():
        g = r["gadget"]
        core_hours[run] = g["post"] + g["gadget_compute"]["high"]
    # The neutrino runs: the five Planck ratio boxes with PKDGRAV3, analysis on the CPU nodes, N-body on H100.
    neutrinos = {}
    for g in geometries:
        if g["set"] != "ratio":
            continue
        run = f"c00_{g['geometry']}"
        p = t61["per_run"][run]["pkdgrav3"]
        neutrinos[g["geometry"]] = {"core_hours": p["post"], "h100_hours": p["pkdgrav3_h100_h"]}
    out = {
        "_about": "Frozen by tools/import_feasibility.py from the WP1 feasibility study; do not edit by hand.",
        "sources": {f"results/{p.name}": {"sha256": sha256(p), "git_hash": json.loads(p.read_text())["git_hash"]}
                    for p in files.values()},
        "seed": t09["seed"],
        "geometries": geometries,
        "sigma8": sigma8,
        "core_hours": core_hours,
        "neutrinos": {"masses_eV": t61["neutrinos"]["masses_eV"], "per_geometry": neutrinos},
        "totals": t65["totals"],
    }
    OUT.write_text(json.dumps(out, indent=1) + "\n")
    print(f"wrote {OUT.relative_to(ROOT)}")


if __name__ == "__main__":
    main(Path(sys.argv[1] if len(sys.argv) > 1 else Path.home() / "software" / "cog-prop-wp1-feasibilty").expanduser())
