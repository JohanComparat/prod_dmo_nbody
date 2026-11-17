"""Freeze the suite numbers of the WP1 feasibility study into package data.

Reads two result files of ~/software/cog-prop-wp1-feasibilty (or the directory given):
  results/73_suite_amended_tables.json  its block "production": the 17 box geometries of the amended suite
                                        (box side, N, softening, PMGRID, nodes, the mass windows each serves),
                                        the predicted Kraken core-hours of each run, the neutrino runs (analysis
                                        core-hours and PKDGRAV3 H100 hours) and the initial conditions (fixed
                                        amplitudes)
  results/09_kraken_suite.json          sigma_8 of the 27 cosmologies (ggah_mod CambPk, ln10A_s solved at Planck)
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
    files = {k: res / f"{k}.json" for k in ("73_suite_amended_tables", "09_kraken_suite")}
    t73, t09 = (json.loads(files[k].read_text()) for k in files)
    prod = t73["production"]
    out = {
        "_about": "Frozen by tools/import_feasibility.py from the WP1 feasibility study; do not edit by hand.",
        "sources": {f"results/{p.name}": {"sha256": sha256(p), "git_hash": json.loads(p.read_text())["git_hash"]}
                    for p in files.values()},
        "seed": t09["seed"],
        "initial_conditions": prod["initial_conditions"],
        "geometries": prod["geometries"],
        "sigma8": {c["id"]: c["sigma8"] for c in t09["cosmologies"]},
        "core_hours": prod["core_hours"],
        "neutrinos": prod["neutrinos"],
        "totals": prod["totals"],
    }
    OUT.write_text(json.dumps(out, indent=1) + "\n")
    print(f"wrote {OUT.relative_to(ROOT)}")


if __name__ == "__main__":
    main(Path(sys.argv[1] if len(sys.argv) > 1 else Path.home() / "software" / "cog-prop-wp1-feasibilty").expanduser())
