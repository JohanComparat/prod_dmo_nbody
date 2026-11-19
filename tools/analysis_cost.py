"""Compare the analysis time of finished runs with the cost model of the feasibility study, and write it as JSON.

    python tools/analysis_cost.py <ledger dir> <suite.yaml> <feasibility results/09_kraken_suite.json> <out.json>

For each run of the ledger dir: the wall time of each output's analysis (Rockstar and the products, from
``output_<NNN>.json``), GADGET-4's wall time (``nbody.json``), the model's analysis time per output (the fit of
``cost_model_c00_L2896_N0420``: a part per output scaling as N^3 and a part per distinct halo, times the Kraken
factor, over the cores of one node), and the analysis of the suite's analysed outputs projected from the measured
ones (interpolated in the scale factor) against GADGET-4's wall time.
"""

import json
import sys
from pathlib import Path

import numpy as np

from prod_dmo_nbody.io.atomic import write_json
from prod_dmo_nbody.suite import spec

CORES = 192
"""Cores of a Kraken CPU node, over which the model's core-seconds are spread."""


def model_s(model, factor, n, n_hosts, cores=CORES):
    """Return the model's wall time of one output's analysis on one node, in s."""
    return (model["out_laptop_core_s_420"] * (n / 420) ** 3 + model["halo_laptop_core_s"] * n_hosts) * factor / cores


def run_cost(ledger, run_id, a_suite, model, factor):
    """Return the measured and modelled analysis times of one run."""
    d = Path(ledger) / run_id
    n = int(run_id.split("_N")[1])
    outs = []
    for f in sorted(d.glob("output_*.json")):
        i = json.loads(f.read_text())["info"]
        nh = i.get("n_distinct_haloes") or 0
        outs.append({"output": int(f.stem.split("_")[1]), "a": i["a"], "wall_s": i["wall_s"],
                     "rockstar_wall_s": i.get("rockstar_wall_s"), "products_wall_s": i.get("products_wall_s"),
                     "n_distinct_haloes": nh, "model_wall_s": model_s(model, factor, n, nh)})
    parts = json.loads((d / "nbody.json").read_text())["info"]["parts"]
    gadget_h = sum(p["wall_s"] for p in parts) / 3600
    a = np.array([o["a"] for o in outs])
    w = np.array([o["wall_s"] for o in outs])
    projected_h = float(np.interp(a_suite, a, w).sum() / 3600)
    measured_h = float(w.sum() / 3600)
    return {"run": run_id, "outputs": outs, "gadget_wall_h": gadget_h, "analysis_wall_h": measured_h,
            "model_analysis_wall_h": sum(o["model_wall_s"] for o in outs) / 3600,
            "ratio_to_model": measured_h / (sum(o["model_wall_s"] for o in outs) / 3600),
            "suite_outputs_analysed": len(a_suite), "projected_analysis_wall_h": projected_h,
            "projected_analysis_over_gadget": projected_h / gadget_h}


def main(argv):
    ledger, suite_path, feas_path, out = argv[1:5]
    suite = spec.load(suite_path)
    feas = json.loads(Path(feas_path).read_text())
    model, factor = feas["cost_model_c00_L2896_N0420"], feas["kraken_over_laptop_core_hours"]
    g = r = p = 0.0
    for v in feas["runs"].values():
        c = v["kraken_core_hours"]
        g, r, p = g + c["gadget"], r + c["rockstar"], p + c["products"]
    a_suite = np.array(suite["outputs"]["a"])[1:]
    runs = [run_cost(ledger, d.name, a_suite, model, factor) for d in sorted(Path(ledger).iterdir()) if d.is_dir()]
    res = {"ledger": str(ledger), "feasibility": str(feas_path), "cores": CORES,
           "model_suite_analysis_over_gadget": (r + p) / g, "runs": runs}
    write_json(out, res)
    for x in runs:
        print(f"{x['run']}: analysis {x['analysis_wall_h']:.2f} h ({x['ratio_to_model']:.1f} x model), "
              f"GADGET-4 {x['gadget_wall_h']:.2f} h; {x['suite_outputs_analysed']} outputs: "
              f"{x['projected_analysis_wall_h']:.0f} h = {x['projected_analysis_over_gadget']:.1f} x GADGET-4 "
              f"(model {res['model_suite_analysis_over_gadget']:.2f})")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
