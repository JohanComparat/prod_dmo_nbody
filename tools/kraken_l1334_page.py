"""Write docs/validation/kraken_L1334.{json,md}: the Kraken runs of 2026-11-24 to 27 read from the fetched ledger.

    python tools/kraken_l1334_page.py [--data ~/data/prod_dmo_nbody/kraken-cpu]

Reads the ledger records and the logs fetched by jobs/fetch.sh (runs c00_L1334_N0315 and its three PKDGRAV3 runs,
and the C8 corner c21_L0480_N0752) and writes every number the page quotes into the JSON.
"""
import argparse
import json
import re
from pathlib import Path

from prod_dmo_nbody.io.atomic import write_json, write_text

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "docs" / "validation"
RUNS = {
    "c00_L1334_N0315": "GADGET-4, the pilot (Planck, 1334 Mpc/h, 315^3)",
    "c00_L1334_N0315_pkd000": "PKDGRAV3, sum m_nu = 0 eV",
    "c00_L1334_N0315_pkd006": "PKDGRAV3, sum m_nu = 0.06 eV",
    "c00_L1334_N0315_pkd030": "PKDGRAV3, sum m_nu = 0.3 eV",
}
SYNC = re.compile(rb"^Sync-Point (\d+), Time: ([0-9.e+-]+), Redshift: ([0-9.e+-]+)", re.M)


def read(p):
    return json.loads(Path(p).read_text())


def run_summary(data, run):
    led = data / "ledger" / run
    outs = {int(p.stem[7:]): read(p) for p in sorted(led.glob("output_*.json"))}
    done = sorted(k for k, r in outs.items() if r["state"] == "done")
    nb = read(led / "nbody.json")
    last = max(done)
    gates = {g["gate"]: {"value": g["value"], "limit": g["limit"], "passed": g["passed"], "detail": g["detail"]}
             for g in outs[last]["info"].get("gates", [])}
    regated = {k: r["info"]["regated"] for k, r in outs.items() if "regated" in r["info"]}
    products = sum(r["info"].get("product_bytes", 0) for r in outs.values())
    analysis_s = sum(r["info"].get("wall_s", 0.0) for r in outs.values())
    return {"run": run, "label": RUNS[run], "n_done": len(done), "last_done": last,
            "a_last": outs[last]["info"].get("a"), "nbody_state": nb["state"], "nbody_error": nb["info"].get("error"),
            "nbody_attempts": nb["attempts"], "gates_last": gates, "regated": regated,
            "product_gb": products / 1e9, "analysis_h": analysis_s / 3600.0}


def gate_cell(g, name):
    """Return 'value (limit)' of gate `name`, or a dash when the output was not tested by it."""
    v = g.get(name, {}).get("value")
    return "–" if v is None else f"{v:.3f} ({g[name]['limit']:.3f})"


def gadget_part(log):
    """Return the first and last sync points, the restart lines and the termination lines of a GADGET-4 log."""
    raw = Path(log).read_bytes()
    syncs = SYNC.findall(raw)
    term = [t.decode(errors="replace").strip() for t in re.findall(rb"^TERMINATE: .*$", raw, re.M)]
    return {"log": Path(log).name, "n_sync": len(syncs),
            "first": [int(syncs[0][0]), float(syncs[0][1]), float(syncs[0][2])] if syncs else None,
            "last": [int(syncs[-1][0]), float(syncs[-1][1]), float(syncs[-1][2])] if syncs else None,
            "restart_groups_loaded": len(re.findall(rb"^RESTART: Loading restart files group", raw, re.M)),
            "restart_load_done": bool(re.search(rb"^RESTART: done\. load", raw, re.M)),
            "n_terminate": len(term), "terminate": term[0] if term else None}


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--data", default=str(Path.home() / "data/prod_dmo_nbody/kraken-cpu"))
    data = Path(ap.parse_args().data)
    res = {"data": str(data), "runs": [run_summary(data, r) for r in RUNS]}
    res["pilot_part4"] = gadget_part(data / "runs/c00_L1334_N0315/logs/gadget.p004.log")
    c21 = "c21_L0480_N0752"
    nb = read(data / "ledger" / c21 / "nbody.json")
    res["c21"] = {"run": c21, "state": nb["state"], "error": nb["info"].get("error"), "start": nb["start"],
                  "end": nb["end"], "job": nb["provenance"]["job_id"],
                  "parts": [gadget_part(p) for p in sorted((data / "runs" / c21 / "logs").glob("gadget.p*.log"))]}
    write_json(OUT / "kraken_L1334.json", res)

    L = ["# Kraken runs at L1334_N0315 and the C8 corner c21", "",
         "This page reports the Kraken runs read on 2026-11-27: the pilot `c00_L1334_N0315` (GADGET-4), "
         "its three PKDGRAV3 runs at 0, 0.06 and 0.3 eV, and the C8 corner run `c21_L0480_N0752`.",
         "`tools/kraken_l1334_page.py` writes it from the ledger and logs fetched to the laptop, "
         "and every number quoted is in `docs/validation/kraken_L1334.json`.", "",
         "## Outputs and gates", "",
         "| run | code | outputs done | last output | nbody stage | growth (limit) | hmf (limit) | products (GB) "
         "| analysis (h) |",
         "|---|---|---|---|---|---|---|---|---|"]
    for r in res["runs"]:
        g = r["gates_last"]
        L.append(f"| `{r['run']}` | {r['label']} | {r['n_done']}/132 | {r['last_done']} | {r['nbody_state']} "
                 f"| {gate_cell(g, 'growth')} | {gate_cell(g, 'hmf')} "
                 f"| {r['product_gb']:.2f} | {r['analysis_h']:.1f} |")
    L += ["", "Each gate passes when its value lies within the limit of 1: "
          "the growth gate is the ratio of the low-k shells to $(D/D_0)^2$ "
          "(the limit is 2 per cent plus the linear power at the largest k used), "
          "the hmf gate the median ratio of dn/dln M at 200m to Tinker08.",
          "The hmf gate applies from z = 2, which the pilot has not reached.",
          "The nbody stage of the 0.3 eV run still reads `failed-gate` until its next job.", ""]
    for r in res["runs"]:
        for k in r["regated"]:
            hm = r["gates_last"].get("hmf", {})
            L.append(f"Output {k} of `{r['run']}` first failed the hmf gate against Tinker08 at the massless "
                     "$\\sigma_8$; we evaluated the gates again from its product "
                     "with the $\\sigma_8$ and $\\Omega$ of the cb field, "
                     f"which gives {hm.get('value', float('nan')):.3f}.")
    p4 = res["pilot_part4"]
    L += ["", "## The pilot stopped on a restart read", "",
          f"Part 4 of the pilot loaded {p4['restart_groups_loaded']} restart groups from /bettik "
          f"and {p4['n_terminate']} ranks terminated with: `{p4['terminate']}`.",
          f"The run kept {res['runs'][0]['n_done']} outputs; its restart files read back without error afterwards, "
          "so a resubmission resumes from them.", "",
          "## The c21 corner run hung on a restart read", ""]
    c = res["c21"]
    for p in c["parts"]:
        s = (f"from z = {p['first'][2]:.2f} to z = {p['last'][2]:.2f} in {p['n_sync']} sync points"
             if p["first"] else "no sync point")
        L.append(f"- `{p['log']}`: {s}; {p['restart_groups_loaded']} restart groups loaded, "
                 f"restart load or save reported finished: {'yes' if p['restart_load_done'] else 'no'}.")
    L += ["", f"Job {c['job']} ran from {c['start']} to {c['end']} and ended `{c['state']}` ({c['error']}): "
          "the last part loaded every restart group, never reported the load finished, "
          "took no step and wrote nothing more until the walltime.",
          "Its restart files read back without error afterwards; the hang is the /bettik fault of 2026-11-24, "
          "not GADGET-4, and the run resumes from z = "
          f"{[p for p in c['parts'] if p['last']][-1]['last'][2]:.2f}.", ""]
    write_text(OUT / "kraken_L1334.md", "\n".join(L))


if __name__ == "__main__":
    main()
