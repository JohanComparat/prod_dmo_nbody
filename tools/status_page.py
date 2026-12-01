"""Write docs/status.{json,md}: the state of every run on Kraken, read from `prod-dmo-nbody status --json`.

    python tools/status_page.py <dir>

<dir> holds the files written on the frontend: suite.json (`status --all --json`, the frozen suite), one
c8_*.json per suite of the cancellation test C8 (`status --all --suite <c8 yaml> --json`) and the scheduler's
queue as oar_cpu.json and oar_gpu.json (`oarstat -u -J`).  Every number the page quotes is written into the JSON.
"""
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

from prod_dmo_nbody.io.atomic import write_json, write_text

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "docs"
STAGES = ("planck", "axial", "corners", "neutrinos")


def read(p):
    p = Path(p)
    if not p.exists() or not p.read_text().strip():
        return {}
    return json.loads(p.read_text())


def state(r):
    """Return one word for a run: done, running, stale (its job ended), failed, failed-gate or not started."""
    if r["state"] == "running" and r.get("stale"):
        return "stale"
    if r["state"] == "pending" and r["outputs_done"] == 0 and r["setup"] == "pending":
        return "not started"
    return r["state"]


def jobs(queue):
    """Return the queued and running jobs of this package, by run, from an `oarstat -J` dictionary."""
    out = defaultdict(list)
    for j in queue.values():
        if j["name"].startswith("pdn_"):
            out[j["name"][4:]].append({"id": j["id"], "state": j["state"]})
    return {k: sorted(v, key=lambda j: j["id"]) for k, v in out.items()}


def build(d):
    suite = read(d / "suite.json")
    queue = jobs(read(d / "oar_cpu.json")) | jobs(read(d / "oar_gpu.json"))
    c8 = {}
    for p in sorted(d.glob("c8_*.json")):
        for r in read(p)["runs"]:
            c8[r["id"]] = r
    runs = suite["runs"]
    geoms = defaultdict(Counter)
    for r in runs:
        geoms[r["id"].split("_", 1)[1].split("_pkd")[0]][state(r)] += 1
    started = [r for r in runs if state(r) != "not started"]
    return {"time": suite["time"], "summary": suite["summary"],
            "geometries": {g: dict(c) for g, c in sorted(geoms.items(), key=lambda kv: -sum(kv[1].values()))},
            "core_hours_by_geometry": {g: sum(r["core_hours_predicted"] for r in runs
                                              if r["id"].split("_", 1)[1].split("_pkd")[0] == g) for g in geoms},
            "started": [r | {"word": state(r), "jobs": queue.get(r["id"], [])} for r in started],
            "c8": [c8[k] | {"word": state(c8[k]), "jobs": queue.get(k, [])} for k in sorted(c8)],
            "queue": queue}


def jobs_cell(js):
    return ", ".join(f"{j['id']} ({j['state'].lower()})" for j in js) or "–"


def page(res):
    s = res["summary"]
    lines = ["# Status of the runs on Kraken", "",
             f"This page gives the state of every run on Kraken at {res['time'].replace('T', ' ')}: the frozen suite "
             "and the cancellation test C8.",
             "`tools/status_page.py` writes it from `prod-dmo-nbody status --json` and the scheduler's queue, and "
             "every number quoted is in `docs/status.json`.",
             "A run is `stale` when the ledger says it runs but its job has ended; the next job of the run resumes it.",
             "", "## The frozen suite", "",
             "| stage | runs | done | outputs done | core-h done | core-h predicted |", "|---|---|---|---|---|---|"]
    for k in (*STAGES, "all"):
        v = s[k]
        lines.append(f"| {k} | {v['runs']} | {v['done']} | {v['outputs_done']} / {v['outputs']} | "
                     f"{v['core_hours_done']:.3g} | {v['core_hours']:.3g} |")
    lines += ["", "### Runs started", "",
              "| run | stage | state | outputs | jobs |", "|---|---|---|---|---|"]
    for r in res["started"]:
        lines.append(f"| `{r['id']}` | {r['stage']} | {r['word']} | {r['outputs_done']}/{r['outputs']} | "
                     f"{jobs_cell(r['jobs'])} |")
    words = sorted({w for c in res["geometries"].values() for w in c})
    lines += ["", "### Runs by geometry", "",
              "| geometry | runs | " + " | ".join(words) + " | core-h predicted |",
              "|---|---|" + "---|" * len(words) + "---|"]
    for g, c in res["geometries"].items():
        lines.append(f"| `{g}` | {sum(c.values())} | " + " | ".join(str(c.get(w, 0)) for w in words)
                     + f" | {res['core_hours_by_geometry'][g]:.3g} |")
    n_done = sum(r["word"] == "done" for r in res["c8"])
    lines += ["", "## The cancellation test C8 (480 Mpc/h, 188³ and 752³)", "",
              f"{n_done} of {len(res['c8'])} runs are done.", "",
              "| run | stage | state | outputs | jobs |", "|---|---|---|---|---|"]
    for r in res["c8"]:
        lines.append(f"| `{r['id']}` | {r['stage']} | {r['word']} | {r['outputs_done']}/{r['outputs']} | "
                     f"{jobs_cell(r['jobs'])} |")
    lines += ["", "The results of C8 are in `validation/c8_L0480` and `validation/c8_blind`; the failures and their "
              "causes are dated in `CONTINUE.md`."]
    return "\n".join(lines)


def main(argv):
    res = build(Path(argv[1]))
    write_json(OUT / "status.json", res)
    write_text(OUT / "status.md", page(res) + "\n")
    print(f"wrote {OUT / 'status.md'}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
