# ruff: noqa: E501
"""Write docs/validation/timing.{md,json}: where the wall time and the node-hours of each run go, step by step.

    python tools/timing_report.py [--data ~/data/prod_dmo_nbody/kraken-cpu] [--runs RUN ...] [--name timing]

The data are the copy of the ledger and of the runs' logs that ``jobs/fetch.sh`` brings to the laptop.
For each run the report adds up:

* the N-body code: every part's ``time -v`` report (``logs/gadget.pNNN.time`` or ``logs/pkdgrav.pNNN.time``,
  every part since the start, which the ledger loses at each new job), its snapshot and restart I/O from the part
  logs, and, once the run is finalised, GADGET-4's own split of its time (``logs/gadget/cpu.txt``, the column
  ``diff`` of every step summed, so that the restarts do not reset it);
* every output done: Rockstar (``rockstar_wall_s``, and the ``time -v`` reports of its server and clients in
  ``logs/rockstar/NNN``), the products (``products_wall_s``) and the rest of the output's ``wall_s`` (inventory,
  gates, write, delete, PKDGRAV3's conversion and the attempts killed for memory), with the ``steps_s`` and
  ``phases_s`` of the outputs analysed since they were recorded (R28);
* the setup and finalise stages, with consistent-trees.

Node-hours are wall time times the nodes of the run in ``suite/suite.yaml``; core-hours of a CPU run count the 192
cores of a Kraken node.
Every number the page quotes is in the JSON.
"""

import argparse
import json
import re
import time
from pathlib import Path

import yaml

from prod_dmo_nbody import timing
from prod_dmo_nbody.io.atomic import write_json, write_text

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "docs" / "validation"
CORES = 192
"""Cores of a Kraken CPU node."""
GADGET_TOP = ("treegrav", "pm_grav", "domain", "peano", "drift/kicks", "timeline", "i/o", "logs", "ngenic",
              "restart", "misc")
"""Top-level categories of GADGET-4's ``cpu.txt`` for a run without gas; they add up to ``total``."""
GADGET_TREE = ("treebuild", "treewalk", "treeimbalance")
"""Categories within ``treegrav``."""
SNAP_RE = re.compile(r"SNAPSHOT: done with writing snapshot\.\s+Took ([\d.]+) sec, total size ([\d.]+) MB")
RESTART_RE = re.compile(r"RESTART: done\. load/save took ([\d.]+) sec, total size ([\d.]+) MB")
PKD_WRITE_RE = re.compile(r"Output file has been successfully written, Wallclock: ([\d.]+) secs")
PKD_CHECK_RE = re.compile(r"Checkpoint (?:has been successfully written|Restart Complete).*?Wallclock: ([\d.]+) secs")


def gadget_cpu(path):
    """Return {category: s} of GADGET-4's ``cpu.txt``, summed over the steps, with ``total`` and ``steps``."""
    out, steps = {}, 0
    for line in Path(path).read_text().splitlines():
        if line.startswith("Step "):
            steps += 1
            continue
        parts = line.split()
        if len(parts) == 5 and parts[0] != "diff":
            try:
                out[parts[0]] = out.get(parts[0], 0.0) + float(parts[1])
            except ValueError:
                continue
    out["steps"] = steps
    return out


def code_parts(logs, code):
    """Return the parts of the N-body code from their logs and ``time -v`` reports."""
    parts = []
    for log in sorted(logs.glob(f"{code}.p[0-9][0-9][0-9].log")):
        rep = timing.report(log.with_suffix(".time"))
        text = log.read_text(errors="replace")
        p = {"part": int(log.stem.split(".p")[1]), "wall_s": rep.get("wall_time_s", 0.0),
             "cpu_s": rep.get("cpu_time_s", 0.0), "max_rss_kb": rep.get("max_rss_kb", 0.0)}
        if code == "gadget":
            snaps = [(float(s), float(mb)) for s, mb in SNAP_RE.findall(text)]
            rest = [(float(s), float(mb)) for s, mb in RESTART_RE.findall(text)]
            p.update(snapshot_s=sum(s for s, _ in snaps), snapshot_mb=sum(mb for _, mb in snaps), n_snapshots=len(snaps),
                     restart_s=sum(s for s, _ in rest), restart_mb=sum(mb for _, mb in rest), n_restarts=len(rest))
        else:
            writes = [float(s) for s in PKD_WRITE_RE.findall(text)]
            p.update(snapshot_s=sum(writes), n_snapshots=len(writes),
                     restart_s=sum(float(s) for s in PKD_CHECK_RE.findall(text)))
        parts.append(p)
    return parts


def add(into, d):
    for k, v in d.items():
        into[k] = into.get(k, 0.0) + float(v)


def run_report(data, run):
    """Return the timing of one run."""
    led, logs = data / "ledger" / run["id"], data / "runs" / run["id"] / "logs"
    code = "pkdgrav" if run["code"] == "pkdgrav3" else "gadget"
    nodes = int(run["nodes"])
    recs = {}
    for f in sorted(led.glob("output_*.json")):
        rec = json.loads(f.read_text())
        if rec["state"] == "done" and "wall_s" in rec.get("info", {}):
            recs[int(f.stem[7:])] = rec["info"]
    outs = {"n": len(recs), "wall_s": 0.0, "rockstar_s": 0.0, "products_s": 0.0, "profiles_s": 0.0,
            "accretion_s": 0.0,
            "n_killed_attempts": 0, "steps_s": {}, "phases_s": {}, "phases_cpu_s": {}, "phases_rss_gib_max": {},
            "n_with_phases": 0, "n_with_steps": 0, "launch_s": 0.0, "peak_rss_gib_max_rank": 0.0}
    per_output = []
    for k, i in recs.items():
        outs["wall_s"] += i["wall_s"]
        outs["rockstar_s"] += i.get("rockstar_wall_s") or 0.0
        outs["products_s"] += i.get("products_wall_s") or 0.0
        outs["profiles_s"] += i.get("profiles_wall_s") or 0.0
        outs["accretion_s"] += i.get("accretion_wall_s") or 0.0
        outs["n_killed_attempts"] += len(i.get("ranks_killed_per_node", i.get("ranks_killed", [])))
        outs["peak_rss_gib_max_rank"] = max(outs["peak_rss_gib_max_rank"], (i.get("peak_rss_gib") or {}).get("max_rank", 0.0))
        if "steps_s" in i:
            outs["n_with_steps"] += 1
            add(outs["steps_s"], i["steps_s"])
            ph = i.get("phases_s", {})
            outs["launch_s"] += i["steps_s"].get("products", 0.0) - (i.get("products_wall_s") or 0.0) - ph.get(
                "write", 0.0) - ph.get("inputs", 0.0)
        if "phases_s" in i:
            outs["n_with_phases"] += 1
            add(outs["phases_s"], i["phases_s"])
            add(outs["phases_cpu_s"], i.get("phases_cpu_s", {}))
            for n, v in i.get("phases_rss_gib", {}).items():
                outs["phases_rss_gib_max"][n] = max(outs["phases_rss_gib_max"].get(n, 0.0), v)
        per_output.append({"output": k, "a": i.get("a"), "wall_s": i["wall_s"], "rockstar_s": i.get("rockstar_wall_s"),
                           "products_s": i.get("products_wall_s"), "n_distinct_haloes": i.get("n_distinct_haloes"),
                           "peak_rss_gib_max_rank": (i.get("peak_rss_gib") or {}).get("max_rank")})
    outs["other_s"] = outs["wall_s"] - outs["rockstar_s"] - outs["products_s"]
    parts = code_parts(logs, code)
    nb = {"n_parts": len(parts), "wall_s": sum(p["wall_s"] for p in parts), "cpu_s": sum(p["cpu_s"] for p in parts),
          "snapshot_s": sum(p["snapshot_s"] for p in parts), "restart_s": sum(p["restart_s"] for p in parts),
          "max_rss_kb": max((p["max_rss_kb"] for p in parts), default=0.0)}
    if code == "gadget":
        nb["snapshot_mb"] = sum(p["snapshot_mb"] for p in parts)
        nb["restart_mb"] = sum(p["restart_mb"] for p in parts)
        nb["n_restarts"] = sum(p["n_restarts"] for p in parts)
    cpu_txt = logs / "gadget" / "cpu.txt"
    if code == "gadget" and cpu_txt.exists():
        c = gadget_cpu(cpu_txt)
        nb["cpu_txt"] = {k: c.get(k, 0.0) for k in ("total", "steps", *GADGET_TOP, *GADGET_TREE)}
    stage = {}
    for item in ("setup", "finalise"):
        p = led / f"{item}.json"
        if p.exists():
            info = json.loads(p.read_text()).get("info", {})
            stage[item] = {"wall_s": info.get("wall_s"), "ctrees_wall_s": info.get("ctrees_wall_s")}
    return {"run": run["id"], "code": run["code"], "geometry": run["geometry"], "nodes": nodes,
            "n_outputs_done": outs["n"], "outputs": outs, "nbody": nb, "stages": stage, "per_output": per_output}


def node_h(s, nodes):
    return s * nodes / 3600.0


def summary(r):
    """Return the node-hours per step of a run and their shares."""
    n, nb, o = r["nodes"], r["nbody"], r["outputs"]
    fin = (r["stages"].get("finalise") or {}).get("wall_s") or 0.0
    steps = {"nbody": nb["wall_s"], "rockstar": o["rockstar_s"], "products": o["products_s"], "other": o["other_s"],
             "finalise": fin}
    tot = sum(steps.values())
    return {"node_h": {k: node_h(v, n) for k, v in steps.items()}, "total_node_h": node_h(tot, n),
            "share": {k: v / tot if tot else 0.0 for k, v in steps.items()},
            "analysis_over_nbody": (o["wall_s"] / nb["wall_s"]) if nb["wall_s"] else None,
            "nbody_cpu_use": nb["cpu_s"] / (nb["wall_s"] * CORES) if nb["wall_s"] and r["code"] == "gadget4" else None,
            }


def f(x, fmt=".0f"):
    return "–" if x is None else format(x, fmt)


def page(rows, when, data):
    L = ["# Timing of the pipeline", "",
         f"This page gives where the wall time and the node-hours of each run go, step by step, from the ledger and the logs fetched from Kraken to `{data}` (read on {when}).",
         "`tools/timing_report.py` writes it; every number quoted is in `docs/validation/timing.json`.",
         "Node-hours are wall time times the nodes of the run; a part of the N-body code holds every node of the job, and so does the analysis of an output, run between the parts.",
         "", "## Node-hours per step", "",
         "| run | nodes | outputs | N-body | Rockstar | products | other | finalise | total | analysis / N-body |",
         "|---|---|---|---|---|---|---|---|---|---|"]
    for r in rows:
        s = r["summary"]
        h, sh = s["node_h"], s["share"]
        cells = " | ".join(f"{h[k]:.1f} ({100 * sh[k]:.0f}%)" for k in ("nbody", "rockstar", "products", "other", "finalise"))
        L.append(f"| `{r['run']}` | {r['nodes']} | {r['n_outputs_done']} | {cells} | {s['total_node_h']:.1f} | {f(s['analysis_over_nbody'], '.2f')} |")
    L += ["", "\"Other\" is the part of an output's `wall_s` outside Rockstar and the products: the inventory of the files, the gates, the deletion of the snapshot, PKDGRAV3's conversion to GADGET-4's layout, and the analyses killed for memory and run again with fewer ranks.",
          "Outputs analysed since R28 split it in `steps_s`; earlier ones do not.", "",
          "## The N-body codes", "",
          "| run | parts | wall (h) | CPU use | snapshot write (s) | restart I/O (s) | peak RSS of the head node (GB) |",
          "|---|---|---|---|---|---|---|"]
    for r in rows:
        nb, s = r["nbody"], r["summary"]
        L.append(f"| `{r['run']}` | {nb['n_parts']} | {nb['wall_s'] / 3600:.1f} | {f(s['nbody_cpu_use'], '.2f')} | {nb['snapshot_s']:.0f} | {nb['restart_s']:.0f} | {nb['max_rss_kb'] / 1e6:.0f} |")
    L += ["", "The CPU use of a GADGET-4 part is its CPU time over its wall time times the 192 cores of the head node (the `time -v` report of `mpirun` counts the ranks of that node).",
          "PKDGRAV3 writes each snapshot through one HDF5 writer; its snapshot write is the sum of the times its log reports.", ""]
    split = [r for r in rows if "cpu_txt" in r["nbody"]]
    if split:
        L += ["### GADGET-4's own split of its time", "",
              "From `cpu.txt` of the finalised runs, the column `diff` of every step summed; shares of `total`.", "",
              "| run | steps | total (s) | treewalk | tree imbalance | treebuild | PM | domain + peano | drift/kicks | restart | i/o | misc | parts wall / total |",
              "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
        for r in split:
            c = r["nbody"]["cpu_txt"]
            t = c["total"]
            shares = " | ".join(f"{100 * sum(c[x] for x in keys) / t:.1f}%" for keys in (
                ("treewalk",), ("treeimbalance",), ("treebuild",), ("pm_grav",), ("domain", "peano"), ("drift/kicks",),
                ("restart",), ("i/o",), ("misc",)))
            L.append(f"| `{r['run']}` | {c['steps']:.0f} | {t:.0f} | {shares} | {r['nbody']['wall_s'] / t:.2f} |")
        L += ["", "\"Parts wall / total\" above 1 is the time of the parts outside GADGET-4's steps: starting MPI, reading the restart files, the first domain decomposition, and writing the restart files at the stop.", ""]
    L += ["## Rockstar", "",
          "| run | outputs | wall (s) | per output (s) |",
          "|---|---|---|---|"]
    for r in rows:
        o = r["outputs"]
        n = max(1, o["n"] - 1)
        L.append(f"| `{r['run']}` | {o['n']} | {o['rockstar_s']:.0f} | {o['rockstar_s'] / n:.1f} |")
    L += ["", "Rockstar's clients fork their readers and writers, which `time -v` does not count, so neither its CPU time nor its memory is measured.", ""]
    with_steps = [r for r in rows if r["outputs"]["n_with_steps"]]
    if with_steps:
        L += ["## Steps of an output", "", "Summed over the outputs that record them (`steps_s`); the launch is the part of the products step outside `products_wall_s`: starting the ranks, their imports and numba's kernels, and the reading of P_lin and output 0.", "",
              "| run | outputs | step | wall (s) | per output (s) |", "|---|---|---|---|---|"]
        for r in with_steps:
            o = r["outputs"]
            n = o["n_with_steps"]
            for name, v in [*o["steps_s"].items(), ("launch (in products)", o["launch_s"])]:
                L.append(f"| `{r['run']}` | {n} | {name} | {v:.1f} | {v / n:.2f} |")
        L += ["", "PKDGRAV3's `convert` lies within `inventory`.", ""]
    with_phases = [r for r in rows if r["outputs"]["n_with_phases"]]
    if with_phases:
        L += ["## Phases of the analysis", "", "Summed over the outputs that record them (`phases_s`, the slowest rank; `phases_cpu_s`, all ranks).", ""]
        for r in with_phases:
            o = r["outputs"]
            L += [f"### `{r['run']}` ({o['n_with_phases']} outputs)", "", "| phase | wall (s) | share | CPU (s) | cores busy | peak RSS (GiB) |", "|---|---|---|---|---|---|"]
            tot = sum(o["phases_s"].values())
            for n, v in o["phases_s"].items():
                cpu = o["phases_cpu_s"].get(n)
                L.append(f"| {n} | {v:.1f} | {100 * v / tot:.1f}% | {f(cpu, '.0f')} | {f(cpu / v if cpu is not None and v else None, '.1f')} | {f(o['phases_rss_gib_max'].get(n), '.1f')} |")
            L.append("")
    return "\n".join(L)


def bench_page(benches):
    """Return the lines of the section on the changes of R28, from the JSON of ``tools/bench_r28.py``."""
    L = ["## Changes of R28, measured against the code they replace", "",
         "`tools/bench_r28.py` times each change against the code before it on the same input and checks that the results are equal; the JSON are listed with each row.", "",
         "| change | input | before (s) | after (s) | gain | identical | cores, load | JSON |", "|---|---|---|---|---|---|---|---|"]
    L_extra = []
    for name, b in sorted(benches.items()):
        m = b["machine"]
        mach = f"{m['cores']}, {m['load_1min']:.0f}"
        rows = []
        if b["what"] == "catalogue":
            rows.append(("catalogue reader: `numpy.loadtxt` to pyarrow", f"{b['haloes']} haloes", b["read_s"]["loadtxt"], b["read_s"]["pyarrow"], b["read_identical"]))
            rows.append(("`ultimate_hosts`: `query_ball_point` loop to a cell list", f"{b['haloes']} haloes", b["ultimate_hosts_s"]["query_ball_point"], b["ultimate_hosts_s"]["cell_list"], b["ultimate_hosts_identical"]))
        elif b["what"] == "sigma":
            n = sum(d["haloes"] for d in b["per_definition"].values())
            nd = sum(d["distinct_masses"] for d in b["per_definition"].values())
            rows.append(("σ(M) of β^NL: each halo to each distinct mass", f"{n} masses, {nd} distinct", b["each_s"], b["distinct_s"], b["identical"]))
        elif b["what"] == "paint":
            rows.append(("painting: serial slab sort to parallel blocks", f"{b['particles']} particles, {b['ng']}³, {b['threads']} threads", b["paint_s"]["serial_sort"], b["paint_s"]["parallel_sort"], b["identical"]))
        elif b["what"] == "hdf5":
            c = b["cases"]
            rows.append(("PKDGRAV3 snapshot: HDF5 filters to none", f"{b['particles']} particles, {c['no_filter']['MB']:.0f} MB", c["pkdgrav3_filters"]["write_s"], c["no_filter"]["write_s"], c["no_filter"]["identical"]))
        elif b["what"] == "pkdruns":
            t = b["times"]
            last_p, last_u = b["patched_vs_unpatched"][-1], b["unpatched_vs_again"][-1]
            same = (f"as two unpatched runs: rms shift {last_p['rms_dx']:.3f} against {last_u['rms_dx']:.3f} Mpc/h at the "
                    f"last output, output 0 {'identical' if b['patched_vs_unpatched'][0]['identical'] else 'different'}")
            rows.append(("PKDGRAV3 run: snapshot writes, unpatched to patched", f"{t['patched']['snapshot_writes']} snapshots",
                         t["unpatched"]["snapshot_write_s"], t["patched"]["snapshot_write_s"], same))
            rows.append(("PKDGRAV3 run: wall time, unpatched to patched", "the whole run",
                         t["unpatched"]["pkdgrav_wall_s"], t["patched"]["pkdgrav_wall_s"], same))
        elif b["what"] == "products":
            L_extra.append(f"The products of {b['files']} outputs written by the code before R28 and after it, from the same snapshots and catalogues, have {b['identical']} of {b['columns']} columns identical bit for bit (`{name}`).")
        for what, inp, before, after, same in rows:
            verdict = same if isinstance(same, str) else ("yes" if same else "no")
            L.append(f"| {what} | {inp} | {before:.2f} | {after:.2f} | {before / after:.1f}× | {verdict} | {mach} | `{name}` |")
    L += ["", *L_extra, ""]
    return L


def neutral(obj):
    """Return `obj` with the home directory written ``~`` and a path under ``/tmp`` reduced to its file name, so that
    the page names no account."""
    if isinstance(obj, dict):
        return {k: neutral(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [neutral(v) for v in obj]
    if isinstance(obj, str):
        if obj.startswith("/tmp/"):
            return Path(obj).name
        return obj.replace(str(Path.home()), "~")
    return obj


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", nargs="+", default=[str(Path.home() / "data/prod_dmo_nbody/kraken-cpu")],
                    help="data directories (each with ledger/ and runs/); with several, each run is named with its directory")
    ap.add_argument("--suite", default=str(ROOT / "suite" / "suite.yaml"))
    ap.add_argument("--runs", nargs="*", help="runs to report (default: every run with a ledger and logs)")
    ap.add_argument("--name", default="timing")
    ap.add_argument("--bench", help="a directory of the JSON of tools/bench_r28.py")
    ap.add_argument("--out", default=str(OUT))
    a = ap.parse_args(argv)
    dirs = [Path(d).expanduser() for d in a.data]
    suite = {r["id"]: r for r in yaml.safe_load(Path(a.suite).read_text())["runs"]}
    rows, newest = [], 0.0
    for data in dirs:
        ids = a.runs or sorted(p.name for p in (data / "ledger").iterdir()
                               if p.is_dir() and (data / "runs" / p.name / "logs").is_dir())
        for rid in ids:
            if not (data / "ledger" / rid).is_dir():
                continue
            run = suite.get(rid) or {"id": rid, "code": "pkdgrav3" if "_pkd" in rid else "gadget4",
                                     "geometry": rid.split("_", 1)[1].split("_pkd")[0], "nodes": 1}
            r = run_report(data, run)
            if len(dirs) > 1:
                r["run"] = f"{rid} ({data.name})"
            r["summary"] = summary(r)
            rows.append(r)
            newest = max([newest, *(p.stat().st_mtime for p in (data / "ledger" / rid).glob("*.json"))])
    when = time.strftime("%Y-%m-%d", time.localtime(newest))
    out = Path(a.out)
    benches = {p.name: neutral(json.loads(p.read_text()))
               for p in sorted(Path(a.bench).expanduser().glob("bench_*.json"))} if a.bench else {}
    rows = neutral(rows)
    where = ", ".join(neutral(str(d)) for d in dirs)
    text = page(rows, when, where) + ("\n" + "\n".join(bench_page(benches)) if benches else "")
    write_json(out / f"{a.name}.json", {"data": [neutral(str(d)) for d in dirs], "read": when, "runs": rows,
                                        "benches": benches})
    write_text(out / f"{a.name}.md", text)
    print(f"wrote {out / a.name}.md")


if __name__ == "__main__":
    main()
