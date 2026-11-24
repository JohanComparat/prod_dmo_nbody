"""What is done and what remains: the ledger aggregated against the suite.

:func:`table` gives one row per run: the state of each stage, the outputs done, the core-hours predicted,
and an anomaly flag for a stage recorded ``running`` whose last record and whose lock heartbeat
(``runs/<id>/.lock/heartbeat``, refreshed every minute by the job that holds the run) are both older than
:data:`STALE_S` (a job that died without a word; a GADGET-4 part writes no record for hours).
:func:`summary` sums the rows per stage of the suite and in all.
:func:`next_runs` lists the runs ready for a job, in the suite's order.
"""

import time
from pathlib import Path

from prod_dmo_nbody.ledger import PENDING
from prod_dmo_nbody.suite import spec

STALE_S = 600.0
"""Age beyond which a ``running`` record whose run shows no newer record is flagged."""
STAGES = ("setup", "nbody", "finalise")


def _age_s(rec, now):
    t = rec.get("end") or rec.get("start")
    return now - time.mktime(time.strptime(t, "%Y-%m-%dT%H:%M:%S")) if t else float("inf")


def row(suite, run, ledger, now=None):
    """Return the status of one run entry of the suite."""
    now = time.time() if now is None else now
    items = ledger.items(run["id"])
    n_out = len(suite["outputs"]["a"])
    done = sum(1 for k, r in items.items() if k.startswith("output_") and r["state"] == "done")
    failed = sorted(int(k[7:]) for k, r in items.items()
                    if k.startswith("output_") and r["state"] in ("failed", "failed-gate"))
    states = {s: items[s]["state"] if s in items else PENDING for s in STAGES}
    newest = min((_age_s(r, now) for r in items.values()), default=float("inf"))
    hb = Path(ledger.root).parent / "runs" / run["id"] / ".lock" / "heartbeat"
    if hb.exists():
        newest = min(newest, now - hb.stat().st_mtime)
    stale = any(st == "running" for st in states.values()) and newest > STALE_S
    if states["finalise"] == "done":
        state = "done"
    elif any(st in ("failed", "failed-gate") for st in states.values()):
        state = next(st for st in states.values() if st in ("failed", "failed-gate"))
    elif all(st == PENDING for st in states.values()):
        state = PENDING
    else:
        state = "running" if any(st == "running" for st in states.values()) else "in progress"
    return {"id": run["id"], "stage": run["stage"], "priority": run["priority"], "state": state, **states,
            "outputs_done": done, "outputs": n_out, "failed_outputs": failed, "stale": stale,
            "core_hours_predicted": run["predicted"]["core_hours"]}


def table(suite, ledger, now=None):
    """Return the status rows of every run of the suite, in its order."""
    return [row(suite, r, ledger, now) for r in sorted(suite["runs"], key=lambda r: r["priority"])]


def summary(rows):
    """Return, per stage of the suite and in all: runs, runs done, outputs done and predicted core-hours done."""
    out = {}
    for s in (*spec.STAGES, "all"):
        rs = [r for r in rows if s in ("all", r["stage"])]
        out[s] = {"runs": len(rs), "done": sum(r["state"] == "done" for r in rs),
                  "outputs_done": sum(r["outputs_done"] for r in rs), "outputs": sum(r["outputs"] for r in rs),
                  "core_hours_done": sum(r["core_hours_predicted"] for r in rs if r["state"] == "done"),
                  "core_hours": sum(r["core_hours_predicted"] for r in rs)}
    return out


def next_runs(rows, stage=None):
    """Return the ids of the runs a job can take now: neither done, failed nor running, in the suite's order."""
    return [r["id"] for r in rows if r["state"] in (PENDING, "in progress") and (stage is None or r["stage"] == stage)]


def format_table(rows, only_active=False):
    """Return the status rows as text, one line per run."""
    lines = [f"{'run':<24} {'stage':<10} {'state':<12} {'setup':<8} {'nbody':<8} {'finalise':<8} {'outputs':>9}"]
    for r in rows:
        if only_active and r["state"] == PENDING:
            continue
        flag = "  STALE" if r["stale"] else ""
        bad = f"  failed outputs {r['failed_outputs']}" if r["failed_outputs"] else ""
        lines.append(f"{r['id']:<24} {r['stage']:<10} {r['state']:<12} {r['setup']:<8} {r['nbody']:<8} "
                     f"{r['finalise']:<8} {r['outputs_done']:>4}/{r['outputs']:<4}{flag}{bad}")
    return "\n".join(lines)
