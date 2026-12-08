"""The ledger: one JSON record per stage and per output of every run, the single account of what is done.

Records live in ``$PDN_DATA/ledger/<run_id>/``: ``<stage>.json`` for a stage (setup, nbody, finalise) and
``output_<NNN>.json`` for an output analysed by the nbody stage.
A record holds its state (:data:`STATES`), the time it started and ended, the attempts made, the provenance
of the last attempt (:func:`prod_dmo_nbody.provenance.stamp`) and what the stage reports (``info``: wall
time, core-hours, bytes kept, the sha256 of a product file).
An item without a record is ``pending``.
Every write is atomic, so a job killed mid-write leaves the previous record.
``prod-dmo-nbody status`` aggregates the records against the suite.
"""

import json
import re
import time
from pathlib import Path

from prod_dmo_nbody import provenance
from prod_dmo_nbody.io.atomic import write_json

PENDING = "pending"
STATES = ("running", "done", "stopped", "failed", "failed-gate")
"""States of a record.

``stopped`` is a stage that its job left unfinished at the job's time limit, for the next job to continue;
``failed-gate`` is a run stopped by a physics gate, which a resubmission does not clear.
"""
_ITEM = re.compile(r"^(setup|nbody|finalise|export|output_\d{3})$")


def output_item(k):
    """Return the ledger item of output `k`: ``output_NNN``."""
    return f"output_{int(k):03d}"


def _now():
    return time.strftime("%Y-%m-%dT%H:%M:%S")


class Ledger:
    """The records under `root` (``$PDN_DATA/ledger``)."""

    def __init__(self, root):
        self.root = Path(root)

    def path(self, run, item):
        """Return the file of a record; raise ValueError on an unknown item name."""
        if not _ITEM.match(item):
            raise ValueError(f"unknown ledger item {item!r}: a stage (setup, nbody, finalise, export) or output_NNN")
        return self.root / run / f"{item}.json"

    def get(self, run, item):
        """Return the record of `item` of `run`, or None if it has none."""
        p = self.path(run, item)
        return json.loads(p.read_text()) if p.exists() else None

    def state(self, run, item):
        """Return the state of `item` of `run`: one of :data:`STATES`, or ``pending``."""
        rec = self.get(run, item)
        return rec["state"] if rec else PENDING

    def start(self, run, item, **info):
        """Record that `item` of `run` starts now (state ``running``) and return the record."""
        old = self.get(run, item) or {}
        rec = {"run": run, "item": item, "state": "running", "start": _now(), "end": None,
               "attempts": int(old.get("attempts", 0)) + 1, "provenance": provenance.stamp(), "info": info}
        write_json(self.path(run, item), rec)
        return rec

    def finish(self, run, item, state="done", **info):
        """Record that `item` of `run` ended in `state`, adding `info` to the record; return the record."""
        if state not in STATES[1:]:
            raise ValueError(f"a record ends in one of {', '.join(STATES[1:])}, not {state!r}")
        rec = self.get(run, item) or {"run": run, "item": item, "start": None, "attempts": 1,
                                      "provenance": provenance.stamp(), "info": {}}
        rec.update(state=state, end=_now())
        rec["info"] = {**rec.get("info", {}), **info}
        write_json(self.path(run, item), rec)
        return rec

    def annotate(self, run, item, **info):
        """Add `info` to the record of `item` of `run`, leaving its state and times; return the record.

        Raise KeyError if the item has no record.
        """
        rec = self.get(run, item)
        if rec is None:
            raise KeyError(f"{run}: no record of {item}")
        rec["info"] = {**rec.get("info", {}), **info}
        write_json(self.path(run, item), rec)
        return rec

    def items(self, run):
        """Return {item: record} of every record of `run`."""
        d = self.root / run
        if not d.is_dir():
            return {}
        return {p.stem: json.loads(p.read_text()) for p in sorted(d.glob("*.json")) if _ITEM.match(p.stem)}

    def outputs(self, run, state=None):
        """Return {k: record} of the outputs of `run`, only those in `state` if given."""
        return {int(item[7:]): rec for item, rec in self.items(run).items()
                if item.startswith("output_") and (state is None or rec["state"] == state)}

    def runs(self):
        """Return the runs that have records, sorted."""
        return sorted(p.name for p in self.root.iterdir() if p.is_dir()) if self.root.is_dir() else []
