"""Inventory of the runs under a data directory: what was run and which products are there to read.

:func:`run_inventory` reads the ledger records, the kept files and the manifest of one run under `data`
(``$PDN_DATA``, or its copy ``$PDN_DATA/<host>`` that ``jobs/fetch.sh`` brings to the laptop).
:func:`inventory` returns one entry per run found in ``data/runs`` or ``data/ledger``.
"""

import json
import re
from pathlib import Path

RUN_ID = re.compile(r"^(c\d{2})_(L(\d{4})_N(\d{4}))(?:_(pkd|twin)(\d{3}))?$")
"""A run identifier: cosmology, geometry (box side in Mpc/h, cube root of the particle number) and optional suffix."""

KEPT = ("products", "catalogues", "lightcone")
"""The directories of a run whose files the manifest lists."""


def parse_run_id(run):
    """Return the cosmology, geometry, box side (Mpc/h), N, code and neutrino mass (eV) named by a run identifier.

    The neutrino mass is None for a GADGET-4 run of the suite; raise ValueError on another name.
    """
    m = RUN_ID.match(run)
    if not m:
        raise ValueError(f"not a run identifier: {run!r}")
    cosmology, geometry, box, n, suffix, digits = m.groups()
    return {"cosmology": cosmology, "geometry": geometry, "box": int(box), "n": int(n),
            "code": "PKDGRAV3" if suffix == "pkd" else "GADGET-4",
            "twin": suffix == "twin",
            "mnu_ev": int(digits) / 100 if suffix else None}


def _read(path):
    return json.loads(path.read_text()) if path.exists() else None


def run_inventory(data, run):
    """Return what the run `run` holds under `data`, as a dict.

    Keys: the fields of :func:`parse_run_id`; ``state`` (``done`` once finalise is done, else the state of the nbody
    stage; without a ledger, ``done`` with a manifest, which finalise writes last, else ``pending``); ``last_record``
    (latest end of a record, None without any); ``outputs`` and ``outputs_done`` (ledger records of outputs, and
    those done);
    ``gaps`` (outputs recorded done without a product) and ``unlinked`` (outputs whose Rockstar ran unlinked);
    ``z_min`` and ``z_max`` (redshift range of the outputs done with a product, None without any);
    ``product_files`` and ``product_bytes`` (the ``out_<NNN>.h5`` files present); ``catalogues`` (``out_<k>.list.gz``
    files present), ``trees`` and ``hlists`` (files of the merger trees present); ``kept`` (files and bytes that the
    manifest lists in each directory of :data:`KEPT`, None before finalise); ``shells`` (light-cone shells that
    finalise recorded) and ``git_hash`` (first seven characters of the hash of the last record).
    """
    data = Path(data)
    out = {"run": run, **parse_run_id(run)}
    led = data / "ledger" / run
    records = {p.stem: json.loads(p.read_text()) for p in sorted(led.glob("*.json"))} if led.is_dir() else {}
    outputs = {k: r for k, r in records.items() if k.startswith("output_")}
    done = {k: r for k, r in outputs.items() if r["state"] == "done"}
    finalise, nbody = records.get("finalise"), records.get("nbody")
    ends = [r["end"] for r in records.values() if r.get("end")]
    out["last_record"] = max(ends) if ends else None
    out["outputs"], out["outputs_done"] = len(outputs), len(done)
    out["gaps"] = sorted(int(k[7:]) for k, r in done.items() if "gap" in r["info"])
    out["unlinked"] = sorted(int(k[7:]) for k, r in done.items() if r["info"].get("rockstar_linked") is False)
    z = [1.0 / r["info"]["a"] - 1.0 for k, r in done.items() if "gap" not in r["info"] and "a" in r["info"]]
    out["z_min"], out["z_max"] = (round(min(z), 3), round(max(z), 3)) if z else (None, None)

    root = data / "runs" / run
    products = sorted((root / "products").glob("out_*.h5"))
    out["product_files"], out["product_bytes"] = len(products), sum(p.stat().st_size for p in products)
    out["catalogues"] = len(list((root / "catalogues").glob("out_*.list.gz")))
    out["trees"] = len(list((root / "catalogues" / "trees").glob("*")))
    out["hlists"] = len(list((root / "catalogues" / "hlists").glob("*")))
    manifest = _read(root / "manifest.json")
    if finalise and finalise["state"] == "done":
        out["state"] = "done"
    elif nbody:
        out["state"] = nbody["state"]
    else:
        out["state"] = "done" if manifest else "pending"
    out["kept"] = None
    if manifest:
        out["kept"] = {d: {"files": 0, "bytes": 0} for d in KEPT}
        for path, f in manifest["files"].items():
            top = path.split("/")[0]
            if top in out["kept"]:
                out["kept"][top]["files"] += 1
                out["kept"][top]["bytes"] += int(f["bytes"])
    out["shells"] = finalise["info"].get("n_shells") if finalise else None
    last = finalise or nbody
    out["git_hash"] = last["provenance"]["git_hash"][:7] if last else None
    return out


def inventory(data):
    """Return :func:`run_inventory` of every run with a directory in ``data/runs`` or ``data/ledger``, sorted by name.

    A directory whose name is no run identifier is left out.
    """
    data = Path(data)
    names = set()
    for sub in ("runs", "ledger"):
        if (data / sub).is_dir():
            names |= {p.name for p in (data / sub).iterdir() if p.is_dir() and RUN_ID.match(p.name)}
    return [run_inventory(data, run) for run in sorted(names)]
