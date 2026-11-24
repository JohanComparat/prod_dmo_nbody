"""CHK7 of the checking campaign: complete runs at odd N against their even neighbours, through every stage.

    python tools/check_odd_runs.py <out> [--box 100] [--pairs 32:33,64:65] [--every 11] [--chunk 4]

A test suite (:func:`prod_dmo_nbody.suite.spec.test_suite`) of boxes of side `box` at each N of the pairs runs
through every stage under ``<out>/data``.
For each pair (even, odd), at every output: the gates of both runs (from the ledger), P_mm of the odd run over the
even one in the shells of fold 1 at k <= 0.1 and 0.3 h/Mpc, and the halo counts (200m) above 50 particles of the
even run in the bins with at least 100 haloes.
Writes ``<out>/odd_runs.json``.
"""

import argparse
import json
import os
import socket
import subprocess
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from prod_dmo_nbody import cli, site  # noqa: E402
from prod_dmo_nbody.io import store  # noqa: E402
from prod_dmo_nbody.io.atomic import write_json, write_text  # noqa: E402
from prod_dmo_nbody.suite import spec  # noqa: E402

KMAX = (0.1, 0.3)
MIN_HALOES = 100


def read(path):
    attrs, groups = store.read(path)
    return attrs, {g.path: (g.data, g.attrs) for g in groups}


def compare(pa, pb):
    """Return P_mm and the halo counts of product file `pb` (odd) over those of `pa` (even)."""
    attrs, a = read(pa)
    _, b = read(pb)
    mm_a, mm_b = a["spectra/mm"][0], b["spectra/mm"][0]
    out = {"z": float(1 / attrs["a"] - 1)}
    sa, sb = mm_a["fold"].data == 1, mm_b["fold"].data == 1
    ka, kb = mm_a["k"].data[sa], mm_b["k"].data[sb]
    pkb = np.interp(ka, kb, mm_b["pk"].data[sb])
    for kmax in KMAX:
        s = ka <= kmax
        w = mm_a["n_modes"].data[sa][s]
        out[f"pk_ratio_k{kmax}"] = float(np.average(pkb[s] / mm_a["pk"].data[sa][s], weights=w))
    if "hmf/200m" not in a or "hmf/200m" not in b:
        out["hmf_200m_ratio"] = None
        return out
    ha, hb = a["hmf/200m"][0], b["hmf/200m"][0]
    mp = a["hmf/200m"][1]["particle_mass"]
    s = (ha["counts"].data >= MIN_HALOES) & (ha["mass_edges"].data[:-1] >= 50 * mp)
    out["hmf_200m_ratio"] = (float(hb["counts"].data[s].sum() / ha["counts"].data[s].sum()) if s.any() else None)
    out["hmf_bins"] = int(s.sum())
    return out


def gates(ledger, rid):
    """Return {output: [(gate, passed)]} from the ledger records of a run."""
    res = {}
    for f in sorted((ledger / rid).glob("output_*.json")):
        d = json.loads(f.read_text())
        res[int(f.stem.split("_")[1])] = [(g["gate"], g["passed"]) for g in d.get("info", {}).get("gates", [])]
    return res


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out", type=Path)
    ap.add_argument("--box", type=float, default=100.0)
    ap.add_argument("--pairs", default="32:33,64:65")
    ap.add_argument("--every", type=int, default=11)
    ap.add_argument("--chunk", type=int, default=4)
    ap.add_argument("--mpi-extra", default="--oversubscribe --bind-to none",
                    help="options of mpirun (a job on part of a node has fewer slots than the site's cores)")
    args = ap.parse_args(argv)
    out = args.out.resolve()
    os.environ["PDN_DATA"] = str(out / "data")
    os.environ["PDN_RESTART"] = str(out / "data" / "restart")
    # a scratch directory of its own: on a node shared with production, the run IDs would be the same
    scratch = os.environ.get("PDN_SCRATCH") or site.resolve(strict=False).require("PDN_SCRATCH")
    os.environ["PDN_SCRATCH"] = str(Path(scratch) / "checks" / out.name)
    pairs = [tuple(int(x) for x in p.split(":")) for p in args.pairs.split(",")]
    ns = sorted({n for p in pairs for n in p})
    suite_path = out / "odd.yaml"
    out.mkdir(parents=True, exist_ok=True)
    s = spec.test_suite(spec.load(), boxes=tuple((args.box, n) for n in ns), every=args.every)
    write_text(suite_path, spec.dumps(s))
    ids = {int(r["id"].split("_N")[1]): r["id"] for r in s["runs"]}
    failed = []
    for n in ns:
        if cli.main(["run", ids[n], "--suite", str(suite_path), "--stage", "all", "--chunk", str(args.chunk),
                     f"--mpi-extra={args.mpi_extra}"]) != 0:
            failed.append(ids[n])
    runs, ledger = out / "data" / "runs", out / "data" / "ledger"
    res = {"check": "CHK7", "host": socket.gethostname(), "box": args.box, "failed": failed, "pairs": []}
    for even, odd in pairs:
        rows = []
        for k in range(len(s["outputs"]["a"])):
            pa, pb = (runs / ids[x] / "products" / f"out_{k:03d}.h5" for x in (even, odd))
            if pa.exists() and pb.exists():
                rows.append({"output": k, **compare(pa, pb)})
        res["pairs"].append({"even": ids[even], "odd": ids[odd], "outputs": rows,
                             "gates_even": gates(ledger, ids[even]), "gates_odd": gates(ledger, ids[odd])})
        for r in rows:
            print(f"{ids[odd]} / {ids[even]} z {r['z']:6.2f}: P_mm k<=0.1 {r['pk_ratio_k0.1']:.4f}, k<=0.3 "
                  f"{r['pk_ratio_k0.3']:.4f}, haloes {r['hmf_200m_ratio']}")
    res["code"] = subprocess.run(["git", "-C", str(ROOT), "describe", "--always", "--dirty"], capture_output=True,
                                 text=True).stdout.strip() or (ROOT / "DEPLOYED_FROM").read_text().strip()
    write_json(out / "odd_runs.json", res)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
