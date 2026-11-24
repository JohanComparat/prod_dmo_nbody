"""CHK9 of the checking campaign (D36): a GADGET-4 twin started from PKDGRAV3's output 0, particle by particle.

    python tools/check_twin.py <out> [--box 250] [--n 128] [--every 11] [--chunk 4] [--compare-only]

A test suite (:func:`prod_dmo_nbody.suite.spec.test_suite` with ``pkdgrav=True``) of one box holds the PKDGRAV3
run at 0 eV (``_pkd000``, the transfer-function route, no radiation) and its GADGET-4 twin (``_twin000``), which
reads the kept output 0 of the PKDGRAV3 run as its initial conditions.
Both run through every stage with every output kept (``--keep-outputs all``), under ``<out>/data``.
Then, at every output, the particles of the two runs are matched by their IDs:

- the difference of the positions (periodic), in units of the mean spacing L/N: median, 90th and 99th percentiles
  and maximum;
- the difference of the velocities over the rms velocity of the PKDGRAV3 run;
- P_mm of the twin over that of the PKDGRAV3 run in the shells of fold 1 at k <= 0.1 and k <= 0.5 h/Mpc;
- the counts of haloes (200m) of the twin over those of the PKDGRAV3 run, in the bins with at least 100 of them.

Output 0 of the twin is GADGET-4's own write of the initial conditions it read, so its positions and velocities
equal those of the PKDGRAV3 run to float32 precision if the conversion of units is right.
Writes ``<out>/twin_campaign.json``.
"""

import argparse
import os
import socket
import subprocess
import sys
from pathlib import Path

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from prod_dmo_nbody import cli, site  # noqa: E402
from prod_dmo_nbody.io import store  # noqa: E402
from prod_dmo_nbody.io.atomic import write_json, write_text  # noqa: E402
from prod_dmo_nbody.suite import runid, spec  # noqa: E402

KMAX = (0.1, 0.5)
MIN_HALOES = 100


def read_particles(snapdir):
    """Return (ids, positions, velocities) of the snapshot files in `snapdir`, sorted by ID."""
    ids, pos, vel = [], [], []
    for f in sorted(Path(snapdir).glob("snapshot_*.hdf5")):
        with h5py.File(f, "r") as h:
            g = h["PartType1"]
            ids.append(g["ParticleIDs"][:])
            pos.append(g["Coordinates"][:].astype(np.float64))
            vel.append(g["Velocities"][:].astype(np.float64))
    ids, pos, vel = np.concatenate(ids), np.concatenate(pos), np.concatenate(vel)
    order = np.argsort(ids)
    return ids[order], pos[order], vel[order]


def particles(snap_a, snap_b, box, n):
    """Compare two snapshots particle by particle; return the statistics of the differences."""
    ia, xa, va = read_particles(snap_a)
    ib, xb, vb = read_particles(snap_b)
    if not np.array_equal(ia, ib):
        raise ValueError(f"{snap_a} and {snap_b} hold different particles")
    d = xb - xa
    d -= box * np.round(d / box)
    dr = np.sqrt((d**2).sum(axis=1)) / (box / n)
    dv = np.sqrt(((vb - va) ** 2).sum(axis=1))
    vrms = np.sqrt((va**2).sum(axis=1).mean())
    q = np.percentile(dr, [50, 90, 99])
    return {"n": int(ia.size), "dx_spacings": {"median": float(q[0]), "p90": float(q[1]), "p99": float(q[2]),
                                               "max": float(dr.max())},
            "dv_over_vrms": {"median": float(np.median(dv) / vrms), "max": float(dv.max() / vrms)},
            "vrms_kms": float(vrms)}


def products(path_a, path_b):
    """Return P_mm and the halo counts (200m) of product file `path_b` over those of `path_a`."""
    def read(path):
        attrs, groups = store.read(path)
        by = {g.path: g.data for g in groups}
        return attrs, by["spectra/mm"], by.get("hmf/200m")

    attrs, mm_a, h_a = read(path_a)
    _, mm_b, h_b = read(path_b)
    sel = (mm_a["fold"].data == 1) & (mm_a["n_modes"].data > 0)
    k = mm_a["k"].data[sel]
    r = mm_b["pk"].data[sel] / mm_a["pk"].data[sel]
    w = mm_a["n_modes"].data[sel]
    out = {"a": float(attrs["a"]), "z": float(1.0 / attrs["a"] - 1.0)}
    for kmax in KMAX:
        s = k <= kmax
        out[f"pk_ratio_k{kmax}"] = {"weighted_mean": float(np.average(r[s], weights=w[s])),
                                    "min": float(r[s].min()), "max": float(r[s].max()), "shells": int(s.sum())}
    if h_a is None or h_b is None:  # output 0: no haloes
        out["hmf_200m_ratio"] = {"bins": 0, "total": None, "min": None, "max": None}
        return out
    ca, cb = h_a["counts"].data, h_b["counts"].data
    s = ca >= MIN_HALOES
    out["hmf_200m_ratio"] = {"bins": int(s.sum()), "total": float(cb[s].sum() / ca[s].sum()) if s.any() else None,
                             "min": float((cb[s] / ca[s]).min()) if s.any() else None,
                             "max": float((cb[s] / ca[s]).max()) if s.any() else None}
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out", type=Path)
    ap.add_argument("--box", type=float, default=250.0, help="box side, Mpc/h")
    ap.add_argument("--n", type=int, default=128, help="particles per dimension")
    ap.add_argument("--every", type=int, default=11, help="every n-th output of the frozen suite")
    ap.add_argument("--chunk", type=int, default=4, help="outputs per part of the codes")
    ap.add_argument("--compare-only", action="store_true", help="do not run, compare the kept snapshots")
    args = ap.parse_args(argv)
    out = args.out.resolve()
    os.environ["PDN_DATA"] = str(out / "data")
    # a scratch directory of its own: on a node shared with production, the run IDs would be the same
    scratch = os.environ.get("PDN_SCRATCH") or site.resolve(strict=False).require("PDN_SCRATCH")
    os.environ["PDN_SCRATCH"] = str(Path(scratch) / "checks" / out.name)
    for name in ("PDN_RESTART",):  # a site default may hang on PDN_DATA: follow the override
        os.environ[name] = str(out / "data" / "restart")
    suite_path = out / "twin.yaml"
    s = spec.test_suite(spec.load(), boxes=((args.box, args.n),), every=args.every, pkdgrav=True)
    write_text(suite_path, spec.dumps(s))
    geom = s["geometries"][0]["name"]
    pkd = runid.make("c00", geom, "pkdgrav3", 0.0)
    twin = runid.make("c00", geom, twin=True)
    if not args.compare_only:
        for rid in (pkd, twin):
            rc = cli.main(["run", rid, "--suite", str(suite_path), "--stage", "all", "--chunk", str(args.chunk),
                           "--keep-outputs", "all"])
            if rc != 0:
                print(f"check_twin: {rid} failed", file=sys.stderr)
                return rc
    runs = out / "data" / "runs"
    rows = []
    for k in range(len(s["outputs"]["a"])):
        a_dir, b_dir = (runs / r / "snapshots" / f"snapdir_{k:03d}" for r in (pkd, twin))
        row = {"output": k, **products(runs / pkd / "products" / f"out_{k:03d}.h5",
                                       runs / twin / "products" / f"out_{k:03d}.h5")}
        row["particles"] = particles(a_dir, b_dir, args.box, args.n)
        rows.append(row)
        p = row["particles"]
        print(f"output {k:2d} z {row['z']:7.3f}: dx median {p['dx_spacings']['median']:.2e} max "
              f"{p['dx_spacings']['max']:.2e} spacings, dv/vrms median {p['dv_over_vrms']['median']:.2e}, "
              f"P_mm k<=0.1 {row['pk_ratio_k0.1']['weighted_mean']:.4f}, k<=0.5 "
              f"{row['pk_ratio_k0.5']['weighted_mean']:.4f}, haloes {row['hmf_200m_ratio']['total']}")
    code = subprocess.run(["git", "-C", str(ROOT), "describe", "--always", "--dirty"], capture_output=True,
                          text=True).stdout.strip() or (ROOT / "DEPLOYED_FROM").read_text().strip()
    write_json(out / "twin_campaign.json", {"check": "CHK9", "code": code, "host": socket.gethostname(),
                                            "box": args.box, "n": args.n, "pkdgrav": pkd, "twin": twin,
                                            "outputs": rows})
    return 0


if __name__ == "__main__":
    sys.exit(main())
