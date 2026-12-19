"""Time the changes of R28 against the code they replace, check that their results are equal, and write the JSON.

    python tools/bench_r28.py catalogue <out_k.list[.gz]> --box L --out bench_catalogue.json
    python tools/bench_r28.py sigma <plin.json> --catalogue <out_k.list[.gz]> --out bench_sigma.json
    python tools/bench_r28.py paint --n 16777216 --ng 512 --out bench_paint.json
    python tools/bench_r28.py hdf5 --n 16777216 --dir <scratch dir> --out bench_hdf5.json

``catalogue``: the reader (``numpy.loadtxt`` before, pyarrow now) and :func:`~prod_dmo_nbody.io.rockstar.ultimate_hosts`
(a loop over scipy's ``query_ball_point`` before, a cell list in numba now) on a real catalogue.
``sigma``: sigma(M) of every halo above 50 particles at the four mass definitions, as beta^NL takes it, one radius at
a time before, the distinct radii now.
``paint``: one chunk of particles painted on one mesh, the slabs sorted serially before, in parallel blocks now.
``pkdruns``: runs of one box by PKDGRAV3 with and without ``hdf5_nofilter.patch``, and a second run without it:
the time of PKDGRAV3 and of its snapshot writes, and the differences between the runs output by output (periodic
distance between the same particles, P_mm and the counts of ``hmf/200m``), so that the patched run departs from
the unpatched one by no more than two unpatched runs do.
``products``: two directories of product files of the same snapshots, written by the code before and after the
changes: the columns compared one by one, bit for bit.
``hdf5``: the datasets of a PKDGRAV3 snapshot written with its filters (shuffle, deflate 9, fletcher32, chunks of
65 536 x 1), without them (``nbody/pkdgrav3/hdf5_nofilter.patch``) and contiguous.
Each result holds the times, the equality of the results and the machine (cores, load).
"""

import argparse
import json
import os
import time
from pathlib import Path

import numpy as np

from prod_dmo_nbody.io.atomic import write_json

MASS = {"vir": "Mvir", "200m": "M200b", "200c": "M200c", "500c": "M500c"}


def machine():
    """Return the cores this process may use and the load of the machine."""
    return {"cores": len(os.sched_getaffinity(0)), "load_1min": os.getloadavg()[0], "host": os.uname().nodename}


def timed(f, *a, **k):
    t = time.perf_counter()
    out = f(*a, **k)
    return out, time.perf_counter() - t


# --- the code before R28 -------------------------------------------------------------------------------------
def read_loadtxt(path, names):
    from prod_dmo_nbody.io import rockstar

    cols = rockstar.columns(path)
    data = np.loadtxt(path, comments="#", usecols=[cols.index(n) for n in names], ndmin=2)
    return {n: np.ascontiguousarray(data[:, i]) for i, n in enumerate(names)}


def ultimate_hosts_tree(pos, rvir, mass, box):
    from scipy.spatial import cKDTree

    n = len(mass)
    up = np.full(n, -2, dtype=np.int64)
    order = np.argsort(-np.asarray(mass), kind="stable")
    rank = np.empty(n, dtype=np.int64)
    rank[order] = np.arange(n)
    wrapped = np.mod(pos, box)
    tree = cKDTree(wrapped, boxsize=box)
    for i, near in zip(order, tree.query_ball_point(wrapped[order], np.asarray(rvir)[order]), strict=True):
        if up[i] == -2:
            up[i] = -1
        root = i if up[i] == -1 else up[i]
        near = np.asarray(near, dtype=np.int64)
        near = near[(rank[near] > rank[i]) & (up[near] == -2)]
        up[near] = root
    return up


def sigma_r_each(k, pk, r, block=4096):
    from prod_dmo_nbody import linear

    r = np.atleast_1d(np.asarray(r, float))
    dlnk = np.diff(np.log(k))[None, :]
    out = np.empty(len(r))
    for i0 in range(0, len(r), block):
        rb = r[i0 : i0 + block]
        f = k[None, :] ** 3 * pk[None, :] * linear.tophat(k[None, :] * rb[:, None]) ** 2 / (2.0 * np.pi**2)
        out[i0 : i0 + len(rb)] = np.sqrt(np.sum(0.5 * (f[:, 1:] + f[:, :-1]) * dlnk, axis=1))
    return out


def paint_serial(rho, pos, box, shift=0.0):
    from prod_dmo_nbody.analysis import mesh

    ng = rho.shape[0]
    inv_cell = ng / box
    ix = (np.floor(pos[:, 0] * inv_cell - shift).astype(np.int64) % ng).astype(np.int32)
    order, starts = mesh._slab_order(ix, ng)
    mesh._paint(pos, np.empty(0), order, starts, ng, inv_cell, shift, rho)
    return rho


# --- the benchmarks ------------------------------------------------------------------------------------------
def bench_catalogue(path, box):
    from prod_dmo_nbody.io import rockstar

    names = rockstar.COLUMNS
    old, t_old = timed(read_loadtxt, path, names)
    new, t_new = timed(rockstar.read, path, names)
    same_read = all(np.array_equal(old[n], new[n]) for n in names)
    pos = np.mod(np.stack([new["X"], new["Y"], new["Z"]], axis=1), box)
    rvir = 1e-3 * new["Rvir"]
    rockstar.ultimate_hosts(pos[:10], rvir[:10], new["Mvir"][:10], box)  # numba's compilation or cache, untimed
    up_old, u_old = timed(ultimate_hosts_tree, pos, rvir, new["Mvir"], box)
    up_new, u_new = timed(rockstar.ultimate_hosts, pos, rvir, new["Mvir"], box)
    return {"catalogue": str(path), "haloes": len(new["Mvir"]), "distinct": int((up_new == -1).sum()),
            "read_s": {"loadtxt": t_old, "pyarrow": t_new}, "read_identical": bool(same_read),
            "ultimate_hosts_s": {"query_ball_point": u_old, "cell_list": u_new},
            "ultimate_hosts_identical": bool(np.array_equal(up_old, up_new))}


def bench_sigma(plin_path, catalogue, box, n, omega_m, min_particles=50):
    from prod_dmo_nbody import cosmology, linear
    from prod_dmo_nbody.io import rockstar

    pl = json.loads(Path(plin_path).read_text())
    k, pk = np.asarray(pl["k"], float), np.asarray(pl["pk"], float)
    cat = rockstar.read(catalogue, tuple(MASS.values()))
    m_min = min_particles * float(cosmology.particle_mass(box, n, omega_m))
    out = {"catalogue": str(catalogue), "table_k": len(k), "m_min": m_min, "per_definition": {}}
    t_old = t_new = 0.0
    same = True
    for mdef, col in MASS.items():
        m = cat[col][cat[col] >= m_min]
        r = (3.0 * m / (4.0 * np.pi * cosmology.rho_m(omega_m))) ** (1.0 / 3.0)
        a, dt_old = timed(sigma_r_each, k, pk, r)
        b, dt_new = timed(linear.sigma_r, k, pk, r)
        same &= bool(np.array_equal(a, b))
        t_old, t_new = t_old + dt_old, t_new + dt_new
        out["per_definition"][mdef] = {"haloes": len(m), "distinct_masses": len(np.unique(m)), "each_s": dt_old,
                                       "distinct_s": dt_new}
    out.update(each_s=t_old, distinct_s=t_new, identical=same)
    return out


def bench_paint(n, ng, box=1000.0, repeat=3):
    from prod_dmo_nbody.analysis import mesh

    rng = np.random.default_rng(1)
    pos = np.mod(rng.normal(box / 2, box / 5, (n, 3)), box)
    mesh.paint(np.zeros((8, 8, 8)), pos[:100], box)  # compilation or cache, untimed
    paint_serial(np.zeros((8, 8, 8)), pos[:100], box)
    best = {"serial_sort": np.inf, "parallel_sort": np.inf}
    for _ in range(repeat):
        a, dt = timed(paint_serial, np.zeros((ng,) * 3), pos, box, 0.5)
        best["serial_sort"] = min(best["serial_sort"], dt)
        b, dt = timed(mesh.paint, np.zeros((ng,) * 3), pos, box, 0.5)
        best["parallel_sort"] = min(best["parallel_sort"], dt)
    import numba

    return {"particles": n, "ng": ng, "threads": numba.get_num_threads(), "paint_s": best,
            "identical": bool(np.array_equal(a, b))}


def bench_hdf5(n, directory):
    import h5py

    rng = np.random.default_rng(0)
    box = 1000.0
    pos = np.sort(rng.random((n, 3)), axis=0) * box - box / 2
    vel = (rng.standard_normal((n, 3)) * 300).astype(np.float32)
    ids = np.arange(n, dtype=np.uint64)
    cases = {"pkdgrav3_filters": dict(shuffle=True, compression="gzip", compression_opts=9, fletcher32=True),
             "no_filter": {}, "contiguous": None}
    out = {"particles": n, "cases": {}}
    for name, kw in cases.items():
        f = Path(directory) / f"bench_{name}.h5"
        t = time.perf_counter()
        with h5py.File(f, "w") as h:
            for dname, arr in (("Coordinates", pos), ("Velocities", vel), ("ParticleIDs", ids)):
                if kw is None:
                    h.create_dataset(dname, data=arr)
                else:
                    chunks = (65536, 1) if arr.ndim == 2 else (65536,)
                    h.create_dataset(dname, data=arr, chunks=chunks, maxshape=(None, *arr.shape[1:]), **kw)
        os.sync()
        w = time.perf_counter() - t
        with h5py.File(f) as h:
            back, r = timed(lambda h=h: h["Coordinates"][:])
        mb = f.stat().st_size / 1e6
        out["cases"][name] = {"write_s": w, "read_s": r, "MB": mb, "MB_per_s": mb / w,
                              "identical": bool(np.array_equal(back, pos))}
        f.unlink()
    return out


def _snapshot(run, k):
    from prod_dmo_nbody.io import snapshots

    files = snapshots.snapshot_files(Path(run) / "snapshots" / f"snapdir_{k:03d}")
    chunks = list(snapshots.iter_chunks(files, ("Coordinates", "ParticleIDs")))
    ids = np.concatenate([c["ParticleIDs"] for c in chunks])
    pos = np.concatenate([c["Coordinates"] for c in chunks]).astype(np.float64)
    o = np.argsort(ids)
    return ids[o], pos[o]


def _products(run, k):
    from prod_dmo_nbody.io import store

    p = Path(run) / "products" / f"out_{k:03d}.h5"
    return {g.path: g for g in store.read(p)[1]} if p.exists() else None


def compare_runs(a, b, box):
    """Return the differences between two runs of one box, output by output."""
    out = []
    k = 0
    while all((Path(r) / "snapshots" / f"snapdir_{k:03d}").exists() for r in (a, b)):
        ia, pa = _snapshot(a, k)
        ib, pb = _snapshot(b, k)
        d = np.mod(pa - pb + box / 2, box) - box / 2
        row = {"output": k, "same_ids": bool(np.array_equal(ia, ib)), "identical": bool(np.array_equal(pa, pb)),
               "rms_dx": float(np.sqrt((d**2).sum(axis=1).mean())), "max_dx": float(np.sqrt((d**2).sum(axis=1)).max())}
        ga, gb = _products(a, k), _products(b, k)
        if ga and gb:
            pk_a, pk_b = ga["spectra/mm"].data["pk"].data, gb["spectra/mm"].data["pk"].data
            row["pmm_max_rel"] = float(np.max(np.abs(pk_b / pk_a - 1)))
            if "hmf/200m" in ga:
                row["hmf_200m_counts"] = [int(ga["hmf/200m"].data["counts"].data.sum()),
                                          int(gb["hmf/200m"].data["counts"].data.sum())]
        out.append(row)
        k += 1
    return out


def bench_pkdruns(patched, unpatched, again, box):
    import re

    from prod_dmo_nbody import timing

    def times(run):
        logs = Path(run) / "logs"
        writes = [float(x) for f in sorted(logs.glob("pkdgrav.p*.log"))
                  for x in re.findall(r"successfully written, Wallclock: ([\d.]+) secs", f.read_text())]
        wall = sum(timing.report(t).get("wall_time_s", 0.0) for t in logs.glob("pkdgrav.p*.time"))
        return {"pkdgrav_wall_s": wall, "snapshot_writes": len(writes), "snapshot_write_s": sum(writes)}

    return {"runs": {"patched": str(patched), "unpatched": str(unpatched), "unpatched_again": str(again)},
            "times": {"patched": times(patched), "unpatched": times(unpatched), "unpatched_again": times(again)},
            "patched_vs_unpatched": compare_runs(unpatched, patched, box),
            "unpatched_vs_again": compare_runs(unpatched, again, box)}


def compare_products(a, b):
    from prod_dmo_nbody.io import store

    out = {"before": str(a), "after": str(b), "files": 0, "columns": 0, "identical": 0, "different": []}
    for fa in sorted(Path(a).glob("out_*.h5")):
        fb = Path(b) / fa.name
        if not fb.exists():
            continue
        out["files"] += 1
        ga = {g.path: g for g in store.read(fa)[1]}
        gb = {g.path: g for g in store.read(fb)[1]}
        for path in sorted(set(ga) | set(gb)):
            if path not in ga or path not in gb:
                out["different"].append(f"{fa.name}:{path} (missing)")
                continue
            for col, c in ga[path].data.items():
                out["columns"] += 1
                x, y = np.asarray(c.data), np.asarray(gb[path].data[col].data)
                same = x.shape == y.shape and np.array_equal(x, y, equal_nan=x.dtype.kind in "fc")
                out["identical"] += int(same)
                if not same:
                    out["different"].append(f"{fa.name}:{path}/{col}")
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("what", choices=("catalogue", "sigma", "paint", "hdf5", "pkdruns", "products"))
    ap.add_argument("--dirs", nargs=2, help="products: the directories of product files before and after")
    ap.add_argument("--runs", nargs=3, help="pkdruns: the run directories patched, unpatched, unpatched again")
    ap.add_argument("path", nargs="?")
    ap.add_argument("--box", type=float)
    ap.add_argument("--n", type=int)
    ap.add_argument("--particles-per-side", type=int)
    ap.add_argument("--omega-m", type=float, default=0.3089)
    ap.add_argument("--catalogue")
    ap.add_argument("--ng", type=int, default=512)
    ap.add_argument("--dir", default=".")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    if a.what == "catalogue":
        res = bench_catalogue(a.path, a.box)
    elif a.what == "sigma":
        res = bench_sigma(a.path, a.catalogue, a.box, a.particles_per_side, a.omega_m)
    elif a.what == "paint":
        res = bench_paint(a.n, a.ng)
    elif a.what == "products":
        res = compare_products(*a.dirs)
    elif a.what == "pkdruns":
        res = bench_pkdruns(*a.runs, a.box)
    else:
        res = bench_hdf5(a.n, a.dir)
    res.update(what=a.what, time=time.strftime("%Y-%m-%dT%H:%M:%S"), machine=machine())
    write_json(a.out, res)
    print(json.dumps(res, indent=1, default=str))


if __name__ == "__main__":
    main()
