"""Time one halo mesh of the analysis (paint, transform, shells) against threads and concurrent processes, as JSON.

    python tools/bench_mesh.py <out.json> [--ng 460,752,1024] [--threads 1,8,24,48,96,192] [--procs 1,2,4,8,16]

Each step is what :func:`prod_dmo_nbody.analysis.bias.halo_spectra` does per mass bin: the haloes of the bin
painted on two interlaced meshes, :meth:`~prod_dmo_nbody.analysis.mesh.Mesh.modes` and the shells of the power spectrum.
``single`` holds the wall time of one step per mesh side and thread count (the median of `repeat`); ``concurrent``
the throughput of `procs` processes sharing the cores of the node, each with cores / procs threads, at each side.
"""

import argparse
import multiprocessing as mp
import os
import platform
import time

import numpy as np

HALOS = 30_000
BOX = 480.0


def step(ng, threads, seed=0):
    import numba

    from prod_dmo_nbody.analysis import spectra
    from prod_dmo_nbody.analysis.mesh import Mesh

    numba.set_num_threads(threads)
    pos = np.random.default_rng(seed).uniform(0, BOX, (HALOS, 3))
    t0 = time.perf_counter()
    d = Mesh(BOX, ng).add(pos).modes(threads)
    t1 = time.perf_counter()
    spectra.shells(d, BOX, ng)
    t2 = time.perf_counter()
    return {"modes_s": t1 - t0, "shells_s": t2 - t1, "total_s": t2 - t0}


def worker(args):
    ng, threads, n = args
    t = time.perf_counter()
    for i in range(n):
        step(ng, threads, seed=i)
    return time.perf_counter() - t


def main(argv=None):
    from prod_dmo_nbody import parallel
    from prod_dmo_nbody.io.atomic import write_json

    p = argparse.ArgumentParser()
    p.add_argument("out")
    p.add_argument("--ng", default="460,752,1024")
    p.add_argument("--threads", default="1,8,24,48,96,192")
    p.add_argument("--procs", default="1,2,4,8,16")
    p.add_argument("--repeat", type=int, default=3)
    p.add_argument("--meshes", type=int, default=16, help="meshes per concurrent test, shared by the processes")
    a = p.parse_args(argv)
    cores = parallel.cores()
    ngs = [int(x) for x in a.ng.split(",")]
    res = {"host": platform.node(), "cores": cores, "halos": HALOS, "box": BOX, "single": [], "concurrent": []}
    step(64, 1)  # numba compiles once
    for ng in ngs:
        for t in (int(x) for x in a.threads.split(",")):
            if t > cores:
                continue
            runs = [step(ng, t) for _ in range(a.repeat)]
            med = {k: float(np.median([r[k] for r in runs])) for k in runs[0]}
            res["single"].append({"ng": ng, "threads": t, **med})
            print(f"ng {ng} threads {t}: {med['total_s']:.2f} s (modes {med['modes_s']:.2f})", flush=True)
    ctx = mp.get_context("spawn")
    for ng in ngs:
        for n_p in (int(x) for x in a.procs.split(",")):
            t_each = max(1, cores // n_p)
            per = int(np.ceil(a.meshes / n_p))
            with ctx.Pool(n_p) as pool:
                pool.map(worker, [(64, 1, 1)] * n_p)  # imports and compilation in every process, untimed
                wall = max(pool.map(worker, [(ng, t_each, per)] * n_p))
            res["concurrent"].append({"ng": ng, "procs": n_p, "threads": t_each, "meshes": per * n_p, "wall_s": wall,
                                      "s_per_mesh": wall / (per * n_p)})
            print(f"ng {ng} {n_p} x {t_each}: {wall / (per * n_p):.2f} s per mesh", flush=True)
    write_json(a.out, res)
    return 0


if __name__ == "__main__":
    os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")
    raise SystemExit(main())
