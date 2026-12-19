"""The products of one output of a run on several nodes, computed by MPI ranks on every node.

    python -m mpi4py -m prod_dmo_nbody.stages.analyse <run> <output> --suite S --inventory J --info I
        [--catalogue C] [--previous P]

The nbody stage starts this program with :class:`~prod_dmo_nbody.nodes.Launcher` once the snapshot files of the
output are listed (:func:`prod_dmo_nbody.nodeops.inventory`, written to `J`) and Rockstar has run.
Each rank reads the files on its own node's disk (``PDN_SCRATCH``), shared among the ranks of that node, and
:func:`prod_dmo_nbody.analysis.output.products` sums the meshes and histograms over all ranks.
Rank 0 then writes ``products/out_<NNN>.h5`` and, to `I`, what the ledger records of the products.
"""

import argparse
import json
import sys
import time
from pathlib import Path

from prod_dmo_nbody import nodes, parallel, timing
from prod_dmo_nbody.io.atomic import write_json


def own_files(inv, node, local_dir, comm=None):
    """Return the files of the inventory `inv` on node `node` that this rank reads, under `local_dir`.

    The ranks of one node share its files in turn: the i-th rank of the node reads files i, i + n, ...
    """
    names = [name for name, f in inv["files"].items() if f["node"] == node]
    if comm is None:
        return [Path(local_dir) / n for n in names]
    sub = comm.Split(node, comm.Get_rank())
    mine = names[sub.Get_rank():: sub.Get_size()]
    sub.Free()
    return [Path(local_dir) / n for n in mine]


def threads_per_rank(comm=None, node=0):
    """Return the threads of each rank: the cores of the process over the ranks of its node (at least 1)."""
    if comm is None:
        return parallel.cores()
    sub = comm.Split(node, comm.Get_rank())
    n = sub.Get_size()
    sub.Free()
    return max(1, parallel.cores() // n)


def analyse(ctx, k, inv, catalogue=None, comm=None, node=0, local_dir=None, previous=None):
    """Compute and, on rank 0, write the products of output `k`; return (product path, info) on rank 0, else None.

    `local_dir` is the snapshot's directory on this node's disk, ``$PDN_SCRATCH/<run>/snapdir_<NNN>`` by
    default.
    `previous` is the catalogue of output `k` - 1 with its descendants, for the accretion groups
    (:func:`accretion_task`).
    """
    import numba

    from prod_dmo_nbody.analysis import halotable, output, profiles
    from prod_dmo_nbody.io import store
    from prod_dmo_nbody.stages import setup as setup_stage
    from prod_dmo_nbody.stages.nbody import initial_field

    rank, _ = parallel.rank_size(comm)
    workers = threads_per_rank(comm, node)
    numba.set_num_threads(min(workers, numba.config.NUMBA_NUM_THREADS))
    local_dir = local_dir or ctx.layout.scratch / f"snapdir_{k:03d}"
    files = own_files(inv, node, local_dir, comm)
    extra = {}
    clock = timing.PhaseClock()
    if k >= 1 and rank == 0:  # P_lin and output 0 are read where the halo products are computed
        with clock("inputs"):
            extra = {"plin": setup_stage.read_plin(ctx), "initial": initial_field(ctx)}
    groups, info = output.products(files, box=ctx.box, n=ctx.n, particle_mass=ctx.particle_mass,
                                   catalogue=catalogue, omega_m=ctx.cosmo["omega_m"],
                                   table_seed=halotable.seed(ctx.id, k), profile_seed=profiles.seed(ctx.id, k),
                                   comm=comm, own_files=True, workers=workers,
                                   accretion=accretion_task(ctx, k, catalogue, previous) if rank == 0 else None,
                                   clock=clock, **extra)
    peak = timing.peak_rss_gib()
    peak_sum = parallel.sum_scalar(peak, comm)
    peak_max = peak if comm is None else comm.allreduce(peak, op=_max_op())
    phases = clock.as_info(comm)
    if rank != 0:
        return None
    path = ctx.layout.products / f"out_{k:03d}.h5"
    t0, c0 = time.perf_counter(), timing.cpu_s()
    store.write(path, output.root_attrs(ctx.id, k, inv["a"], ctx.suite_sha256, ctx.code_version()), groups)
    phases["phases_s"]["write"] = round(time.perf_counter() - t0, 3)  # rank 0 alone writes
    phases["phases_cpu_s"]["write"] = round(timing.cpu_s() - c0, 1)
    phases["phases_rss_gib"]["write"] = round(timing.peak_rss_gib(), 2)
    info.update(phases)
    info["ranks"] = parallel.rank_size(comm)[1]
    info["peak_rss_gib"] = {"sum": round(peak_sum, 2), "max_rank": round(peak_max, 2)}
    return path, info


def accretion_task(ctx, k, catalogue, previous=None):
    """Return the :class:`~prod_dmo_nbody.analysis.accretion.Task` of output `k`, None without a catalogue.

    The state files of the main branches lie with Rockstar's working files, ``$PDN_RESTART/<run>/rockstar``.
    """
    from prod_dmo_nbody.analysis import accretion

    if catalogue is None:
        return None
    return accretion.Task(int(k), Path(previous) if previous is not None else None, ctx.layout.rockstar,
                          float(ctx.cosmo["h"]))


def _max_op():
    from mpi4py import MPI

    return MPI.MAX


def main(argv=None):
    """Compute the products of one output on the ranks of the job; rank 0 writes them and the info."""
    from prod_dmo_nbody.stages.context import Context

    p = argparse.ArgumentParser(prog="python -m mpi4py -m prod_dmo_nbody.stages.analyse")
    p.add_argument("run")
    p.add_argument("output", type=int)
    p.add_argument("--suite", required=True)
    p.add_argument("--inventory", required=True, help="the JSON of prod_dmo_nbody.nodeops inventory")
    p.add_argument("--info", required=True, help="the JSON written by rank 0: product path and info")
    p.add_argument("--catalogue", help="Rockstar's out_<k>.list of the output")
    p.add_argument("--previous", help="Rockstar's out_<k-1>.list with the descendants, for the accretion groups")
    p.add_argument("--local-dir", help="the snapshot's directory on this node (default $PDN_SCRATCH/<run>/snapdir_<k>)")
    args = p.parse_args(argv)
    comm = parallel.world()
    ctx = Context.load(args.run, suite_path=args.suite)
    inv = json.loads(Path(args.inventory).read_text())
    hostfile = ctx.layout.output / "hostfile"
    node = nodes.my_node(hostfile if hostfile.exists() else None)
    out = analyse(ctx, args.output, inv, args.catalogue, comm, node, args.local_dir, args.previous)
    if out is not None:
        write_json(args.info, {"product": str(out[0]), "info": out[1]})
    return 0


if __name__ == "__main__":
    sys.exit(main())
