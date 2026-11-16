"""Operations on the snapshot files on the local disk of every node of a job, one MPI rank per node.

    python -m mpi4py -m prod_dmo_nbody.nodeops mkdir <dir> [<dir> ...]
    python -m mpi4py -m prod_dmo_nbody.nodeops inventory <dir> --hostfile H --out J
    python -m mpi4py -m prod_dmo_nbody.nodeops delete <dir> --out J

Every ``<dir>`` is relative to ``PDN_SCRATCH``, the node-local disk of the rank that reads it.
``mkdir`` creates the directories on every node; ``inventory`` lists the files of a snapshot on every node,
adds the header Rockstar needs to each (:func:`~prod_dmo_nbody.io.snapshots.add_rockstar_header`), and writes
on rank 0, to ``J``, the node and particles of each file after checking that the files hold every particle
exactly once; ``delete`` deletes the snapshot files on every node and writes the bytes freed.
The functions take a communicator, so that a run on one node calls them in its own process.
"""

import argparse
import shutil
import sys
from pathlib import Path

import numpy as np

from prod_dmo_nbody import nodes, parallel
from prod_dmo_nbody.io import snapshots
from prod_dmo_nbody.io.atomic import write_json


def scratch():
    """Return ``PDN_SCRATCH`` of this process: the node-local disk."""
    from prod_dmo_nbody import site

    return site.resolve(strict=False).require("PDN_SCRATCH")


def mkdirs(dirs, comm=None, root=None):
    """Create the directories `dirs` (relative to `root`, ``PDN_SCRATCH`` by default) on every node."""
    root = Path(root) if root is not None else scratch()
    for d in dirs:
        (root / d).mkdir(parents=True, exist_ok=True)
    if comm is not None:
        comm.Barrier()


def _local_files(directory):
    try:
        return snapshots.snapshot_files(directory)
    except FileNotFoundError:
        return []


def inventory(directory, node=0, comm=None):
    """Return, on rank 0, the files of a snapshot spread over the nodes; None on the other ranks.

    Each rank lists the files of `directory` on its disk and adds Rockstar's header to them.
    The result is ``{"files": {name: {"node": node, "particles": n}}, "total": N, "a": a, "n_files": n_files}``.
    Raise ValueError, on rank 0, if a file is on two nodes, if a file is missing, or if the files do not hold
    the ``NumPart_Total`` particles of their headers.
    """
    mine = []
    for p in _local_files(directory):
        snapshots.add_rockstar_header(p)
        h = snapshots.header(p)
        mine.append((p.name, int(node), int(np.asarray(h["NumPart_ThisFile"])[1]),
                     int(np.asarray(h["NumPart_Total"])[1]), int(h["NumFilesPerSnapshot"]), float(h["Time"])))
    found = [mine] if comm is None else comm.gather(mine, root=0)
    if found is None:
        return None
    rows = [r for part in found for r in part]
    if not rows:
        raise ValueError(f"no snapshot files in {directory} on any node")
    files = {}
    for name, nd, n, _, _, _ in rows:
        if name in files:
            raise ValueError(f"{name} is on nodes {files[name]['node']} and {nd}")
        files[name] = {"node": nd, "particles": n}
    totals, n_files, times = {r[3] for r in rows}, {r[4] for r in rows}, {r[5] for r in rows}
    if len(totals) != 1 or len(n_files) != 1 or len(times) != 1:
        raise ValueError(f"the files of {directory} disagree in NumPart_Total, NumFilesPerSnapshot or Time")
    total, n_files = totals.pop(), n_files.pop()
    stem = rows[0][0].rsplit(".", 2)[0]
    missing = [i for i in range(n_files) if f"{stem}.{i}.hdf5" not in files]
    if missing:
        raise ValueError(f"files {missing} of {n_files} of {stem} are on no node")
    seen = sum(f["particles"] for f in files.values())
    if seen != total:
        raise ValueError(f"the {n_files} files of {stem} hold {seen} particles of {total}")
    return {"files": dict(sorted(files.items(), key=lambda kv: int(kv[0].rsplit(".", 2)[1]))), "total": total,
            "a": times.pop(), "n_files": n_files}


def delete(directory, comm=None):
    """Delete the snapshot files of `directory` on every node; return the bytes freed (on every rank)."""
    freed = 0
    for p in _local_files(directory):
        freed += p.stat().st_size
        p.unlink()
    return parallel.sum_scalar(freed, comm)


def remove(directory, comm=None):
    """Remove `directory` and what it holds on every node."""
    shutil.rmtree(directory, ignore_errors=True)
    if comm is not None:
        comm.Barrier()


def main(argv=None):
    """Run one operation on every node; rank 0 writes the result to ``--out``."""
    p = argparse.ArgumentParser(prog="python -m mpi4py -m prod_dmo_nbody.nodeops")
    p.add_argument("action", choices=("mkdir", "inventory", "delete", "remove"))
    p.add_argument("dirs", nargs="+", help="directories relative to PDN_SCRATCH")
    p.add_argument("--hostfile", help="the job's hostfile, which numbers the nodes")
    p.add_argument("--out", help="the JSON file of the result (inventory, delete)")
    args = p.parse_args(argv)
    comm = parallel.world()
    rank, size = parallel.rank_size(comm)
    root = scratch()
    if args.action == "mkdir":
        mkdirs(args.dirs, comm, root)
        return 0
    directory = root / args.dirs[0]
    if args.action == "remove":
        remove(directory, comm)
        return 0
    if args.action == "inventory":
        out = inventory(directory, nodes.my_node(args.hostfile), comm)
    else:
        out = {"bytes": delete(directory, comm), "nodes": size}
    if rank == 0 and args.out:
        write_json(args.out, out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
