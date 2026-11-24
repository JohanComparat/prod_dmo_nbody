"""MPI helpers with a serial path: every function takes ``comm=None`` and then does nothing beyond the serial case.

The analysis is written as sums over particles: each rank adds the particles of its own snapshot
files into its own meshes and histograms, and the partial sums are combined by :func:`reduce_sum`
(to one rank, which then transforms them) or :func:`allreduce_sum` (to every rank).
The reductions go in pieces of :data:`CHUNK` elements, below the 2^31 count limit of MPI-3 calls.
mpi4py is imported only when a communicator is used, so the serial path needs no MPI.
"""

import os

import numpy as np

CHUNK = 1 << 27
"""Elements reduced per MPI call (1 GiB of float64)."""


def cores():
    """Return the number of cores this process may run on (its CPU affinity, which the scheduler's cpuset sets).

    The analysis runs one rank per node, unbound (:meth:`prod_dmo_nbody.nodes.Nodes.command`), so this is the
    number of threads of its FFTs.
    """
    return len(os.sched_getaffinity(0))


def world():
    """Return ``MPI.COMM_WORLD`` if mpi4py is importable and there is more than one rank, else None."""
    try:
        from mpi4py import MPI
    except ImportError:
        return None
    comm = MPI.COMM_WORLD
    return comm if comm.Get_size() > 1 else None


def rank_size(comm=None):
    """Return (rank, size) of `comm`, (0, 1) without one."""
    return (0, 1) if comm is None else (comm.Get_rank(), comm.Get_size())


def share(n, comm=None):
    """Return the indices of the `n` items (snapshot files, halo chunks) this rank handles: rank, rank + size, ..."""
    rank, size = rank_size(comm)
    return list(range(rank, n, size))


def _pieces(arr):
    if not arr.flags.c_contiguous:
        raise ValueError("the MPI reductions need a C-contiguous array")
    flat = arr.reshape(-1)
    for i0 in range(0, flat.size, CHUNK):
        yield flat[i0 : i0 + CHUNK]


def reduce_sum(arr, comm=None, root=0):
    """Sum `arr` over the ranks into the copy of rank `root`, in place, and return it.

    The other ranks' copies are left as they were; use :func:`allreduce_sum` when every rank needs the sum.
    """
    if comm is None:
        return arr
    from mpi4py import MPI

    for piece in _pieces(arr):
        if comm.Get_rank() == root:
            comm.Reduce(MPI.IN_PLACE, piece, op=MPI.SUM, root=root)
        else:
            comm.Reduce(piece, None, op=MPI.SUM, root=root)
    return arr


def allreduce_sum(arr, comm=None):
    """Sum `arr` over the ranks, in place on every rank, and return it."""
    if comm is None:
        return arr
    from mpi4py import MPI

    for piece in _pieces(arr):
        comm.Allreduce(MPI.IN_PLACE, piece, op=MPI.SUM)
    return arr


def sum_scalar(x, comm=None):
    """Return the sum of a Python number over the ranks."""
    return x if comm is None else comm.allreduce(x)


def bcast(obj, comm=None, root=0):
    """Return `obj` of rank `root` on every rank."""
    return obj if comm is None else comm.bcast(obj, root=root)



def bcast_array(arr, comm=None, root=0):
    """Return the array `arr` of rank `root` on every rank, sent in pieces of :data:`CHUNK` elements.

    The other ranks pass anything (None); they receive a new C-contiguous array of the root's shape and dtype.
    """
    if comm is None:
        return arr
    meta = comm.bcast((arr.shape, arr.dtype.str) if comm.Get_rank() == root else None, root=root)
    out = np.ascontiguousarray(arr) if comm.Get_rank() == root else np.empty(meta[0], np.dtype(meta[1]))
    for piece in _pieces(out):
        comm.Bcast(piece, root=root)
    return out


def mine(items, comm=None):
    """Return the items of the sequence `items` this rank handles: rank, rank + size, ..."""
    rank, size = rank_size(comm)
    return list(items)[rank::size]
