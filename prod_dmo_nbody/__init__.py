"""Production pipeline of the WP1 dark-matter-only N-body suite: specification, runs, products and releases."""

__version__ = "0.1.0"


def _rank_cache():
    """Give each MPI rank (Open MPI's ``OMPI_COMM_WORLD_RANK``) its own numba cache under ``NUMBA_CACHE_DIR``.

    Ranks that compile the same kernels into one cache directory at once can leave a truncated index, which numba
    then fails to load; this runs before numba is imported.
    """
    import os

    rank, base = os.environ.get("OMPI_COMM_WORLD_RANK"), os.environ.get("NUMBA_CACHE_DIR")
    if rank is not None and base and not os.path.basename(base).startswith("rank-"):
        os.environ["NUMBA_CACHE_DIR"] = os.path.join(base, f"rank-{rank}")


_rank_cache()
