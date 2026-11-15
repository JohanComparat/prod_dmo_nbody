"""Rockstar configuration for the multi-file GADGET-4 snapshots of one run.

Ported from the feasibility study (``wp1feas/runs.py``).
Rockstar reads the HDF5 snapshots with its AREPO reader, one block per snapshot file
(``snapdir_<snap>/snapshot_<snap>.<block>.hdf5``), and finds haloes at the virial mass definition;
``MASS_DEFINITION2`` to ``MASS_DEFINITION4`` set the other three mass definitions of the products, written for
every halo: M_200m (Rockstar's ``200b``), M_200c and M_500c.
Snapshot 0 is the starting time, without haloes, so Rockstar starts at 1.
The server address is the loopback on one node and the head node's address on several; the pipeline
never uses ``auto``, which picks an address that can change.
Rockstar writes the merger catalogue ``out_<k>.list`` of every snapshot whatever ``OUTPUT_FORMAT`` is, and
the binary ``halos_<k>.*.bin`` that link snapshot k to the next one; ``BINARY`` adds nothing else.
Every writer opens the same ``out_<k>.list``, so ``OUTBASE`` is on a file system shared by the nodes.

:func:`snapshot_cfg` turns the run's configuration into that of one snapshot: Rockstar then finds the haloes
of snapshot k alone, reading the binary haloes of snapshot k - 1 for the descendants, and writes
``out_<k-1>.list`` again with them, then ``out_<k>.list``.
"""

import math
import re

ROCKSTAR_WRITERS_PER_NODE = 64
"""Rockstar writers per node (feasibility, Kraken runs)."""

MIN_HALO_OUTPUT_SIZE = 20
"""Fewest particles of a halo in the catalogues: the 20 particles of the ratio boxes at M_min."""


def factor_3(n):
    """Return Rockstar's split of `n` writers into three factors (``load_balance.c``, ``factor_3``)."""
    factors, i, k = [], math.ceil(round(n ** (1.0 / 3.0), 9)), 0
    while i > 0 and k < 2:
        if n % i == 0:
            n //= i
            factors.append(i)
            k += 1
            i = math.ceil(math.sqrt(n)) + 1
        i -= 1
    return (*factors, *([1] * (2 - len(factors))), n)


def writers_per_node(cores_per_node, nodes=1):
    """Return the Rockstar writers per node: 64, or the cores of a smaller machine (8 at least).

    With periodic boundaries Rockstar refuses a total of writers that :func:`factor_3` does not split into three
    factors larger than 1 (``server.c``), so the count is lowered until it does.
    """
    n = max(min(ROCKSTAR_WRITERS_PER_NODE, int(cores_per_node)), 8)
    while min(factor_3(n * nodes)) < 2:
        n -= 1
    return n


def rockstar_cfg(*, inbase, outbase, snapnames, n_snaps, n_files, softening, nodes, per_node, port,
                 server="127.0.0.1", output_format="BINARY"):
    """Return the text of rockstar.cfg.

    Parameters
    ----------
    inbase : str
        Directory holding the ``snapdir_NNN`` of the run.
    outbase : str
        Directory of Rockstar's outputs.
    snapnames : str
        File listing the snapshot numbers (``000`` to ``131``).
    n_snaps : int
        Number of snapshots, snapshot 0 included.
    n_files : int
        Files per snapshot (``NUM_BLOCKS``).
    softening : float
        Plummer-equivalent softening, in Mpc/h (``FORCE_RES``).
    nodes : int
        Nodes of the run.
    per_node : int
        Writers forked on each node.
    port : int
        ``PARALLEL_IO_WRITER_PORT``.
    server : str
        Address of the Rockstar server.
    output_format : str
        ``BINARY`` (the binary haloes, which the temporal linking needs), ``ASCII`` or ``BOTH`` (also the
        per-writer ``halos_<k>.*.ascii``, which the pipeline does not use).
    """
    if output_format not in ("BINARY", "ASCII", "BOTH"):
        raise ValueError(f"unknown Rockstar output format {output_format!r}")
    return f"""FILE_FORMAT = "AREPO"
AREPO_LENGTH_CONVERSION = 1
AREPO_MASS_CONVERSION = 1e+10
FORCE_RES = {softening:.6g}
PERIODIC = 1
MASS_DEFINITION = "vir"
MASS_DEFINITION2 = "200b"
MASS_DEFINITION3 = "200c"
MASS_DEFINITION4 = "500c"
MIN_HALO_OUTPUT_SIZE = {MIN_HALO_OUTPUT_SIZE}
INBASE = "{inbase}"
OUTBASE = "{outbase}"
FILENAME = "snapdir_<snap>/snapshot_<snap>.<block>.hdf5"
SNAPSHOT_NAMES = "{snapnames}"
STARTING_SNAP = 1
NUM_SNAPS = {n_snaps}
NUM_BLOCKS = {n_files}
PARALLEL_IO = 1
FORK_READERS_FROM_WRITERS = 1
FORK_PROCESSORS_PER_MACHINE = {per_node}
NUM_WRITERS = {per_node * nodes}
PARALLEL_IO_WRITER_PORT = {port}
PARALLEL_IO_SERVER_ADDRESS = "{server}"
OUTPUT_FORMAT = "{output_format}"
DELETE_BINARY_OUTPUT_AFTER_FINISHED = 0
"""


def snapname(k):
    """Return the name of snapshot `k` in Rockstar's files: ``NNN`` (the binary haloes are ``halos_NNN.<i>.bin``,
    the catalogue ``out_<k>.list``)."""
    return f"{int(k):03d}"


def snapnames(n_snaps):
    """Return the text of the snapshot-name file: ``000`` to ``n_snaps - 1``, one per line."""
    return "".join(snapname(i) + "\n" for i in range(n_snaps))


def snapshot_cfg(text, k, names_file, first=1):
    """Return the configuration `text` restricted to snapshot `k`, linked to snapshot k - 1.

    Rockstar takes the number of snapshots from ``SNAPSHOT_NAMES``, not from ``NUM_SNAPS``, so `names_file`
    must list the snapshots 0 to k only (:func:`snapnames` of k + 1).
    Raise ValueError if `k` is below `first`, the first snapshot with haloes.
    """
    if k < first:
        raise ValueError(f"snapshot {k} is before the first snapshot with haloes ({first})")
    for key, val in (("STARTING_SNAP", first), ("RESTART_SNAP", k), ("NUM_SNAPS", k + 1),
                     ("SNAPSHOT_NAMES", f'"{names_file}"')):
        line = f"{key} = {val}"
        text, n = re.subn(rf"^{key} = .*$", line, text, flags=re.M)
        if not n:
            text += line + "\n"
    return text
