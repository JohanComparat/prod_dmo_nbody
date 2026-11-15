"""Rockstar configuration for the multi-file GADGET-4 snapshots of one run.

Ported from the feasibility study (``wp1feas/runs.py``).
Rockstar reads the HDF5 snapshots with its AREPO reader, one block per snapshot file
(``snapdir_<snap>/snapshot_<snap>.<block>.hdf5``), and finds haloes at the virial mass definition;
``MASS_DEFINITION2`` to ``MASS_DEFINITION4`` set the other three mass definitions of the products, written for
every halo: M_200m (Rockstar's ``200b``), M_200c and M_500c.
Snapshot 0 is the starting time, without haloes, so Rockstar starts at 1.
The server address is the loopback on one node and the head node's address on several; the pipeline
never uses ``auto``, which picks an address that can change.
"""

ROCKSTAR_WRITERS_PER_NODE = 64
"""Rockstar writers per node (feasibility, Kraken runs)."""

MIN_HALO_OUTPUT_SIZE = 20
"""Fewest particles of a halo in the catalogues: the 20 particles of the ratio boxes at M_min."""


def writers_per_node(cores_per_node):
    """Return the Rockstar writers per node: 64, or the cores of a smaller machine."""
    return min(ROCKSTAR_WRITERS_PER_NODE, int(cores_per_node))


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
        ``BINARY`` (halos_*.bin, enough for the products) or ``BOTH`` (also the ASCII out_*.list, kept as
        catalogues and read by consistent-trees).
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


def snapnames(n_snaps):
    """Return the text of the snapshot-name file: ``000`` to ``n_snaps - 1``, one per line."""
    return "".join(f"{i:03d}\n" for i in range(n_snaps))
