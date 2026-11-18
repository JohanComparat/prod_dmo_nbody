"""The nodes of a job on several nodes, their order, and the commands that start a program on each of them.

In a run on several nodes, each snapshot file is written to the local disk of the node that writes it (D12).
Three programs read those files: Rockstar's readers, the products of an output
(:mod:`prod_dmo_nbody.stages.analyse`) and the operations on the snapshot files (:mod:`prod_dmo_nbody.nodeops`).
Each finds its files on its own disk only if every program numbers the nodes in the same way:

* GADGET-4 places its ranks on the hosts of the hostfile in order and sets aside the last rank of each
  shared-memory island to serve communication (``main.cc``; :func:`~prod_dmo_nbody.config.run.listeners` per
  node); its files are written by the other ranks, the compute ranks, numbered node by node, so file i is written
  on node :func:`~prod_dmo_nbody.io.snapshots.writer_node` of i over the compute ranks;
* Rockstar's server sorts its readers by the text of their IP address (``strcmp``, ``sort_clients`` in
  ``server.c``) and gives reader r block r, since ``NUM_READERS`` defaults to ``NUM_BLOCKS``; each node forks
  ``NUM_READERS / nodes`` readers (``client.c``), so block b is read on the node at position
  b // (blocks per node) in that order (:func:`reader_node`).

The hostfile therefore lists the nodes sorted by the text of their address (:func:`rockstar_order`), and
:func:`check_locality` refuses a run in which a file would be read on another node than the one that wrote it.
:class:`Launcher` starts a program with ``mpirun`` from that hostfile: a number of ranks on each node, the
environment of the job exported, and ``PDN_MPI_AGENT`` (``oarsh`` on Kraken) to reach the other nodes.
"""

import os
import shutil
import socket
from dataclasses import dataclass
from pathlib import Path

from prod_dmo_nbody.io import snapshots

EXPORT = ("PATH", "LD_LIBRARY_PATH", "PYTHONPATH", "CONDA_PREFIX", "OMP_NUM_THREADS", "NUMBA_NUM_THREADS",
          "NUMBA_CACHE_DIR", "HDF5_USE_FILE_LOCKING", "PYTHONDONTWRITEBYTECODE", "MPLCONFIGDIR", "OPENBLAS_NUM_THREADS",
          "MKL_NUM_THREADS")
"""Variables of the job exported to the ranks on the other nodes, with every ``PDN_*`` variable set."""


class NodeError(RuntimeError):
    """The nodes of the job do not fit the run."""


@dataclass(frozen=True)
class Node:
    """One node of a job: its host name, its IP address and the cores the job has on it."""

    host: str
    address: str
    slots: int


def short(host):
    """Return a host name without its domain."""
    return host.split(".", 1)[0]


def from_nodefile(path, resolve=socket.gethostbyname):
    """Return the nodes of a scheduler's node file (one line per core, OAR's ``OAR_NODEFILE``), in file order."""
    hosts = {}
    for line in Path(path).read_text().split():
        hosts[line] = hosts.get(line, 0) + 1
    return [Node(h, resolve(h), n) for h, n in hosts.items()]


def rockstar_order(nodes):
    """Return the nodes in the order of Rockstar's readers: sorted by the text of their address, as ``strcmp``."""
    return sorted(nodes, key=lambda n: n.address.encode())


def reader_node(block, n_blocks, n_nodes):
    """Return the position, in :func:`rockstar_order`, of the node whose reader reads block `block`."""
    if n_blocks % n_nodes:
        raise NodeError(f"{n_blocks} snapshot files on {n_nodes} nodes: Rockstar needs the same number per node")
    return block // (n_blocks // n_nodes)


def check_locality(n_files, n_nodes, compute_per_node):
    """Raise NodeError unless every snapshot file is read by Rockstar on the node that wrote it.

    `compute_per_node` is the ranks of a node that write files: its cores less GADGET-4's listeners.
    """
    ranks = n_nodes * compute_per_node
    for i in range(n_files):
        w = snapshots.writer_node(i, n_files, ranks, compute_per_node)
        r = reader_node(i, n_files, n_nodes)
        if w != r:
            raise NodeError(f"snapshot file {i} of {n_files} is written on node {w} and read by Rockstar on node {r} "
                            f"({n_nodes} nodes of {compute_per_node} compute ranks)")


def write_hostfile(path, nodes):
    """Write the hostfile of `nodes`, in their order (``<host> slots=<cores>``), atomically; return its path."""
    from prod_dmo_nbody.io.atomic import write_text

    write_text(path, "".join(f"{n.host} slots={n.slots}\n" for n in nodes))
    return Path(path)


def read_hostfile(path):
    """Return the host names of a hostfile written by :func:`write_hostfile`, in order."""
    return [line.split()[0] for line in Path(path).read_text().splitlines() if line.strip()]


def my_node(hostfile=None, env=None, hostname=None):
    """Return the position of this process's node in the hostfile.

    ``PDN_NODE`` gives it when set (the laptop tests, where one process plays each node); otherwise it is the
    position of this host's name, without domain, among the hosts of `hostfile`.
    """
    env = os.environ if env is None else env
    if env.get("PDN_NODE"):
        return int(env["PDN_NODE"])
    if hostfile is None:
        return 0
    host = short(hostname or socket.gethostname())
    hosts = [short(h) for h in read_hostfile(hostfile)]
    if host not in hosts:
        raise NodeError(f"host {host} is not in {hostfile} ({', '.join(hosts)})")
    return hosts.index(host)


@dataclass(frozen=True)
class Launcher:
    """``mpirun`` over the nodes of a job.

    Parameters
    ----------
    mpirun : str
        The launcher, ``PDN_MPIRUN``.
    nodes : tuple of Node
        The nodes, in the order of the hostfile.
    hostfile : path-like, optional
        The hostfile (:func:`write_hostfile`).
    agent : str, optional
        The program that starts mpirun's daemons on the other nodes (``PDN_MPI_AGENT``).
    extra : tuple of str
        Further options of mpirun.
    node_env : tuple of dict, optional
        For the laptop tests: one process plays each node, with these variables (its own ``PDN_SCRATCH``) and
        ``PDN_NODE`` set to its position.
    """

    mpirun: str
    nodes: tuple
    hostfile: Path = None
    agent: str = None
    extra: tuple = ()
    node_env: tuple = None

    def __len__(self):
        return len(self.nodes)

    def head(self):
        """Return the position of the node this process runs on (the node of the job script)."""
        return 0 if self.node_env is not None else my_node(self.hostfile)

    def head_address(self):
        """Return the IP address of the node this process runs on: the address of the Rockstar server."""
        return self.nodes[self.head()].address

    def command(self, cmd, per_node=1, bind=False):
        """Return the command that starts `cmd` on `per_node` ranks of every node, ranks numbered node by node.

        Without `bind`, the ranks are not bound to cores, so that a rank may use the threads or forked
        processes of the whole node (the analysis, Rockstar's clients).
        """
        cmd = [str(c) for c in cmd]
        if self.node_env is not None:
            out = [str(self.mpirun), "--oversubscribe", *self.extra]
            for j, env in enumerate(self.node_env):
                out += [":"] if j else []
                out += ["-np", str(per_node), "-x", f"PDN_NODE={j}"]
                for k, v in env.items():
                    out += ["-x", f"{k}={v}"]
                out += cmd
            return out
        out = [str(self.mpirun), "--hostfile", str(self.hostfile), "--map-by", f"ppr:{int(per_node)}:node",
               "-np", str(len(self.nodes) * int(per_node))]
        exe = shutil.which(str(self.mpirun))
        if exe:  # the daemons on the other nodes find Open MPI under the launcher's prefix
            out += ["--prefix", str(Path(exe).resolve().parent.parent)]
        if self.agent:
            out += ["--prtemca", "plm_ssh_agent", str(self.agent)]
        if not bind:
            out += ["--bind-to", "none"]
        for name in sorted(os.environ):
            if name in EXPORT or (name.startswith("PDN_") and name != "PDN_NODE"):
                out += ["-x", name]
        return out + [*map(str, self.extra), *cmd]


def launcher(ctx, nodefile=None, extra=(), resolve=socket.gethostbyname):
    """Return the :class:`Launcher` of a run on several nodes, after writing its hostfile; None on one node.

    The nodes come from `nodefile`, ``PDN_NODEFILE`` or OAR's ``OAR_NODEFILE``; their number must be the
    run's, with ``PDN_CORES_PER_NODE`` cores each, and every snapshot file must be read where it is written.
    The hostfile is ``$PDN_RESTART/<run>/hostfile``.
    """
    res = ctx.resources
    if res.nodes == 1:
        return None
    nodefile = nodefile or os.environ.get("PDN_NODEFILE") or os.environ.get("OAR_NODEFILE")
    if not nodefile:
        raise NodeError(f"{ctx.id} runs on {res.nodes} nodes, and neither PDN_NODEFILE nor OAR_NODEFILE is set")
    nodes = rockstar_order(from_nodefile(nodefile, resolve))
    if len(nodes) != res.nodes:
        raise NodeError(f"{ctx.id} runs on {res.nodes} nodes, and the job has {len(nodes)} ({nodefile})")
    short_of = [n.host for n in nodes if n.slots < res.cores_per_node]
    if short_of:
        raise NodeError(f"{ctx.id} needs {res.cores_per_node} cores per node; the job has fewer on "
                        f"{', '.join(short_of)}")
    nodes = [Node(n.host, n.address, res.cores_per_node) for n in nodes]
    check_locality(res.n_files, res.nodes, res.compute_per_node)
    hostfile = write_hostfile(ctx.layout.output / "hostfile", nodes)
    return Launcher(ctx.site.require("PDN_MPIRUN"), tuple(nodes), hostfile, ctx.site.get("PDN_MPI_AGENT"),
                    tuple(extra))
