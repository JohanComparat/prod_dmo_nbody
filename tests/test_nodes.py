"""Runs on several nodes: the order of the nodes, the launcher, the operations on node-local files, and a run of
two fake nodes (one process plays each node, with its own scratch directory) against the same run on one."""

import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pytest
from conftest import RUN, fake_solver

from prod_dmo_nbody import nodeops, nodes
from prod_dmo_nbody.codes import Codes
from prod_dmo_nbody.io import snapshots, store
from prod_dmo_nbody.io.atomic import write_text
from prod_dmo_nbody.site import resolve
from prod_dmo_nbody.stages import analyse, run_stages
from prod_dmo_nbody.stages.context import Context
from prod_dmo_nbody.stages.nbody import Pace
from prod_dmo_nbody.suite import spec

MPIRUN = shutil.which("mpirun", path=str(Path(sys.executable).parent)) or shutil.which("mpirun")
ADDRESSES = {"kraken-c9": "10.0.0.9", "kraken-c10": "10.0.0.10", "kraken-c2": "10.0.0.2"}


def test_rockstar_order_is_that_of_the_address_text(tmp_path):
    nodefile = tmp_path / "nodefile"
    nodefile.write_text("kraken-c9\n" * 3 + "kraken-c10\n" * 3 + "kraken-c2\n" * 3)
    found = nodes.from_nodefile(nodefile, ADDRESSES.get)
    assert [(n.host, n.slots) for n in found] == [("kraken-c9", 3), ("kraken-c10", 3), ("kraken-c2", 3)]
    # strcmp: "10.0.0.10" < "10.0.0.2" < "10.0.0.9"
    assert [n.host for n in nodes.rockstar_order(found)] == ["kraken-c10", "kraken-c2", "kraken-c9"]


def test_locality(monkeypatch):
    assert [nodes.reader_node(b, 32, 2) for b in (0, 15, 16, 31)] == [0, 0, 1, 1]
    # GADGET-4's groups of compute ranks agree with Rockstar's readers whenever each node holds as many files
    for n_nodes in (2, 3, 7, 51):
        for compute in (1, 8, 12, 15, 20, 33, 189, 191):
            nodes.check_locality(n_nodes * min(16, compute), n_nodes, compute)
    with pytest.raises(nodes.NodeError, match="16 snapshot files on 3 nodes: Rockstar needs the same number"):
        nodes.reader_node(0, 16, 3)
    monkeypatch.setattr(nodes.snapshots, "writer_node", lambda i, n_files, ranks, cores: 0)
    with pytest.raises(nodes.NodeError, match=r"snapshot file 16 of 32 is written on node 0 and read by Rockstar on "
                                              r"node 1 \(2 nodes of 192 compute ranks\)"):
        nodes.check_locality(32, 2, 192)


def test_hostfile_and_my_node(tmp_path):
    hf = nodes.write_hostfile(tmp_path / "hostfile", [nodes.Node("kraken-c10.u-ga.fr", "10.0.0.10", 8),
                                                     nodes.Node("kraken-c2.u-ga.fr", "10.0.0.2", 8)])
    assert hf.read_text() == "kraken-c10.u-ga.fr slots=8\nkraken-c2.u-ga.fr slots=8\n"
    assert nodes.my_node(hf, env={}, hostname="kraken-c2") == 1
    assert nodes.my_node(hf, env={"PDN_NODE": "3"}) == 3
    assert nodes.my_node(None, env={}) == 0
    with pytest.raises(nodes.NodeError, match="host kraken-c7 is not in .*hostfile"):
        nodes.my_node(hf, env={}, hostname="kraken-c7")


def test_launcher_commands(monkeypatch, tmp_path):
    two = (nodes.Node("a", "10.0.0.1", 4), nodes.Node("b", "10.0.0.2", 4))
    monkeypatch.setenv("PDN_DATA", "/d")
    monkeypatch.setenv("PDN_NODE", "1")
    monkeypatch.setenv("PYTHONPATH", "/p")
    lau = nodes.Launcher("no-such-mpirun", two, tmp_path / "hostfile", "oarsh", ("--tag-output",))
    cmd = lau.command(["prog", 1])
    assert cmd[:6] == ["no-such-mpirun", "--hostfile", str(tmp_path / "hostfile"), "--map-by", "ppr:1:node", "-np"]
    assert cmd[6] == "2" and cmd[7:10] == ["--prtemca", "plm_ssh_agent", "oarsh"]
    assert cmd[10:12] == ["--bind-to", "none"]
    exported = [cmd[i + 1] for i, c in enumerate(cmd) if c == "-x"]
    assert {"PDN_DATA", "PYTHONPATH", "PDN_SITE"} <= set(exported) and "PDN_NODE" not in exported
    assert cmd[-3:] == ["--tag-output", "prog", "1"]
    bound = lau.command(["g"], per_node=4, bind=True)
    assert bound[bound.index("-np") + 1] == "8" and "--bind-to" not in bound and "ppr:4:node" in bound
    fake = nodes.Launcher("mpirun", two, node_env=({"PDN_SCRATCH": "/s0"}, {"PDN_SCRATCH": "/s1"}))
    assert fake.command(["p"]) == ["mpirun", "--oversubscribe", "-np", "1", "-x", "PDN_NODE=0", "-x", "PDN_SCRATCH=/s0",
                                   "p", ":", "-np", "1", "-x", "PDN_NODE=1", "-x", "PDN_SCRATCH=/s1", "p"]
    assert fake.head() == 0 and fake.head_address() == "10.0.0.1" and len(fake) == 2


@pytest.fixture
def two_nodes(tmp_path):
    """The test suite with its runs on two nodes of 4 cores, and the environment of each fake node."""
    path = tmp_path / "tests2.yaml"
    write_text(path, spec.dumps(spec.test_suite(spec.load(), every=33, nodes=2)))
    env = {"HOME": str(tmp_path), "USER": "u", "PDN_SITE": "laptop", "PDN_DATA": str(tmp_path / "data"),
           "PDN_CORES_PER_NODE": "4", "PDN_MEM_PER_NODE_GB": "8", "PDN_CODES": str(tmp_path / "codes")}
    site = resolve(env=env)
    ctx = Context.load(RUN, site=site, suite_path=path)
    scratch = [site.require("PDN_SCRATCH"), tmp_path / "node1"]
    return ctx, env, scratch


def test_launcher_of_a_run(two_nodes, tmp_path, monkeypatch):
    ctx, _, _ = two_nodes
    # one listener rank of GADGET-4 on each node leaves 3 compute ranks of 4, so 3 files per node
    assert ctx.resources.nodes == 2 and ctx.resources.listeners == 1 and ctx.resources.n_files == 6
    nodefile = tmp_path / "nodefile"
    nodefile.write_text("kraken-c9\n" * 4 + "kraken-c10\n" * 4)
    monkeypatch.delenv("OAR_NODEFILE", raising=False)
    with pytest.raises(nodes.NodeError, match="runs on 2 nodes, and neither PDN_NODEFILE nor OAR_NODEFILE is set"):
        nodes.launcher(ctx)
    monkeypatch.setenv("OAR_NODEFILE", str(nodefile))
    lau = nodes.launcher(ctx, resolve=ADDRESSES.get)
    assert [n.host for n in lau.nodes] == ["kraken-c10", "kraken-c9"] and lau.agent is None
    assert lau.hostfile.read_text() == "kraken-c10 slots=4\nkraken-c9 slots=4\n"
    nodefile.write_text("kraken-c9\n" * 4)
    with pytest.raises(nodes.NodeError, match="runs on 2 nodes, and the job has 1"):
        nodes.launcher(ctx, resolve=ADDRESSES.get)
    nodefile.write_text("kraken-c9\n" * 4 + "kraken-c10\n" * 2)
    with pytest.raises(nodes.NodeError, match="needs 4 cores per node; the job has fewer on kraken-c10"):
        nodes.launcher(ctx, resolve=ADDRESSES.get)
    one = Context.load("c00_L0100_N0032", site=ctx.site, suite_path=ctx.suite_path)
    assert nodes.launcher(dataclass_replace_nodes(one, 1)) is None


def dataclass_replace_nodes(ctx, n):
    from dataclasses import replace

    return replace(ctx, resources=replace(ctx.resources, nodes=n))


def spread(tmp_path, n_files=4, n_nodes=2, n=8):
    """Write a snapshot of n^3 particles in `n_files` files spread over `n_nodes` node directories."""
    rng = np.random.default_rng(3)
    pos = rng.uniform(0, 100.0, (n**3, 3))
    full = snapshots.write_snapshot(tmp_path / "all", 5, 0.5, 100.0, 1e11, pos, np.zeros_like(pos), np.arange(n**3),
                                    n_files, 0.3, 0.7)
    dirs = [tmp_path / f"node{j}" / "snapdir_005" for j in range(n_nodes)]
    for i, p in enumerate(full):
        dirs[i * n_nodes // n_files].mkdir(parents=True, exist_ok=True)
        shutil.copy(p, dirs[i * n_nodes // n_files] / p.name)
    return dirs, full


def test_inventory_and_delete(tmp_path):
    dirs, _ = spread(tmp_path)
    assert sorted(p.name for p in dirs[0].iterdir()) == ["snapshot_005.0.hdf5", "snapshot_005.1.hdf5"]
    with pytest.raises(ValueError, match=r"files \[2, 3\] of 4 of snapshot_005 are on no node"):
        nodeops.inventory(dirs[0], node=0)  # one node alone: half of the files

    class Gather:  # rank 0 of a communicator whose two ranks hold the two directories
        def gather(self, mine, root):
            return [mine, [(n, 1, *rest) for n, _, *rest in other]]

    other = []
    for p in snapshots.snapshot_files(dirs[1]):
        h = snapshots.header(p)
        other.append((p.name, 1, int(h["NumPart_ThisFile"][1]), int(h["NumPart_Total"][1]),
                      int(h["NumFilesPerSnapshot"]), float(h["Time"])))
    inv = nodeops.inventory(dirs[0], node=0, comm=Gather())
    assert inv["total"] == 512 and inv["n_files"] == 4 and inv["a"] == 0.5
    assert [f["node"] for f in inv["files"].values()] == [0, 0, 1, 1]
    assert sum(f["particles"] for f in inv["files"].values()) == 512
    assert "NumPart_Total_HighWord" in snapshots.header(dirs[0] / "snapshot_005.0.hdf5")
    other[0] = ("snapshot_005.0.hdf5", *other[0][1:])
    with pytest.raises(ValueError, match="snapshot_005.0.hdf5 is on nodes 0 and 1"):
        nodeops.inventory(dirs[0], node=0, comm=Gather())
    with pytest.raises(ValueError, match="no snapshot files in .* on any node"):
        nodeops.inventory(tmp_path / "none")
    bad = tmp_path / "bad"
    snapshots.write_snapshot(bad, 5, 0.5, 100.0, 1e11, np.zeros((8, 3)), np.zeros((8, 3)), np.arange(8), 1, 0.3, 0.7)
    import h5py

    with h5py.File(bad / "snapshot_005.0.hdf5", "r+") as f:
        f["Header"].attrs["NumPart_Total"] = np.array([0, 9], np.uint64)
    with pytest.raises(ValueError, match="the 1 files of snapshot_005 hold 8 particles of 9"):
        nodeops.inventory(bad)
    size = sum(p.stat().st_size for p in snapshots.snapshot_files(dirs[0]))
    assert nodeops.delete(dirs[0]) == size and not list(dirs[0].iterdir())
    nodeops.mkdirs(["x/y"], root=tmp_path)
    assert (tmp_path / "x" / "y").is_dir()
    nodeops.remove(tmp_path / "x")
    assert not (tmp_path / "x").exists()


def test_own_files():
    inv = {"files": {f"s.{i}.hdf5": {"node": i // 3} for i in range(6)}}
    assert [p.name for p in analyse.own_files(inv, 1, "/l")] == ["s.3.hdf5", "s.4.hdf5", "s.5.hdf5"]

    class Comm:
        def __init__(self, rank, size):
            self.r, self.s = rank, size

        def Get_rank(self):  # noqa: N802
            return self.r

        def Split(self, color, key):  # noqa: N802
            return Comm(1, 2)

        def Get_size(self):  # noqa: N802
            return self.s

        def Free(self):  # noqa: N802
            pass

    assert [p.name for p in analyse.own_files(inv, 0, "/l", Comm(5, 6))] == ["s.1.hdf5"]


@pytest.mark.mpi
def test_nodeops_on_two_fake_nodes(tmp_path):
    if MPIRUN is None:
        pytest.skip("no mpirun")
    dirs, _ = spread(tmp_path)
    lau = nodes.Launcher(MPIRUN, (nodes.Node("n0", "10.0.0.1", 1), nodes.Node("n1", "10.0.0.2", 1)),
                         node_env=tuple({"PDN_SCRATCH": str(tmp_path / f"node{j}")} for j in range(2)))
    from prod_dmo_nbody import codes

    out = tmp_path / "inv.json"
    cmd = lau.command([sys.executable, "-m", "mpi4py", "-m", "prod_dmo_nbody.nodeops", "inventory", "snapdir_005",
                       "--out", out])
    codes.run_checked(cmd, tmp_path, tmp_path / "inv.log", "inventory")
    inv = json.loads(out.read_text())
    assert [f["node"] for f in inv["files"].values()] == [0, 0, 1, 1] and inv["total"] == 512
    cmd = lau.command([sys.executable, "-m", "mpi4py", "-m", "prod_dmo_nbody.nodeops", "delete", "snapdir_005",
                       "--out", out])
    codes.run_checked(cmd, tmp_path, tmp_path / "del.log", "delete")
    assert json.loads(out.read_text())["nodes"] == 2 and not any(list(d.iterdir()) for d in dirs)
    with pytest.raises(RuntimeError, match=r"inventory failed \(exit [1-9]\d*\); see .*inv2.log"):
        cmd = lau.command([sys.executable, "-m", "mpi4py", "-m", "prod_dmo_nbody.nodeops", "inventory", "snapdir_005"])
        codes.run_checked(cmd, tmp_path, tmp_path / "inv2.log", "inventory")


@pytest.mark.mpi
def test_run_on_two_fake_nodes_equals_the_run_on_one(two_nodes, tiny, tmp_path, monkeypatch):
    if MPIRUN is None:
        pytest.skip("no mpirun")
    ctx, env, scratch = two_nodes
    lau = nodes.Launcher(MPIRUN, (nodes.Node("n0", "10.0.0.1", 4), nodes.Node("n1", "10.0.0.2", 4)),
                         node_env=tuple({**env, "PDN_SCRATCH": str(s)} for s in scratch))
    monkeypatch.setenv("FAKE_NODE_SCRATCH", ":".join(map(str, scratch)))
    from prod_dmo_nbody.stages import nbody as nbody_mod

    monkeypatch.setattr(nbody_mod, "ANALYSIS_RANKS_PER_NODE", 2)  # the halo meshes spread over 4 ranks
    monkeypatch.setenv("FAKE_CORES", "4")
    codes = Codes(gadget=tiny.codes.gadget, rockstar=tiny.codes.rockstar, nodes=lau)
    kw = {"chunk": 3, "pace": Pace(io_wait_s=(), poll_s=0.05, poll_early_s=0.02), "build": False, "solver": fake_solver,
          "ctrees": tiny.ctrees}
    out = run_stages(ctx, ("setup", "nbody", "finalise"), codes=codes, **kw)
    assert [out[s]["state"] for s in ("setup", "nbody", "finalise")] == ["done"] * 3, out["nbody"]["info"]
    rec = ctx.ledger.get(RUN, "output_003")["info"]
    assert rec["ranks"] == 4 and rec["n_particles"] == 16**3 and rec["snapshot_bytes"] > 0
    assert not any((Path(scratch[1]) / RUN).rglob("*.hdf5"))  # node 1's files deleted by node 1
    monkeypatch.delenv("FAKE_NODE_SCRATCH")
    ctx1 = tiny.ctx()
    out1 = run_stages(ctx1, ("setup", "nbody", "finalise"), codes=tiny.codes, **kw)
    assert out1["nbody"]["state"] == "done" and ctx1.resources.nodes == 1
    for k in range(ctx.n_outputs):
        _, two = store.read(ctx.layout.products / f"out_{k:03d}.h5")
        _, one = store.read(ctx1.layout.products / f"out_{k:03d}.h5")
        a, b = {g.path: g for g in two}, {g.path: g for g in one}
        assert a.keys() == b.keys()
        for path in ("spectra/mm", "hmf/200m", "profiles/200m", "bias/vir"):
            if path in a:
                for name, ds in a[path].data.items():
                    np.testing.assert_allclose(ds.data, b[path].data[name].data, rtol=1e-9, atol=1e-12,
                                               err_msg=f"output {k} {path}/{name}")


def test_nodeops_main_in_one_process(tmp_path, monkeypatch):
    monkeypatch.setenv("PDN_SCRATCH", str(tmp_path / "node0"))
    monkeypatch.setenv("PDN_DATA", str(tmp_path / "data"))
    dirs, _ = spread(tmp_path, n_nodes=1)
    assert nodeops.main(["mkdir", "a/b", "c"]) == 0 and (tmp_path / "node0" / "a" / "b").is_dir()
    out = tmp_path / "inv.json"
    assert nodeops.main(["inventory", "snapdir_005", "--out", str(out)]) == 0
    assert json.loads(out.read_text())["total"] == 512
    assert nodeops.main(["delete", "snapdir_005", "--out", str(out)]) == 0
    assert json.loads(out.read_text())["nodes"] == 1 and not list(dirs[0].iterdir())
    assert nodeops.main(["remove", "a"]) == 0 and not (tmp_path / "node0" / "a").exists()


def test_analyse_main_in_one_process(two_nodes, monkeypatch, tmp_path):
    from prod_dmo_nbody import cosmology
    from prod_dmo_nbody.io.rockstar import COLUMNS, write_out_list
    from prod_dmo_nbody.stages import setup

    ctx, env, scratch = two_nodes
    for k, v in env.items():
        monkeypatch.setenv(k, v)
    monkeypatch.setenv("PDN_NODE", "0")
    setup.run(ctx, build=False, solver=fake_solver)
    from prod_dmo_nbody import parallel
    from prod_dmo_nbody.analysis import output

    seen, products = [], output.products
    monkeypatch.setattr(parallel, "cores", lambda: 3)
    monkeypatch.setattr(output, "products", lambda *a, **k: seen.append(k["workers"]) or products(*a, **k))
    rng = np.random.default_rng(5)
    pos = rng.uniform(0, ctx.box, (ctx.n**3, 3))
    m_p = cosmology.particle_mass(ctx.box, ctx.n, ctx.cosmo["omega_m"])
    local = scratch[0] / RUN
    work = ctx.layout.output
    infos = {}
    for k, a in ((0, 0.02), (1, 0.5)):
        snapshots.write_snapshot(local / f"snapdir_{k:03d}", k, a, ctx.box, m_p, pos, np.zeros_like(pos),
                                 np.arange(ctx.n**3), 4, ctx.cosmo["omega_m"], ctx.cosmo["h"])
        inv = work / f"inventory_{k:03d}.json"
        assert nodeops.main(["inventory", f"{RUN}/snapdir_{k:03d}", "--out", str(inv)]) == 0
        args = [RUN, str(k), "--suite", str(ctx.suite_path), "--inventory", str(inv), "--info", str(work / "i.json")]
        if k:
            n = 200
            mvir = 20.0 * m_p * rng.uniform(0.0, 1.0, n) ** (-1.0 / 0.9)
            cat = {c: np.zeros(n) for c in COLUMNS}
            cat.update({"ID": np.arange(n), "DescID": -np.ones(n), "Mvir": mvir, "M200b": 1.1 * mvir,
                        "M200c": 0.8 * mvir, "M500c": 0.6 * mvir, "Np": mvir / m_p, "Rvir": np.full(n, 300.0),
                        "Rs": np.full(n, 30.0), "X": rng.uniform(0, ctx.box, n), "Y": rng.uniform(0, ctx.box, n),
                        "Z": rng.uniform(0, ctx.box, n)})
            write_out_list(work / "out_1.list", a, cat)
            args += ["--catalogue", str(work / "out_1.list")]
        assert analyse.main(args) == 0
        infos[k] = json.loads((work / "i.json").read_text())
    assert infos[0]["info"]["ranks"] == 1 and infos[0]["info"]["n_particles"] == ctx.n**3
    peak = infos[0]["info"]["peak_rss_gib"]  # one rank: the sum over ranks is that rank's peak
    assert peak["sum"] == peak["max_rank"] > 0
    assert seen == [3, 3]  # the FFTs of the analysis take every core of the node
    attrs, groups = store.read(infos[1]["product"])
    assert attrs["output"] == 1 and attrs["a"] == 0.5 and "bnl/200m" in {g.path for g in groups}
