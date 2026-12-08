"""Tier 3 on several nodes: run by ``prod-dmo-nbody certify --nodes 2`` in a job on two nodes of the cluster.

The products of a snapshot whose files lie on the local disks of both nodes, computed by one rank on each node,
must equal those of one rank reading every file; and a 32^3 run of the test suite must go through every stage
with GADGET-4, Rockstar and the analysis on both nodes.
The data go to a directory of the home, which every node sees, and the snapshots to ``/var/tmp`` on each node.
Without a job on two nodes or more (``OAR_NODEFILE``), the tests skip, which a certificate does not allow.
"""

import os
import shutil
import sys
import uuid
from pathlib import Path

import numpy as np
import pytest

from prod_dmo_nbody import certify, cli, codes, nodes
from prod_dmo_nbody.analysis import output
from prod_dmo_nbody.io import snapshots, store
from prod_dmo_nbody.site import resolve
from prod_dmo_nbody.stages.context import Context

pytestmark = pytest.mark.cluster

RUN = "c00_L0100_N0032"
WRITE = '''
import sys
from pathlib import Path
import numpy as np
from prod_dmo_nbody import nodes
from prod_dmo_nbody.io import snapshots
hostfile, local = sys.argv[1], Path(sys.argv[2])
n, n_files, compute = (int(x) for x in sys.argv[3:6])
me, n_nodes = nodes.my_node(hostfile), len(nodes.read_hostfile(hostfile))
pos = np.random.default_rng(11).uniform(0.0, 100.0, (n**3, 3))
paths = snapshots.write_snapshot(local, 0, 0.02, 100.0, 1e11, pos, np.zeros_like(pos), np.arange(n**3), n_files, 0.3,
                                 0.7)
for i, p in enumerate(paths):
    if snapshots.writer_node(i, n_files, n_nodes * compute, compute) != me:
        p.unlink()
'''


@pytest.fixture
def job(monkeypatch):
    """The environment of a job on the nodes of ``OAR_NODEFILE``: shared data in the home, scratch in /var/tmp."""
    hosts = certify.job_hosts()
    if len(hosts) < 2:
        pytest.skip("not in a job on two nodes or more")
    nodefile = os.environ.get("PDN_NODEFILE") or os.environ["OAR_NODEFILE"]
    slots = Path(nodefile).read_text().split().count(hosts[0])
    tag = uuid.uuid4().hex[:8]
    shared = Path(os.environ.get("PDN_CACHE", Path.home() / ".cache")) / "pdn_cluster_tests" / tag
    env = {"PDN_SITE": "laptop", "PDN_DATA": str(shared / "data"),
           "PDN_SCRATCH": f"/var/tmp/{os.environ['USER']}/pdn_{tag}",
           "PDN_CORES_PER_NODE": str(slots), "PDN_MEM_PER_NODE_GB": f"{672 * slots / 192:.1f}",
           "PDN_NODEFILE": nodefile, "PDN_MPI_AGENT": "oarsh" if hosts[0].startswith("kraken") else ""}
    for k, v in env.items():
        monkeypatch.setenv(k, v)
    suite = shared / "tests2.yaml"
    assert cli.main(["suite", "tests", "--path", str(suite), "--every", "33", "--nodes", str(len(hosts))]) == 0
    ctx = Context.load(RUN, site=resolve(), suite_path=suite)
    yield ctx, suite, hosts
    lau = nodes.launcher(ctx)
    cmd = lau.command([sys.executable, "-m", "mpi4py", "-m", "prod_dmo_nbody.nodeops", "remove", "."])
    codes.run_checked(cmd, shared, shared / "remove.log", "remove")
    shutil.rmtree(shared, ignore_errors=True)


def test_products_of_files_on_every_node_equal_those_of_one_rank(job):
    ctx, suite, hosts = job
    lau = nodes.launcher(ctx)
    res, work = ctx.resources, ctx.layout.output
    local = ctx.layout.scratch / "snapdir_000"
    script = work / "write.py"
    script.write_text(WRITE)
    run = codes.run_checked
    run(lau.command([sys.executable, script, lau.hostfile, local, ctx.n, res.n_files, res.compute_per_node]), work,
        work / "write.log", "writing the snapshot")
    inv_path = work / "inventory_000.json"
    run(lau.command([sys.executable, "-m", "mpi4py", "-m", "prod_dmo_nbody.nodeops", "inventory", f"{RUN}/snapdir_000",
                     "--hostfile", lau.hostfile, "--out", inv_path]), work, work / "inventory.log", "inventory")
    info = work / "products.json"
    run(lau.command([sys.executable, "-m", "mpi4py", "-m", "prod_dmo_nbody.stages.analyse", RUN, 0, "--suite", suite,
                     "--inventory", inv_path, "--info", info]), work, work / "products.log", "products")
    _, groups = store.read(ctx.layout.products / "out_000.h5")
    two = {g.path: g for g in groups}
    pos = np.random.default_rng(11).uniform(0.0, 100.0, (ctx.n**3, 3))
    ref = snapshots.write_snapshot(work / "all", 0, 0.02, 100.0, 1e11, pos, np.zeros_like(pos), np.arange(ctx.n**3),
                                   res.n_files, 0.3, 0.7)
    one, _ = output.products(ref, box=ctx.box, n=ctx.n, particle_mass=ctx.particle_mass)
    one = {g.path: g for g in one}
    assert two.keys() == one.keys() == {"spectra/mm", "spectra/modes"}
    for path in one:
        for name, ds in one[path].data.items():
            np.testing.assert_allclose(two[path].data[name].data, ds.data, rtol=1e-9, atol=1e-12,
                                       err_msg=f"{path}/{name}")


def test_a_run_on_every_node_with_the_real_codes(job, capsys):
    ctx, suite, hosts = job
    rc = cli.main(["run", RUN, "--suite", str(suite), "--stage", "all", "--chunk", "2", "--poll-s", "1"])
    out = capsys.readouterr().out
    assert rc == 0, out
    files = sorted(ctx.layout.products.glob("out_*.h5"))
    assert len(files) == ctx.n_outputs and all(store.check(f) == [] for f in files)
    recs = ctx.ledger.outputs(RUN, "done")
    from prod_dmo_nbody.stages.nbody import ANALYSIS_RANKS_PER_NODE

    assert all(r["info"]["ranks"] == len(hosts) * ANALYSIS_RANKS_PER_NODE for r in recs.values())
    assert len(list(ctx.layout.catalogues.glob("out_*.list.gz"))) == ctx.n_outputs - 1
    assert all("accretion_history_reset" not in r["info"] for r in recs.values())
    assert any(g.path == "accretion/200m" for g in store.read(files[-1])[1])
