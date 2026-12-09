"""The analysis of an output killed for memory runs again at once with half the ranks (2026-12-05)."""

import json
from pathlib import Path
from types import SimpleNamespace

import pytest

from prod_dmo_nbody import codes
from prod_dmo_nbody.stages import nbody


def stage(tmp_path, monkeypatch, fail_at):
    """Return a stand-in for Nbody whose analysis launcher fails with `fail_at` {ranks: exit code}."""
    tried = []

    def run_checked(cmd, cwd, log, what):
        ranks = int(cmd[cmd.index("-np") + 1])
        tried.append(ranks)
        rc = fail_at.get(ranks, 0)
        if rc:
            err = RuntimeError(f"{what} failed (exit {rc})")
            err.returncode = rc
            raise err
        info = Path(cmd[cmd.index("--info") + 1])
        info.write_text(json.dumps({"product": "out_007.h5", "info": {"ranks": ranks}}))

    monkeypatch.setattr(codes, "run_checked", run_checked)
    monkeypatch.setattr(nbody.nodeops, "inventory", lambda d: {"files": {}})
    monkeypatch.setenv("PDN_ANALYSIS_RANKS", "16")
    ctx = SimpleNamespace(id="c00_L0240_N0752", suite_path=tmp_path / "suite.yaml",
                          site=SimpleNamespace(require=lambda key: "mpirun"))
    self = SimpleNamespace(ctx=ctx, work=tmp_path, logs=tmp_path / "logs", snapdir=lambda k: tmp_path / "snap")
    return self, tried


def test_an_analysis_killed_for_memory_runs_again_with_half_the_ranks(tmp_path, monkeypatch):
    self, tried = stage(tmp_path, monkeypatch, {16: nbody.OOM_EXIT, 8: nbody.OOM_EXIT})
    path, info = nbody.Nbody.products_mpi(self, 7, tmp_path / "cat.list")
    assert tried == [16, 8, 4]
    assert info["ranks"] == 4 and info["ranks_killed"] == [16, 8] and path == Path("out_007.h5")


def test_another_failure_of_the_analysis_is_not_tried_again(tmp_path, monkeypatch):
    self, tried = stage(tmp_path, monkeypatch, {16: 1})
    with pytest.raises(RuntimeError, match=r"failed \(exit 1\)"):
        nbody.Nbody.products_mpi(self, 7, tmp_path / "cat.list")
    assert tried == [16]


def test_an_analysis_killed_for_memory_on_one_rank_fails(tmp_path, monkeypatch):
    self, tried = stage(tmp_path, monkeypatch, {16: 137, 8: 137, 4: 137, 2: 137, 1: 137})
    with pytest.raises(RuntimeError, match=r"failed \(exit 137\)"):
        nbody.Nbody.products_mpi(self, 7, tmp_path / "cat.list")
    assert tried == [16, 8, 4, 2, 1]


def test_run_checked_carries_the_exit_code(tmp_path):
    with pytest.raises(RuntimeError) as err:
        codes.run_checked(["sh", "-c", "exit 3"], tmp_path, tmp_path / "x.log", "sh")
    assert err.value.returncode == 3


def nodes_stage(tmp_path, monkeypatch, fail_at, per_node=None):
    """Return a stand-in for Nbody on several nodes whose `on_nodes` fails with `fail_at` {ranks per node: exit}."""
    tried = []

    def on_nodes(module, args, name, per_node=1):
        tried.append(per_node)
        rc = fail_at.get(per_node, 0)
        if rc:
            err = RuntimeError(f"{module} failed (exit {rc})")
            err.returncode = rc
            raise err
        info = Path(args[args.index("--info") + 1])
        info.write_text(json.dumps({"product": "out_007.h5", "info": {"ranks": 3 * per_node}}))
        Path(args[args.index("--inventory") + 1]).write_text("{}")

    if per_node is None:
        monkeypatch.delenv("PDN_ANALYSIS_RANKS_PER_NODE", raising=False)
    else:
        monkeypatch.setenv("PDN_ANALYSIS_RANKS_PER_NODE", str(per_node))
    ctx = SimpleNamespace(id="c00_L2713_N1875", suite_path=tmp_path / "suite.yaml", layout=None)
    self = SimpleNamespace(ctx=ctx, work=tmp_path, nodes=object(), on_nodes=on_nodes)
    return self, tried


def test_an_analysis_on_several_nodes_killed_for_memory_runs_again_with_half_the_ranks_per_node(tmp_path, monkeypatch):
    self, tried = nodes_stage(tmp_path, monkeypatch, {16: nbody.OOM_EXIT, 8: nbody.OOM_EXIT})
    path, info = nbody.Nbody.products(self, 7, 0.5, None)
    assert tried == [16, 8, 4]
    assert info["ranks"] == 12 and info["ranks_killed_per_node"] == [16, 8] and path == Path("out_007.h5")


def test_the_ranks_per_node_of_the_analysis_come_from_the_site(tmp_path, monkeypatch):
    self, tried = nodes_stage(tmp_path, monkeypatch, {}, per_node=4)
    _, info = nbody.Nbody.products(self, 7, 0.5, None)
    assert tried == [4] and info == {"ranks": 12}


def test_another_failure_of_the_analysis_on_several_nodes_is_not_tried_again(tmp_path, monkeypatch):
    self, tried = nodes_stage(tmp_path, monkeypatch, {16: 1})
    with pytest.raises(RuntimeError, match=r"failed \(exit 1\)"):
        nbody.Nbody.products(self, 7, 0.5, None)
    assert tried == [16]
