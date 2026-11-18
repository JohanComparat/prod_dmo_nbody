"""Tier 2: a 16^3 run of six outputs with the real GADGET-4, Rockstar and CAMB (``make check-codes``)."""

import os

import numpy as np
import pytest

from prod_dmo_nbody import build, cli, site
from prod_dmo_nbody.io import rockstar, store
from prod_dmo_nbody.ledger import Ledger

pytestmark = pytest.mark.codes

RUN = "c00_L0100_N0016"


@pytest.fixture
def env(tmp_path, monkeypatch):
    codes = site.resolve().require("PDN_CODES")
    if not (codes / "gadget4" / "Makefile").exists() or not build.rockstar_exe(codes).exists():
        pytest.skip(f"GADGET-4 source or Rockstar build missing in {codes}")
    for k, v in {"PDN_SITE": "laptop", "PDN_DATA": str(tmp_path / "data"), "PDN_CORES_PER_NODE": "4",
                 "PDN_CODES": str(codes)}.items():
        monkeypatch.setenv(k, v)
    suite = tmp_path / "tests.yaml"
    assert cli.main(["suite", "tests", "--path", str(suite), "--every", "33"]) == 0
    return tmp_path, suite


def test_a_run_with_the_real_codes(env, capsys):
    tmp, suite = env
    s = ["--suite", str(suite)]
    # setup inside `run --stage all`, as in a job: the executables are found after it writes Config.sh
    rc = cli.main(["run", RUN, *s, "--stage", "all", "--chunk", "2", "--poll-s", "0.5",
                   "--mpi-extra=--bind-to none --oversubscribe"])
    cap = capsys.readouterr()
    out = cap.out
    assert rc == 0, out + cap.err
    assert out.splitlines()[-3:] == [f"{RUN}: setup done", f"{RUN}: nbody done", f"{RUN}: finalise done"]
    run = tmp / "data" / "runs" / RUN
    files = sorted((run / "products").glob("out_*.h5"))
    assert len(files) == 6 and all(store.check(f) == [] for f in files)
    attrs, groups = store.read(files[-1])
    assert attrs["a"] == pytest.approx(1.0, abs=1e-6)
    by = {g.path: g for g in groups}
    mm = by["spectra/mm"]
    assert np.all(mm.data["pk"].data > 0) and by["hmf/200m"].data["counts"].data.sum() > 0
    cat = rockstar.read(run / "catalogues" / "out_5.list.gz", ("Mvir", "M200b"))
    assert len(cat["Mvir"]) > 0 and rockstar.scale_factor(run / "catalogues" / "out_5.list.gz") == pytest.approx(1.0)
    shells = sorted((run / "lightcone").glob("mapsdir_*"))
    assert shells and all(any(d.iterdir()) for d in shells)
    assert not (tmp / "data" / "restart" / RUN).exists()
    assert (run / "logs" / "gadget" / "info.txt").exists() and (run / "logs" / "gadget" / "powerspecs").is_dir()
    assert os.listdir(tmp / "data" / "scratch") == []
    recs = Ledger(tmp / "data" / "ledger").outputs(RUN, "done")
    growth = [g for r in recs.values() for g in r["info"].get("gates", []) if g["gate"] == "growth"]
    print("growth gate:", [(round(g["value"], 4), round(g["limit"], 4)) for g in growth])
    assert len(growth) == 5 and all(g["passed"] for g in growth)
