"""Tier 4: the gates of a run, on synthetic products and in the pipeline with the fake codes."""

import json
from types import SimpleNamespace

import numpy as np
import pytest
from conftest import RUN, fake_solver

from prod_dmo_nbody import cosmology, gates, status
from prod_dmo_nbody.io.store import Column, Group
from prod_dmo_nbody.stages import run_stages
from prod_dmo_nbody.stages.nbody import Pace

K = np.array([0.01, 0.02, 0.04, 0.08])
PLIN = (np.logspace(-4, 1, 200), 2e4 * np.ones(200))


def mm(pk, k=K):
    n = len(k)
    return Group("spectra/mm", {"k": Column(k, "h/Mpc"), "pk": Column(np.asarray(pk, float), "(Mpc/h)^3"),
                                "n_modes": Column(np.full(n, 10.0), "1"), "fold": Column(np.ones(n, int), "1")})


def test_growth():
    a0, a = 0.02, 0.5
    g2 = (cosmology.growth_factor(a, 0.3) / cosmology.growth_factor(a0, 0.3)) ** 2
    p0 = np.array([100.0, 80.0, 50.0, 20.0])
    ok = gates.growth(mm(p0 * g2 * 1.01), mm(p0), a, a0, 0.3, PLIN)
    assert ok.passed and ok.value == pytest.approx(1.01) and ok.detail.startswith("2 shells to k = 0.02 h/Mpc")
    d2 = 0.02**3 * 2e4 * cosmology.growth_factor(a, 0.3) ** 2 / (2 * np.pi**2)
    assert ok.limit == pytest.approx(0.02 + d2)
    stalled = gates.growth(mm(p0 * g2 * 0.24), mm(p0), a, a0, 0.3, PLIN)  # GADGET-4 at TimeMax too early
    assert stalled.passed is False and stalled.value == pytest.approx(0.24)
    small = gates.growth(mm(p0 * g2, K * 10), mm(p0, K * 10), a, a0, 0.3, PLIN)  # no shell below 0.03 h/Mpc
    assert small.passed and small.detail.startswith("1 shells to k = 0.1 h/Mpc")
    other = gates.growth(mm(p0, K * 2), mm(p0), a, a0, 0.3, PLIN)
    assert other.passed is False and other.detail == "the shells of the output differ from those of output 0"


def test_growth_of_the_cb_field_with_massive_neutrinos():
    assert gates.cb_growth_exponent(0.0) == 1.0
    assert gates.cb_growth_exponent(0.0227) == pytest.approx(0.98630, abs=1e-5)
    a0, a = 0.02, 0.166
    d = cosmology.growth_factor(a, 0.3) / cosmology.growth_factor(a0, 0.3)
    p0 = np.array([100.0, 80.0, 50.0, 20.0])
    cb = mm(p0 * d ** (2 * gates.cb_growth_exponent(0.0227)))  # 0.3 eV at Omega_m = 0.31: 5.6 per cent less
    assert gates.growth(cb, mm(p0), a, a0, 0.3, PLIN, f_nu=0.0227).value == pytest.approx(1.0)
    assert gates.growth(cb, mm(p0), a, a0, 0.3, PLIN).passed is False


def hmf_group(counts, mean_mass, dndlnm, pm=1e10):
    n = len(counts)
    return Group("hmf/200m", {"counts": Column(np.asarray(counts), "1"),
                              "mean_mass": Column(np.asarray(mean_mass), "Msun/h"),
                              "dndlnm": Column(np.asarray(dndlnm, float), "(Mpc/h)^-3"),
                              "mass_edges": Column(np.arange(n + 1.0), "Msun/h"),
                              "dndlnm_err": Column(np.ones(n), "(Mpc/h)^-3")}, {"particle_mass": pm})


def test_hmf():
    m = np.array([1e12, 2e12, 4e12, 8e12])
    theory = lambda mm, z, c: np.full(len(mm), 1e-3)  # noqa: E731
    good = gates.hmf(hmf_group([500, 300, 200, 100], m, [1.1e-3, 1.2e-3, 0.9e-3, 1e-3]), 1.0, {}, theory)
    assert good.passed and good.value == pytest.approx(1.05) and good.limit == 0.3
    bad = gates.hmf(hmf_group([500, 300, 200, 100], m, np.full(4, 2e-3)), 1.0, {}, theory)
    assert bad.passed is False and bad.value == pytest.approx(2.0)
    few = gates.hmf(hmf_group([500, 300, 20, 10], m, np.full(4, 2e-3)), 1.0, {}, theory)
    assert few.passed is None and few.detail.startswith("2 bins of 100 haloes above 100 particles at z = 0")
    early = gates.hmf(hmf_group([500, 300, 200, 100], m, np.full(4, 2e-3)), 0.25, {}, theory)
    assert early.passed is None and "at z = 3" in early.detail
    c00 = {"id": "c00", "h": 0.6774, "omega_m": 0.3089, "omega_b": 0.0486, "sigma8": 0.8159, "n_s": 0.9667}
    t08 = gates.tinker08([1e13, 1e14], 0.0, c00)
    assert np.all(t08 > 0) and t08[0] > t08[1]


def test_disk(tmp_path):
    ctx = SimpleNamespace(n=100, resources=SimpleNamespace(nodes=2), layout=SimpleNamespace(scratch=tmp_path / "s"))
    need = 10 * 100**3 * 32 / 2
    assert gates.disk(ctx, 10, free=need).passed and gates.disk(ctx, 10, free=need - 1).passed is False
    v = gates.disk(ctx, 10, free=1e9)
    assert v.detail == f"1.0 GB free in {tmp_path / 's'} for 10 snapshots of 0.02 GB per node"
    assert gates.disk(ctx, 10).value > 0 and v.as_dict()["gate"] == "disk"


def test_a_run_that_stops_growing_fails_its_gate(tiny, monkeypatch):
    monkeypatch.setenv("FAKE_STALL_AFTER", "1")
    ctx = tiny.ctx()
    kw = {"codes": tiny.codes, "chunk": 2, "pace": Pace(io_wait_s=(), poll_s=0.05, poll_early_s=0.02), "build": False,
          "solver": fake_solver, "ctrees": tiny.ctrees}
    out = run_stages(ctx, ("setup", "nbody", "finalise"), **kw)
    assert out["nbody"]["state"] == "failed-gate" and "finalise" not in out
    rec = ctx.ledger.get(RUN, "output_002")
    assert rec["state"] == "failed-gate" and rec["info"]["error"].startswith("growth gate: ")
    assert ctx.ledger.get(RUN, "output_001")["state"] == "done"
    assert any((ctx.layout.output / "snapdir_002").glob("snapshot_*.hdf5"))  # kept for a look
    again = run_stages(ctx, ("nbody",), **kw)  # no later job clears it
    assert again["nbody"]["state"] == "failed-gate" and "outputs failed a physics gate: {2: 'growth gate" in \
        again["nbody"]["info"]["error"]
    assert status.row(ctx.suite, ctx.run, ctx.ledger)["state"] == "failed-gate"


def test_a_full_disk_fails_the_stage(tiny, monkeypatch):
    ctx = tiny.ctx()
    monkeypatch.setattr(gates.shutil, "disk_usage", lambda p: SimpleNamespace(free=1000))
    out = run_stages(ctx, ("setup", "nbody"), codes=tiny.codes, chunk=2, pace=Pace(io_wait_s=(), poll_s=0.05),
                     build=False, solver=fake_solver)
    assert out["nbody"]["state"] == "failed" and out["nbody"]["info"]["error"].startswith("disk gate: 0.0 GB free")
    assert out["nbody"]["info"]["parts"] == [] and json.dumps(out["nbody"]["info"]["disk_gate"])
