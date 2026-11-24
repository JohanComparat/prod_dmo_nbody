"""The cancellation test C8 at small size with the real codes (``make check-c8``, about an hour on a laptop).

Before the runs on Kraken, the assumptions of the test, on six runs of 120 Mpc/h (32^3 and 128^3; c00, c02, c10):
* T1, the coarse and the fine boxes start from the same modes: N-GenIC fills the phases from the centre of k-space
  outwards, so the modes of the coarse box are those of the fine one;
* T2, the amplitudes are fixed: |delta_k|^2 / V equals P_lin(k) at the start, mode by mode;

T1 and T2 read the modes of output 0, where the particles still sit on their lattice and are painted on a mesh of
ng = N cells: the aliases of the displacement field then bias each mode by an amount that grows with k / k_lattice
(a scatter of 0.17 in |delta|^2 at k <= 0.3 h/Mpc in the 32^3 box, 0.055 in the 128^3 box, against 1 for random
amplitudes).  T1 therefore stops at k = 0.15 h/Mpc (0.09 k_lattice of the coarse box), T2 uses the fine box.
* T3, the cosmologies share the phases;
* T4, every run goes to the end (nine outputs, catalogues kept, merger trees) and tools/c8_cancellation.py gives
  D_c at every output after the first.
"""

import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from prod_dmo_nbody import build, cancellation, cli, cosmology, linear, site
from prod_dmo_nbody.io import store
from prod_dmo_nbody.ledger import Ledger
from prod_dmo_nbody.suite import spec

pytestmark = [pytest.mark.codes, pytest.mark.slow, pytest.mark.c8]

BOX, N = 120.0, int(os.environ.get("PDN_C8_N", "32"))  # CHK8 runs it at 33 (an odd coarse grid)
KMAX_T1 = 0.15
"""h/Mpc; the coarse lattice aliases the modes of output 0 above (see the module docstring)."""
ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def runs(tmp_path_factory):
    codes = site.resolve().require("PDN_CODES")
    if not (codes / "gadget4" / "Makefile").exists() or not build.rockstar_exe(codes).exists():
        pytest.skip(f"GADGET-4 source or Rockstar build missing in {codes}")
    tmp = tmp_path_factory.mktemp("c8")
    mp = pytest.MonkeyPatch()
    for k, v in {"PDN_SITE": "laptop", "PDN_DATA": str(tmp / "data"), "PDN_CORES_PER_NODE": "16",
                 "PDN_CODES": str(codes)}.items():
        mp.setenv(k, v)
    suite_path = tmp / "c8.yaml"
    assert subprocess.run([sys.executable, str(ROOT / "tools" / "make_c8_suite.py"), str(suite_path), str(BOX),
                           str(N)], check=True, cwd=ROOT).returncode == 0
    s = spec.load(suite_path)
    for r in s["runs"]:
        rc = cli.main(["run", r["id"], "--suite", str(suite_path), "--stage", "all", "--poll-s", "0.5",
                       "--mpi-extra=--bind-to none --oversubscribe"])
        assert rc == 0, r["id"]
    yield tmp / "data", suite_path, s
    mp.undo()


def modes(data, rid, k=0):
    _, groups = store.read(data / "runs" / rid / "products" / f"out_{k:03d}.h5")
    g = {x.path: x for x in groups}["spectra/modes"]
    return {tuple(i): d for i, d in zip(g.data["index"].data.tolist(), g.data["delta"].data, strict=True)}


def common(m1, m2, kmax):
    keys = [x for x in m1 if x in m2 and 0 < 2 * np.pi / BOX * np.sqrt(sum(v * v for v in x)) <= kmax]
    return np.array([m1[x] for x in keys]), np.array([m2[x] for x in keys]), keys


def test_t1_coarse_and_fine_start_from_the_same_modes(runs):
    data, _, _ = runs
    for c, (coarse, fine) in cancellation.run_ids(BOX, N).items():
        a, b, keys = common(modes(data, coarse), modes(data, fine), KMAX_T1)
        r = a / b
        print(f"T1 {c}: {len(keys)} modes, |ratio - 1| median {np.median(np.abs(r - 1)):.4f}, "
              f"phase median {np.median(np.abs(np.angle(r))):.4f} rad")
        assert len(keys) > 40
        assert np.median(np.abs(r - 1)) < 0.05 and np.median(np.abs(np.angle(r))) < 0.05


def test_t2_the_amplitudes_are_fixed(runs):
    data, _, s = runs
    cos = {c["id"]: c for c in s["cosmologies"]}
    for c, (_, fine) in cancellation.run_ids(BOX, N).items():
        m = modes(data, fine)
        keys = [x for x in m if 0 < 2 * np.pi / BOX * np.sqrt(sum(v * v for v in x)) <= 0.3]
        k = np.array([2 * np.pi / BOX * np.sqrt(sum(v * v for v in x)) for x in keys])
        p = np.abs(np.array([m[x] for x in keys])) ** 2 / BOX**3
        lin = linear.camb_power(cos[c])
        a0 = s["outputs"]["a"][0]
        g = float(cosmology.growth_factor(a0, cos[c]["omega_m"]) / cosmology.growth_factor(1.0, cos[c]["omega_m"]))
        q = p / (np.interp(k, lin.k, lin.pk) * g**2)
        print(f"T2 {c}: {len(q)} modes, |delta|^2/V over P_lin(z_start): mean {q.mean():.4f}, "
              f"scatter {q.std() / q.mean():.4f} (random amplitudes: 1)")
        assert q.std() / q.mean() < 0.1 and abs(q.mean() - 1) < 0.02


def test_t3_the_cosmologies_share_the_phases(runs):
    data, _, _ = runs
    ids = cancellation.run_ids(BOX, N)
    ref = modes(data, ids["c00"][0])
    for c in ("c02", "c10"):
        a, b, keys = common(modes(data, ids[c][0]), ref, 0.3)
        ph = np.abs(np.angle(a / b))
        print(f"T3 {c}: {len(keys)} modes, phase difference median {np.median(ph):.4f} rad")
        assert np.median(ph) < 0.05


def test_t4_every_run_ends_and_dc_is_measured(runs, tmp_path):
    data, suite_path, s = runs
    led = Ledger(data / "ledger")
    for r in s["runs"]:
        assert led.state(r["id"], "finalise") == "done", r["id"]
        recs = led.outputs(r["id"], "done")
        assert len(recs) == 9, r["id"]
        assert all(g["passed"] is not False for x in recs.values() for g in x["info"].get("gates", []))
        cats = cancellation.catalogues(data, r["id"])
        assert sorted(cats) == list(range(1, 9)), r["id"]
    out = tmp_path / "c8.json"
    subprocess.run([sys.executable, str(ROOT / "tools" / "c8_cancellation.py"), str(data), str(suite_path),
                    str(out), "2"], check=True, cwd=ROOT)
    res = json.loads(out.read_text())
    assert sorted({r["output"] for r in res["rows"]}) == list(range(1, 9))
    assert {r["cosmology"] for r in res["rows"]} == {"c02", "c10"}
    last = [r for r in res["rows"] if r["output"] == 8]
    for r in last:
        print(f"T4 z = 0 {r['cosmology']}: D = {r['D']:.3f} +- {r['D_err']:.3f}, N {r['N_coarse']} / {r['N_fine']}, "
              f"deficit {r['deficit_coarse']:.3f}")
    assert all(r["N_fine"] > 0 for r in last)
