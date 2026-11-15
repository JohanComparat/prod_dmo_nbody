"""A stand-in for rockstar-galaxies in the pipeline tests.

    python fake_rockstar.py -c rockstar_snap.cfg     # the server
    python fake_rockstar.py -c auto-rockstar.cfg     # the clients

The server reads the configuration, checks that every block of snapshot RESTART_SNAP is there (Rockstar
fails otherwise), writes ``out_<k-1>.list`` again when the binary haloes of k - 1 exist (Rockstar adds the
descendants), then ``out_<k>.list`` with haloes at random and ``halos_<NNN>.0.bin`` (named after the
snapshot name, as Rockstar does), and last ``auto-rockstar.cfg``.  The clients do nothing.
FAKE_ROCKSTAR_FAIL=<k> makes the server fail at snapshot k; FAKE_ROCKSTAR_SLEEP_S makes it wait first.
"""

import os
import shutil
import sys
import time
from pathlib import Path

import h5py
import numpy as np

from prod_dmo_nbody.io.rockstar import COLUMNS, write_out_list

cfg_path = Path(sys.argv[sys.argv.index("-c") + 1])
if cfg_path.name == "auto-rockstar.cfg":
    sys.exit(0)
cfg = {}
for line in cfg_path.read_text().splitlines():
    if "=" in line:
        key, _, val = line.partition("=")
        cfg[key.strip()] = val.strip().strip('"')
time.sleep(float(os.environ.get("FAKE_ROCKSTAR_SLEEP_S", "0")))
from prod_dmo_nbody.config.rockstar import factor_3  # noqa: E402

if cfg.get("PERIODIC") == "1" and min(factor_3(int(cfg["NUM_WRITERS"]))) < 2:
    print("[Error] NUM_WRITERS should be the product of at least three factors larger than 1", flush=True)
    sys.exit(1)
k = int(cfg["RESTART_SNAP"])
if os.environ.get("FAKE_ROCKSTAR_FAIL") == str(k):
    print(f"[Error] fake failure at snapshot {k}", flush=True)
    sys.exit(1)
outbase, inbase = Path(cfg["OUTBASE"]), Path(cfg["INBASE"])
names = Path(cfg["SNAPSHOT_NAMES"]).read_text().split()
if len(names) != k + 1:
    print(f"[Error] {len(names)} snapshot names for snapshot {k}", flush=True)
    sys.exit(1)
files = [inbase / cfg["FILENAME"].replace("<snap>", names[k]).replace("<block>", str(b))
         for b in range(int(cfg["NUM_BLOCKS"]))]
missing = [str(f) for f in files if not f.exists()]
if missing:
    print(f"[Error] missing blocks {missing}", flush=True)
    sys.exit(1)
with h5py.File(files[0], "r") as f:
    hdr = f["Header"].attrs
    a, box, m_p = float(hdr["Time"]), float(hdr["BoxSize"]), float(hdr["MassTable"][1]) * 1e10
    assert "NumPart_Total_HighWord" in hdr, "add_rockstar_header was not applied"
prev = outbase / f"out_{k - 1}.list"
if list(outbase.glob(f"halos_{names[k - 1]}.*.bin")) and prev.exists():
    shutil.copy(prev, outbase / f".out_{k - 1}.tmp")
    (outbase / f".out_{k - 1}.tmp").replace(prev)
rng = np.random.default_rng(k)
n = 300
mvir = 20.0 * m_p * rng.uniform(0.0, 1.0, n) ** (-1.0 / 0.9)
cat = {c: np.zeros(n) for c in COLUMNS}
cat.update({"ID": np.arange(n) + 1000 * k, "DescID": -np.ones(n), "Mvir": mvir, "M200b": 1.1 * mvir,
            "M200c": 0.8 * mvir, "M500c": 0.6 * mvir, "Np": mvir / m_p,
            "Rvir": 1e3 * (3.0 * mvir / (4.0 * np.pi * 330.0 * 2.775e11 * 0.3)) ** (1.0 / 3.0), "Rs": np.full(n, 30.0),
            "X": rng.uniform(0, box, n), "Y": rng.uniform(0, box, n), "Z": rng.uniform(0, box, n)})
write_out_list(outbase / f"out_{k}.list", a, cat)
(outbase / f"halos_{names[k]}.0.bin").write_bytes(b"fake")
(outbase / "auto-rockstar.cfg").write_text("# fake\n")
print(f"fake Rockstar: {n} haloes at snapshot {k}", flush=True)
