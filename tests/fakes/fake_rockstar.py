"""A stand-in for rockstar-galaxies in the pipeline tests.

    python fake_rockstar.py -c rockstar_snap.cfg     # the server
    python fake_rockstar.py -c auto-rockstar.cfg     # the clients

The server reads the configuration, checks that every block of snapshot RESTART_SNAP is there (Rockstar
fails otherwise), writes ``out_<k-1>.list`` again when the binary haloes of k - 1 exist, with the descendants as
Rockstar does (halo i of k - 1 becomes halo i of k), then ``out_<k>.list`` with haloes at random and
``halos_<NNN>.0.bin`` (named after the snapshot name, as Rockstar does), and last ``auto-rockstar.cfg``.
The clients do nothing on one node.
On several nodes (NUM_WRITERS / FORK_PROCESSORS_PER_MACHINE > 1) the server needs the address of this node, and
the client of node ``PDN_NODE`` checks that the blocks Rockstar's readers read there (block b on node
b // (blocks per node)) are on its disk, ``$PDN_SCRATCH/<run>/snapdir_NNN``, with Rockstar's header.
It fails, as Rockstar does, when snapshot k > STARTING_SNAP finds no binary haloes of k - 1.
FAKE_ROCKSTAR_FAIL=<k> makes the server fail at snapshot k; FAKE_ROCKSTAR_SLEEP_S makes it wait first.
"""

import os
import shutil
import sys
import time
from pathlib import Path

import h5py
import numpy as np

from prod_dmo_nbody.io.rockstar import COLUMNS, read, scale_factor, write_out_list

cfg_path = Path(sys.argv[sys.argv.index("-c") + 1])
cfg = {}
for line in cfg_path.read_text().splitlines():
    if "=" in line:
        key, _, val = line.partition("=")
        cfg[key.strip()] = val.strip().strip('"')
n_nodes = int(cfg["NUM_WRITERS"]) // int(cfg["FORK_PROCESSORS_PER_MACHINE"]) if cfg else 1
if cfg_path.name == "auto-rockstar.cfg":
    if n_nodes == 1:
        sys.exit(0)
    node, blocks = int(os.environ["PDN_NODE"]), int(cfg["NUM_BLOCKS"])
    k = int(cfg["RESTART_SNAP"])
    names = Path(cfg["SNAPSHOT_NAMES"]).read_text().split()
    local = Path(os.environ["PDN_SCRATCH"]) / Path(cfg["INBASE"]).name
    per = blocks // n_nodes
    for b in range(node * per, (node + 1) * per):
        f = local / cfg["FILENAME"].replace("<snap>", names[k]).replace("<block>", str(b))
        if not f.exists():
            print(f"[Error] node {node}: block {b} is not on this node ({f})", flush=True)
            sys.exit(1)
        with h5py.File(f, "r") as h:
            if "NumPart_Total_HighWord" not in h["Header"].attrs:
                print(f"[Error] node {node}: {f} lacks Rockstar's header", flush=True)
                sys.exit(1)
    sys.exit(0)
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
if n_nodes > 1:  # the clients check the blocks on their nodes; this node holds some of them
    if "@" in cfg["PARALLEL_IO_SERVER_ADDRESS"]:
        print(f"[Error] server address {cfg['PARALLEL_IO_SERVER_ADDRESS']}", flush=True)
        sys.exit(1)
    files = [f for f in files if f.exists()]
missing = [str(f) for f in files if not f.exists()]
if missing or not files:
    print(f"[Error] missing blocks {missing}", flush=True)
    sys.exit(1)
with h5py.File(files[0], "r") as f:
    hdr = f["Header"].attrs
    a, box, m_p = float(hdr["Time"]), float(hdr["BoxSize"]), float(hdr["MassTable"][1]) * 1e10
    assert "NumPart_Total_HighWord" in hdr, "add_rockstar_header was not applied"
if k > int(cfg.get("STARTING_SNAP", 1)) and not list(outbase.glob(f"halos_{names[k - 1]}.*.bin")):
    print(f"[Error] cannot open halos_{names[k - 1]}.0.bin to link snapshot {k}", flush=True)  # as Rockstar
    sys.exit(1)
prev = outbase / f"out_{k - 1}.list"
if list(outbase.glob(f"halos_{names[k - 1]}.*.bin")) and prev.exists() and k > int(cfg.get("STARTING_SNAP", 1)):
    before = read(prev)
    before["DescID"] = before["ID"] + 1000.0
    write_out_list(outbase / f".out_{k - 1}.tmp", scale_factor(prev), before)
    (outbase / f".out_{k - 1}.tmp").replace(prev)
elif list(outbase.glob(f"halos_{names[k - 1]}.*.bin")) and prev.exists():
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
(outbase / f"halos_{names[k]}.0.bin").write_bytes(b"fake".ljust(256, b"\0"))  # as long as the header
(outbase / "auto-rockstar.cfg").write_text(cfg_path.read_text())
print(f"fake Rockstar: {n} haloes at snapshot {k}", flush=True)
