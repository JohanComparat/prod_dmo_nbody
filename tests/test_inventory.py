"""The inventory of the runs under a data directory."""
import json

import pytest

from prod_dmo_nbody import inventory


def _record(root, run, item, state, **info):
    p = root / "ledger" / run / f"{item}.json"
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps({"run": run, "item": item, "state": state, "info": info,
                             "end": f"2026-12-05T10:00:0{len(info)}",
                             "provenance": {"git_hash": "0123456789abcdef-deployed"}}))


def test_parse_run_id():
    assert inventory.parse_run_id("c00_L1334_N0315") == {
        "cosmology": "c00", "geometry": "L1334_N0315", "box": 1334, "n": 315, "code": "GADGET-4", "twin": False,
        "mnu_ev": None}
    pkd = inventory.parse_run_id("c00_L1334_N0315_pkd006")
    assert pkd["code"] == "PKDGRAV3" and pkd["mnu_ev"] == 0.06 and not pkd["twin"]
    twin = inventory.parse_run_id("c00_L0100_N0032_twin000")
    assert twin["code"] == "GADGET-4" and twin["twin"] and twin["mnu_ev"] == 0.0
    with pytest.raises(ValueError, match="not a run identifier: 'logs'"):
        inventory.parse_run_id("logs")


def test_inventory_of_a_finished_run_and_of_a_run_under_way(tmp_path):
    done, part = "c00_L0100_N0016", "c02_L0100_N0016"
    _record(tmp_path, done, "nbody", "done")
    _record(tmp_path, done, "finalise", "done", n_shells=3)
    _record(tmp_path, done, "output_000", "done", a=0.02)
    _record(tmp_path, done, "output_001", "done", a=0.5, rockstar_linked=False)
    _record(tmp_path, done, "output_002", "done", gap="snapshot lost, 2026-12-05")
    _record(tmp_path, done, "output_003", "done", a=1.0)
    root = tmp_path / "runs" / done
    (root / "products").mkdir(parents=True)
    for k, size in ((0, 10), (1, 20), (3, 30)):
        (root / "products" / f"out_{k:03d}.h5").write_bytes(b"x" * size)
    (root / "catalogues" / "trees").mkdir(parents=True)
    (root / "catalogues" / "hlists").mkdir()
    (root / "catalogues" / "out_1.list.gz").write_bytes(b"x")
    (root / "catalogues" / "trees" / "tree_0_0_0.dat.gz").write_bytes(b"x")
    (root / "manifest.json").write_text(json.dumps({"run": done, "files": {
        "products/out_000.h5": {"bytes": 10}, "products/out_001.h5": {"bytes": 20},
        "lightcone/shell_000.fits": {"bytes": 7}, "catalogues/out_1.list.gz": {"bytes": 1},
        "config/run.json": {"bytes": 99}}}))
    _record(tmp_path, part, "nbody", "stopped")
    _record(tmp_path, part, "output_000", "done", a=0.02)
    _record(tmp_path, part, "output_001", "failed", a=0.5)
    (tmp_path / "runs" / "not_a_run").mkdir()

    rows = inventory.inventory(tmp_path)
    assert [r["run"] for r in rows] == [done, part]
    r = rows[0]
    assert (r["state"], r["outputs"], r["outputs_done"]) == ("done", 4, 4)
    assert r["gaps"] == [2] and r["unlinked"] == [1]
    assert (r["z_min"], r["z_max"]) == (0.0, 49.0)
    assert (r["product_files"], r["product_bytes"]) == (3, 60)
    assert (r["catalogues"], r["trees"], r["hlists"], r["shells"]) == (1, 1, 0, 3)
    assert r["kept"] == {"products": {"files": 2, "bytes": 30}, "catalogues": {"files": 1, "bytes": 1},
                         "lightcone": {"files": 1, "bytes": 7}}
    assert r["git_hash"] == "0123456" and r["last_record"] == "2026-12-05T10:00:02"
    r = rows[1]
    assert (r["state"], r["outputs"], r["outputs_done"]) == ("stopped", 2, 1)
    assert r["kept"] is None and r["shells"] is None and r["product_files"] == 0
    assert (r["z_min"], r["z_max"]) == (49.0, 49.0)

    assert inventory.run_inventory(tmp_path, "c05_L0100_N0016")["state"] == "pending"
    assert inventory.run_inventory(tmp_path, "c05_L0100_N0016")["last_record"] is None
    fetched = tmp_path / "runs" / "c00_L0100_N0016_pkd006"  # kept files without their ledger
    fetched.mkdir()
    (fetched / "manifest.json").write_text(json.dumps({"files": {"products/out_000.h5": {"bytes": 5}}}))
    r = inventory.run_inventory(tmp_path, fetched.name)
    assert r["state"] == "done" and r["kept"]["products"] == {"files": 1, "bytes": 5} and r["outputs"] == 0
    assert inventory.run_inventory(tmp_path, "c05_L0100_N0016")["git_hash"] is None
    assert inventory.inventory(tmp_path / "nothing") == []
