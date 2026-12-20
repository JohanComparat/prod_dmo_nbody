import hashlib
import json

import numpy as np
import pytest

from prod_dmo_nbody.config import gadget, rockstar, run
from prod_dmo_nbody.site import SiteError, resolve
from prod_dmo_nbody.suite import spec


@pytest.fixture(scope="module")
def suite():
    return spec.load()


def kraken(tmp_path=None):
    env = {"HOME": "/home/u", "USER": "u", "PDN_SITE": "kraken-cpu", "PDN_PROJECT": "proj"}
    if tmp_path is not None:
        env.update(PDN_DATA=str(tmp_path / "data"), PDN_SCRATCH=str(tmp_path / "scratch"))
    return resolve(env=env)


def test_config_sh_options():
    text = gadget.config_sh(420, 840)
    lines = text.splitlines()
    assert lines[:3] == ["LEAN", "PERIODIC", "SELFGRAVITY"]
    for opt in ("PMGRID=840", "NGENIC=420", "NGENIC_2LPT", "CREATE_GRID", "LIGHTCONE", "LIGHTCONE_MASSMAPS",
                "POWERSPEC_ON_OUTPUT", "IDS_64BIT"):
        assert opt in lines
    assert "NGENIC_FIX_MODE_AMPLITUDES" not in text
    assert "NGENIC_FIX_MODE_AMPLITUDES" in gadget.config_sh(420, 840, fixed_amplitudes=True)
    bare = gadget.config_sh(420, 840, ngenic=False, lightcone=False).splitlines()
    assert "NGENIC=420" not in bare and "LIGHTCONE" not in bare
    assert gadget.config_hash(text) != gadget.config_hash(gadget.config_sh(1764, 3528))
    assert gadget.config_sh(420, 840, listeners=1) == text
    assert "NUMBER_OF_MPI_LISTENERS_PER_NODE=3" in gadget.config_sh(420, 840, listeners=3).splitlines()
    assert [run.listeners(c, n) for c, n in ((192, 1), (192, 2), (64, 2), (65, 2), (16, 51))] == [0, 3, 1, 2, 1]
    assert [run.files_per_node(c) for c in (189, 15, 3)] == [16, 15, 3]
    assert len(gadget.config_hash(text)) == 12


def test_params_round_trip_and_set_param():
    p = gadget.params(run_id="r", box=262.0, n=64, seed=7272, omega_m=0.3, omega_b=0.05, h=0.7, sigma8=0.8,
                      output_dir="/o", outputs_file="/o/outputs.txt", pk_file="/l/ngenic_pk.txt", softening=0.1024,
                      max_mem_mb=3500, n_files=16, max_files_io=16, max_step=0.006, time_limit_s=100,
                      lightcone={"nside": 1024, "thickness": 50.0, "z_max": 0.61})
    text = gadget.format_params(p, "r: test")
    back = gadget.read_params(text)
    assert text.startswith("%  r: test\n")
    assert float(back["Omega0"]) + float(back["OmegaLambda"]) == pytest.approx(1.0, abs=1e-12)
    assert back["Sigma8"] == "0.8" and back["Seed"] == "7272" and back["NumFilesPerSnapshot"] == "16"
    assert back["SofteningComovingClass0"] == "0.1024" and back["LightConeMassMapMaxRedshift"] == "0.61"
    assert back["InitCondFile"] == "/o/dummy"
    new = gadget.set_param(text, "TimeLimitCPU", 3600)
    assert gadget.read_params(new)["TimeLimitCPU"] == "3600"
    with pytest.raises(ValueError, match="the parameter file has 0 lines for TimeMaxx, expected 1"):
        gadget.set_param(text, "TimeMaxx", 1)
    with pytest.raises(ValueError, match="has 2 lines for Seed"):
        gadget.set_param(text + "Seed 1\n", "Seed", 2)
    ic = gadget.params(run_id="r", box=1, n=8, seed=1, omega_m=0.3, omega_b=0.05, h=0.7, sigma8=0.8, output_dir="/o",
                       outputs_file="x", pk_file="y", softening=0.01, max_mem_mb=1, n_files=2, max_files_io=2,
                       max_step=0.01, time_limit_s=1, ic_file="/ic/ics")
    assert ic["InitCondFile"] == "/ic/ics" and "Seed" not in ic and "LightConeMassMapsNside" not in ic


def test_output_lists(suite):
    a = suite["outputs"]["a"]
    assert gadget.outputs_txt(a).splitlines()[:2] == ["0.020000", "0.166667"]
    early = gadget.early_outputs(a, 0.025)
    assert list(early[:2]) == a[:2]
    assert np.diff(np.log(early[1:])).min() >= 0.025


def test_box_replicas_equal_gadget():
    # GADGET-4 6fb393b, 100 Mpc/h box, shells of 50 Mpc/h to z = 0.19: "Number of box replicas to check ... = 1064"
    assert gadget.shell_boundary(0.19, 0.3089, 50.0) == 550.0
    assert gadget.box_replicas(550.0, 100.0) == 1064
    assert gadget.box_replicas(50.0, 100.0) == 8 and gadget.box_replicas(100.0, 100.0) == 8
    assert gadget.box_replicas(100.001, 100.0) == 32


def test_lightcone_zmax_respects_gadget_replica_limit():
    for box in (100.0, 262.0, 484.0, 828.0):
        z = gadget.lightcone_zmax(box, 0.3089, 50.0, 5.0)
        assert round(z, 2) == z
        assert gadget.box_replicas(gadget.shell_boundary(z, 0.3089, 50.0), box) <= gadget.MAX_BOX_REPLICAS
        assert gadget.box_replicas(gadget.shell_boundary(z + 0.01, 0.3089, 50.0), box) > gadget.MAX_BOX_REPLICAS
    assert gadget.lightcone_zmax(100.0, 0.3089, 50.0, 2.0) == 0.17
    assert gadget.lightcone_zmax(2896.0, 0.3089, 50.0, 2.0) == 2.0
    assert gadget.lightcone_zmax(10.0, 0.3089, 50.0, 2.0) == 0.01
    with pytest.raises(ValueError, match="a box of 5.0 Mpc/h overlaps more than 1000 replicas within one shell"):
        gadget.lightcone_zmax(5.0, 0.3089, 50.0, 2.0)


def test_rockstar_cfg():
    cfg = rockstar.rockstar_cfg(inbase="/o", outbase="/s/rockstar", snapnames="/c/snapnames.txt", n_snaps=132,
                                n_files=48, softening=0.003713, nodes=3, per_node=64, port=32001, server="@HEAD_NODE@")
    lines = dict(line.split(" = ", 1) for line in cfg.splitlines())
    assert lines["NUM_WRITERS"] == "192" and lines["NUM_BLOCKS"] == "48" and lines["NUM_SNAPS"] == "132"
    assert lines["FORCE_RES"] == "0.003713" and lines["PARALLEL_IO_SERVER_ADDRESS"] == '"@HEAD_NODE@"'
    assert [lines[f"MASS_DEFINITION{i}"] for i in ("", "2", "3", "4")] == ['"vir"', '"200b"', '"200c"', '"500c"']
    with pytest.raises(ValueError, match="unknown Rockstar output format 'HDF5'"):
        rockstar.rockstar_cfg(inbase="", outbase="", snapnames="", n_snaps=1, n_files=1, softening=1, nodes=1,
                              per_node=1, port=1, output_format="HDF5")
    assert rockstar.snapnames(3) == "000\n001\n002\n"
    assert rockstar.writers_per_node(192) == 64 and rockstar.writers_per_node(12) == 12
    assert rockstar.writers_per_node(4) == 8 and rockstar.writers_per_node(14) == 12
    assert rockstar.writers_per_node(192, nodes=51) == 64 and rockstar.writers_per_node(11, nodes=7) == 10
    assert rockstar.factor_3(64) == (4, 4, 4) and rockstar.factor_3(4) == (2, 2, 1)
    assert rockstar.factor_3(14) == (2, 1, 7) and rockstar.factor_3(24) == (3, 2, 4)
    assert rockstar.factor_3(13) == (1, 1, 13) and rockstar.factor_3(64 * 51) == (12, 17, 16)


def test_one_node_run_files_on_kraken(suite):
    f = run.files(suite, "c00_L3103_N1120", kraken(), "abc")
    par = gadget.read_params(f["param.txt"])
    meta = json.loads(f["run.json"])
    assert meta["resources"] == {"nodes": 1, "cores_per_node": 192, "ranks": 192, "max_mem_mb": 3500, "n_files": 16,
                                 "max_files_io": 16, "rockstar_per_node": 64, "listeners": 0, "compute_per_node": 192}
    assert "NUMBER_OF_MPI_LISTENERS_PER_NODE" not in f["Config.sh"]
    box = meta["geometry"]["box"]
    assert par["BoxSize"] == str(box) and par["NSample"] == "1120" and par["MaxMemSize"] == "3500"
    assert float(par["SofteningComovingClass0"]) == pytest.approx(box / 1120 / 40, rel=1e-5)
    assert float(par["Sigma8"]) == suite["cosmologies"][0]["sigma8"]
    assert par["OutputDir"] == "/hoyt/PROJECTS/proj/u/prod_dmo_nbody/restart/c00_L3103_N1120"
    assert par["PowerSpectrumFile"] == "/hoyt/PROJECTS/proj/u/prod_dmo_nbody/linear/c00/ngenic_pk.txt"
    assert par["MaxSizeTimestep"] == "0.006" and par["LightConeMassMapMaxRedshift"] == "2.0"
    assert "PMGRID=2240" in f["Config.sh"] and "NGENIC_FIX_MODE_AMPLITUDES" in f["Config.sh"]
    assert meta["config_hash"] == gadget.config_hash(f["Config.sh"])
    assert 'OUTPUT_FORMAT = "BINARY"' in f["rockstar.cfg"] and '"127.0.0.1"' in f["rockstar.cfg"]
    assert len(f["outputs.txt"].splitlines()) == 132 and meta["suite_sha256"] == "abc"


def test_multinode_and_non_planck_runs(suite):
    f = run.files(suite, "c13_L0228_N1568", kraken(), "abc")
    meta = json.loads(f["run.json"])
    assert meta["resources"]["ranks"] == 384 and meta["resources"]["n_files"] == 32
    # GADGET-4 needs a listener per island of at most 64 ranks on several nodes (main.cc): 3 of 192, 189 compute
    assert meta["resources"]["listeners"] == 3 and meta["resources"]["compute_per_node"] == 189
    assert "NUMBER_OF_MPI_LISTENERS_PER_NODE=3" in f["Config.sh"].splitlines()
    assert '"@HEAD_NODE@"' in f["rockstar.cfg"] and 'OUTPUT_FORMAT = "BINARY"' in f["rockstar.cfg"]
    assert meta["lightcone"]["z_max"] == 0.43
    assert gadget.read_params(f["param.txt"])["Omega0"] == str(meta["cosmology"]["omega_m"])


def test_max_mem_size_is_capped_per_rank(suite):
    big = resolve(env={"HOME": "/h", "USER": "u", "PDN_SITE": "laptop", "PDN_CORES_PER_NODE": "4",
                       "PDN_MEM_PER_NODE_GB": "1298"})
    g = next(x for x in suite["geometries"] if x["name"] == "L3103_N1120")
    res = run.resources(big, spec.run(suite, "c00_L3103_N1120"), g)
    assert res.max_mem_mb == run.MAX_MEM_PER_RANK_MB == 32000


def test_a_dahu_run_has_four_nodes_of_48_cores_per_node_of_the_suite(suite):
    dahu = resolve(env={"HOME": "/h", "USER": "u", "PDN_PROJECT": "p", "PDN_SITE": "dahu"})
    g = next(x for x in suite["geometries"] if x["name"] == "L3103_N1120")
    res = run.resources(dahu, spec.run(suite, "c00_L3103_N1120"), g)
    assert (res.nodes, res.ranks, res.cores_per_node) == (4, 192, 48)
    assert (res.max_mem_mb, res.listeners, res.compute_per_node, res.n_files) == (4666, 1, 47, 64)


def test_refusals(suite):
    small = resolve(env={"HOME": "/h", "USER": "u", "PDN_SITE": "laptop", "PDN_CORES_PER_NODE": "8",
                         "PDN_MEM_PER_NODE_GB": "4"})
    with pytest.raises(SiteError, match=r"run c00_L3103_N1120 needs 351.2 GB \(250 B per particle\) and its "
                                        r"1 node\(s\) of site laptop have 4.0 GB"):
        run.files(suite, "c00_L3103_N1120", small, "x")
    one = resolve(env={"HOME": "/h", "USER": "u", "PDN_SITE": "laptop", "PDN_CORES_PER_NODE": "1",
                       "PDN_MEM_PER_NODE_GB": "672"})
    with pytest.raises(SiteError, match=r"run c13_L0228_N1568: 1 cores per node leave no rank to compute beside 1 "
                                        r"listener\(s\)"):
        run.files(suite, "c13_L0228_N1568", one, "x")
    assert "run.par" in run.files(suite, "c00_L1334_N0315_pkd000", kraken(), "x")  # tests/test_pkdgrav.py
    odd = dict(suite, runs=[dict(spec.run(suite, "c00_L1334_N0315"), code="abacus")])
    with pytest.raises(NotImplementedError, match="run c00_L1334_N0315: no configuration for the code abacus"):
        run.files(odd, "c00_L1334_N0315", kraken(), "x")
    with pytest.raises(KeyError, match="not in the suite"):
        run.files(suite, "c99_L1334_N0315", kraken(), "x")


def test_write_puts_every_file_in_the_config_directory(suite, tmp_path):
    site = kraken(tmp_path)
    d = run.write(suite, "c00_L3103_N1120", site, "abc")
    assert d == tmp_path / "data" / "runs" / "c00_L3103_N1120" / "config"
    assert sorted(p.name for p in d.iterdir()) == ["Config.sh", "outputs.txt", "outputs_early.txt", "param.txt",
                                                   "rockstar.cfg", "run.json", "snapnames.txt"]
    lay = run.layout(site, spec.run(suite, "c00_L3103_N1120"))
    assert lay.scratch == tmp_path / "scratch" / "c00_L3103_N1120"
    assert lay.output == tmp_path / "data" / "restart" / "c00_L3103_N1120"


def test_odd_grids_and_the_patches_in_the_build_name(suite, tmp_path, monkeypatch):
    """An odd N is configured (the build applies nbody/gadget4/ngenic_odd_n.patch); the patches enter the hash."""
    f = run.files(suite, "c00_L1334_N0315", kraken(), "abc")
    assert "NGENIC=315" in f["Config.sh"] and "PMGRID=630" in f["Config.sh"]
    assert [p.name for p in gadget.patches()] == ["ngenic_odd_n.patch"]
    text = f["Config.sh"]
    h = gadget.config_hash(text)
    d = tmp_path / "patches"
    d.mkdir()
    monkeypatch.setattr(gadget, "PATCHES", d)
    bare = gadget.config_hash(text)
    assert bare != h and bare == hashlib.sha256(text.encode()).hexdigest()[:12]
    (d / "ngenic_odd_n.patch").write_bytes((gadget.PATCHES.parent / "x").name.encode())
    assert gadget.config_hash(text) not in (h, bare)
