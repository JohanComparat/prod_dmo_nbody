import shlex
import subprocess
from pathlib import Path

import pytest

from prod_dmo_nbody import site

REPO = Path(__file__).resolve().parents[1]
BASE = {"HOME": "/home/u", "USER": "u"}


@pytest.mark.parametrize("host, expected", [("kraken-cpu", "kraken-cpu"), ("kraken-c13", "kraken-cpu"),
                                            ("kraken-f4", "kraken-cpu"), ("kraken-gpu", "kraken-gpu"),
                                            ("kraken-g14", "kraken-gpu"), ("dahu", "dahu"), ("dahu-12", "dahu"),
                                            ("lpsc-laptop", "laptop")])
def test_detect_from_host_name(host, expected):
    assert site.detect(host) == expected


@pytest.mark.parametrize("host", ["kraken-c5", "kraken-g15", "dahu-104", "mylaptop"])
def test_bash_env_detects_the_same_site_as_python(host):
    env_sh = shlex.quote(str(REPO / "jobs" / "_env.sh"))
    script = f"PDN_HOSTNAME={host}; unset PDN_SITE; source {env_sh}; echo $PDN_SITE"
    out = subprocess.run(["bash", "-c", script], capture_output=True, text=True, check=True,
                         env={"HOME": "/home/u", "PATH": "/usr/bin:/bin"})
    assert out.stdout.strip().splitlines()[-1] == site.detect(host)


def test_job_caches_stay_out_of_the_home(tmp_path):
    """A job writes no byte-code and keeps numba's and matplotlib's caches under $PDN_DATA/cache: the Kraken /home
    was full on 18 November 2026 and a run died on numba's cache next to the deployed code."""
    env_sh = shlex.quote(str(REPO / "jobs" / "_env.sh"))
    script = (f"PDN_HOSTNAME=mylaptop; source {env_sh}; PDN_DATA={tmp_path}; pdn_caches; "
              "echo $PYTHONDONTWRITEBYTECODE $PDN_CACHE $NUMBA_CACHE_DIR $MPLCONFIGDIR")
    out = subprocess.run(["bash", "-c", script], capture_output=True, text=True, check=True,
                         env={"HOME": "/home/u", "PATH": "/usr/bin:/bin"})
    assert out.stdout.split() == ["1", f"{tmp_path}/cache", f"{tmp_path}/cache/numba", f"{tmp_path}/cache/matplotlib"]
    assert (tmp_path / "cache" / "numba").is_dir()


def test_laptop_defaults_follow_home():
    s = site.resolve(BASE, hostname="mylaptop")
    assert s.name == "laptop" and s.missing == ()
    assert s.get("PDN_DATA") == Path("/home/u/data/prod_dmo_nbody")
    assert s.get("PDN_SCRATCH") == Path("/home/u/data/prod_dmo_nbody/scratch")
    assert s.get("PDN_ENV") == "dev" and s.get("PDN_SCHEDULER") == "local"
    assert s.get("PDN_CORES_PER_NODE") >= 1 and s.get("PDN_MEM_PER_NODE_GB") > 0
    assert s.get("PDN_PROJECT") is None


def test_kraken_refuses_to_resolve_without_a_project():
    with pytest.raises(site.SiteError, match="PDN_PROJECT") as err:
        site.resolve(BASE, hostname="kraken-cpu")
    assert "site.local.sh" in str(err.value)
    loose = site.resolve(BASE, hostname="kraken-cpu", strict=False)
    assert "PDN_PROJECT" in loose.missing and "PDN_DATA" in loose.missing


def test_kraken_with_a_project_writes_under_hoyt():
    s = site.resolve({**BASE, "PDN_PROJECT": "pr-x"}, hostname="kraken-c1")
    assert s.get("PDN_DATA") == Path("/hoyt/PROJECTS/pr-x/u/prod_dmo_nbody")
    assert s.get("PDN_RESTART") == Path("/hoyt/PROJECTS/pr-x/u/prod_dmo_nbody/restart")
    assert s.get("PDN_SCRATCH") == Path("/var/tmp/u/pdn")
    node = (s.get("PDN_CORES_PER_NODE"), s.get("PDN_MEM_PER_NODE_GB"), s.get("PDN_MAX_WALLTIME_H"))
    assert node == (192, 672.0, 48.0)
    assert s.get("PDN_CPU_CONSTRAINT") == "cpumodel='AMD EPYC 9654'"
    gpu = site.resolve({**BASE, "PDN_PROJECT": "pr-x"}, hostname="kraken-gpu")
    assert gpu.get("PDN_GPU_CONSTRAINT") == "gpumodel='H100'" and gpu.get("PDN_CUDA_ARCH") == 90


def test_environment_wins_and_paths_expand_the_tilde():
    s = site.resolve({**BASE, "PDN_DATA": "~/elsewhere", "PDN_ENV": "mine"}, hostname="mylaptop")
    assert s.get("PDN_DATA") == Path("~/elsewhere").expanduser()
    assert s.get("PDN_SCRATCH") == Path("~/elsewhere/scratch").expanduser()
    assert s.get("PDN_ENV") == "mine"


def test_generic_site_requires_data_and_conda():
    with pytest.raises(site.SiteError, match="PDN_DATA.*PDN_SCRATCH|PDN_DATA"):
        site.resolve({**BASE, "PDN_SITE": "generic"})
    s = site.resolve({**BASE, "PDN_SITE": "generic", "PDN_DATA": "/d", "PDN_CONDA": "/c", "PDN_ENV": "e"})
    assert s.get("PDN_SCRATCH") == Path("/d/scratch") and s.get("PDN_SCHEDULER") == "local"


def test_unknown_site_and_malformed_numbers_are_refused():
    with pytest.raises(site.SiteError, match="not one of"):
        site.resolve({**BASE, "PDN_SITE": "jeanzay"})
    s = site.resolve({**BASE, "PDN_CORES_PER_NODE": "many"}, hostname="mylaptop")
    with pytest.raises(site.SiteError, match="not a valid int"):
        s.get("PDN_CORES_PER_NODE")


def test_require_names_every_unset_variable():
    s = site.resolve(BASE, hostname="mylaptop")
    assert s.require("PDN_ENV") == "dev"
    assert s.require("PDN_ENV", "PDN_SCHEDULER") == ("dev", "local")
    with pytest.raises(site.SiteError, match="PDN_PROJECT, PDN_SSH_HOST"):
        s.require("PDN_PROJECT", "PDN_SSH_HOST")


def test_shell_exports_are_quoted():
    s = site.resolve({**BASE, "PDN_DATA": "/a b"}, hostname="mylaptop")
    lines = s.shell().splitlines()
    assert "export PDN_DATA='/a b'" in lines
    assert not any(line.startswith("export PDN_PROJECT") for line in lines)


def test_dahu_writes_under_silenus_on_four_gold_5318y_nodes_per_suite_node():
    with pytest.raises(site.SiteError, match="site dahu: PDN_PROJECT"):
        site.resolve(BASE, hostname="dahu")
    s = site.resolve({**BASE, "PDN_PROJECT": "pr-x"}, hostname="dahu-104")
    assert s.get("PDN_DATA") == Path("/silenus/PROJECTS/pr-x/u/prod_dmo_nbody")
    assert s.get("PDN_SCRATCH") == Path("/var/tmp/u/pdn") and s.get("PDN_SCHEDULER") == "oar"
    node = (s.get("PDN_CORES_PER_NODE"), s.get("PDN_MEM_PER_NODE_GB"), s.get("PDN_MAX_WALLTIME_H"))
    assert node == (48, 224.0, 48.0)
    assert s.get("PDN_CPU_CONSTRAINT") == "cpumodel='Gold 5318Y'" and s.get("PDN_ENV") == "dev-full"
    assert site.run_nodes(s, {"nodes": 1}) == 4 and site.run_nodes(s, {"nodes": 3}) == 12
    assert site.run_nodes(site.resolve({**BASE, "PDN_PROJECT": "pr-x"}, hostname="kraken-c1"), {"nodes": 3}) == 3
    assert site.run_nodes(site.Site("bare", {}), {"nodes": 2}) == 2


def test_dahu_bootstrap_sets_two_analysis_ranks_per_node():
    env_sh = shlex.quote(str(REPO / "jobs" / "_env.sh"))
    script = f"PDN_HOSTNAME=dahu-7; unset PDN_SITE; source {env_sh}; echo $PDN_ENV $PDN_ANALYSIS_RANKS_PER_NODE"
    out = subprocess.run(["bash", "-c", script], capture_output=True, text=True, check=True,
                         env={"HOME": "/home/u", "PATH": "/usr/bin:/bin"})
    assert out.stdout.split()[-2:] == ["dev-full", "2"]
