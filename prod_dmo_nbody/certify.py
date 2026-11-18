"""The certificate of a deployed code: the tests passed on the cluster, in a job, before any production run.

:func:`certify` runs, from the copy this package runs from:

* the suite check (``suite/suite.yaml`` equal to what the code builds);
* the tests of tiers 0-2 (:data:`MARKERS`): the unit tests, the pipeline with fake codes, the MPI tests and the
  run with the real GADGET-4 and Rockstar;
* in a job on several nodes, also the tests marked ``cluster`` (:data:`MARKERS_NODES`): the products of a
  snapshot spread over the nodes' disks against those of one rank, and a run with the real codes on the nodes;

and, if the suite agrees and every test passed with none skipped, writes ``$PDN_DATA/certificates/<hash>.json``
(``<hash>.multinode.json`` on several nodes) with the git hash, the host, the versions of the env and the
checksums of the external codes.
A tree with uncommitted changes, or without a hash, is refused.
:func:`prod_dmo_nbody.submit.submit` refuses a run of the frozen suite without the certificate of the code.
"""

import hashlib
import importlib.metadata
import os
import subprocess
import sys
import tempfile
import time
import xml.etree.ElementTree as ET
from pathlib import Path

from prod_dmo_nbody import build, provenance
from prod_dmo_nbody.io.atomic import write_json
from prod_dmo_nbody.submit import certificate
from prod_dmo_nbody.suite import spec

MARKERS = "not slow and not cluster and not gpu and not paper and not emu"
"""The tests of a certificate: tiers 0-2, without the comparison with the paper's tables (``suite/suite.yaml`` carries
them, and the suite check compares it with the code) and without the contract with the emulators, whose packages
the cluster's env need not hold."""
MARKERS_NODES = "not slow and not gpu and not paper and not emu"
"""The tests of a certificate on several nodes: those of :data:`MARKERS` and the tests marked ``cluster``."""
MARKERS_GPU = "not slow and not cluster and not paper and not emu"
"""The tests of a certificate on a GPU node (kraken-gpu): those of :data:`MARKERS` and the tests marked ``gpu``, the
PKDGRAV3 runs of tier 2 (``tests/test_pkdgrav_codes.py``)."""
PACKAGES = ("numpy", "scipy", "h5py", "numba", "camb", "mpi4py", "pyyaml", "astropy", "colossus")
"""Python packages whose versions the certificate records."""


class CertifyError(RuntimeError):
    """The code was not certified, and why."""


def sha256(path):
    """Return the sha256 of a file."""
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def environment(site, run=subprocess.run):
    """Return the env of the certificate: Python, the conda env, the package versions and ``mpirun --version``."""
    versions = {}
    for name in PACKAGES:
        try:
            versions[name] = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            versions[name] = None
    try:
        out = run([site.get("PDN_MPIRUN") or "mpirun", "--version"], capture_output=True, text=True)
        mpi = (out.stdout or "").strip().splitlines()[0] if out.returncode == 0 and out.stdout else None
    except OSError:
        mpi = None
    return {"python": sys.version.split()[0], "conda_env": site.get("PDN_ENV"),
            "conda_prefix": os.environ.get("CONDA_PREFIX"), "packages": versions, "mpirun": mpi}


def codes(site, gpu=False):
    """Return the sha256 of the Rockstar and consistent-trees executables in ``PDN_CODES``, and of PKDGRAV3's with
    `gpu`."""
    root = site.require("PDN_CODES")
    exes = {"rockstar-galaxies": build.rockstar_exe(root),
            "gravitational_consistency": build.ctrees_dir(root) / "gravitational_consistency"}
    if gpu:
        exes["pkdgrav3"] = build.pkdgrav_exe(root)
    return {k: sha256(p) if p.exists() else None for k, p in exes.items()}


def junit_counts(path):
    """Return the tests, failures, errors and skipped tests of a JUnit XML report, and the names skipped."""
    root = ET.parse(path).getroot()
    suites = [root] if root.tag == "testsuite" else list(root.iter("testsuite"))
    counts = {k: sum(int(s.get(k, 0)) for s in suites) for k in ("tests", "failures", "errors", "skipped")}
    skipped = [f"{c.get('classname')}::{c.get('name')}" for c in root.iter("testcase") if c.find("skipped") is not None]
    return counts, skipped


def run_tests(root=provenance.ROOT, markers=MARKERS, run=subprocess.run):
    """Run the tests of `markers` from the checkout `root`; return (exit status, counts, skipped, wall time in s)."""
    with tempfile.TemporaryDirectory() as tmp:
        report = Path(tmp) / "junit.xml"
        t0 = time.time()
        rc = run([sys.executable, "-m", "pytest", "-q", "-rs", "-p", "no:cacheprovider", "-m", markers,
                  f"--junitxml={report}", "tests"], cwd=root).returncode
        wall = time.time() - t0
        if not report.exists():
            raise CertifyError(f"pytest wrote no report (exit {rc})")
        counts, skipped = junit_counts(report)
    return rc, counts, skipped, wall


def job_hosts(env=None):
    """Return the hosts of this job, from ``PDN_NODEFILE`` or ``OAR_NODEFILE``, in file order (empty without)."""
    env = os.environ if env is None else env
    path = env.get("PDN_NODEFILE") or env.get("OAR_NODEFILE")
    if not path or not Path(path).exists():
        return []
    return list(dict.fromkeys(Path(path).read_text().split()))


def certify(site, git_hash=None, run=subprocess.run, suite_path=spec.DEFAULT_PATH, nodes=1, env=None, gpu=None):
    """Run the checks and write the certificate of the code; return its path, or raise CertifyError.

    With `nodes` above 1, the job must have that many nodes, and the tests marked ``cluster`` run too.
    With `gpu` (by default on the site kraken-gpu), the tests marked ``gpu`` run too, PKDGRAV3 at 32^3 and 33^3
    among them, and the certificate is ``<hash>.gpu.json``, which a PKDGRAV3 run needs.
    """
    gpu = site.name == "kraken-gpu" if gpu is None else bool(gpu)
    if gpu and nodes > 1:
        raise CertifyError("a GPU certificate is of one node: the PKDGRAV3 runs take one")
    git_hash = git_hash or provenance.git_hash()
    if git_hash.endswith("-dirty") or git_hash == "unknown":
        raise CertifyError(f"the code is at {git_hash}: only a committed, deployed hash is certified")
    hosts = job_hosts(env)
    if nodes > 1 and len(hosts) != nodes:
        raise CertifyError(f"a certificate on {nodes} nodes needs a job on {nodes} nodes; this job has "
                           f"{len(hosts)} ({', '.join(hosts) or 'no node file'})")
    diffs = spec.check(suite_path)
    if diffs:
        raise CertifyError(f"{suite_path} differs from the code in: {', '.join(diffs)}")
    markers = MARKERS_GPU if gpu else MARKERS_NODES if nodes > 1 else MARKERS
    rc, counts, skipped, wall = run_tests(markers=markers, run=run)
    if rc != 0 or counts["failures"] or counts["errors"]:
        raise CertifyError(f"tests failed (exit {rc}): {counts['failures']} failures, {counts['errors']} errors "
                           f"of {counts['tests']}")
    if skipped:
        raise CertifyError(f"{len(skipped)} tests skipped, which a certificate does not allow: {', '.join(skipped)}")
    path = certificate(site.require("PDN_DATA"), git_hash, multinode=nodes > 1, gpu=gpu)
    path.parent.mkdir(parents=True, exist_ok=True)
    write_json(path, {"git_hash": git_hash.removesuffix("-deployed"), "time": time.strftime("%Y-%m-%dT%H:%M:%S"),
                      "site": site.name, "host": provenance.host(), "nodes": nodes, "hosts": hosts,
                      "markers": markers, "tests": counts,
                      "tests_wall_s": wall, "suite_sha256": spec.sha256(suite_path),
                      "environment": environment(site, run), "codes": codes(site, gpu)})
    return path
