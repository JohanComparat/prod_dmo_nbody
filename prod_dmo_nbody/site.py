"""Site profiles: every path, account and machine setting of the pipeline, from ``PDN_*`` environment variables.

A site is one of ``laptop``, ``kraken-cpu``, ``kraken-gpu``, ``dahu`` or ``generic``.
It is read from ``PDN_SITE`` or, when unset, detected from the host name (:func:`detect`).
Each variable takes, in order: the value in the environment, then the default of the site in
:data:`VARIABLES`, which may refer to ``{HOME}``, ``{USER}`` and to variables listed before it.
A variable without a value on a site where it is required stops :func:`resolve` with a message naming it.

The account settings (``PDN_PROJECT``, ``PDN_SSH_HOST``) have no default anywhere; they go into the
git-ignored ``sites/site.local.sh``, which ``jobs/_env.sh`` sources, or into the environment.
"""

import os
import shlex
from dataclasses import dataclass, field
from pathlib import Path

SITES = ("laptop", "kraken-cpu", "kraken-gpu", "dahu", "generic")
KRAKEN = ("kraken-cpu", "kraken-gpu")
OAR_SITES = (*KRAKEN, "dahu")


class SiteError(RuntimeError):
    """A required ``PDN_*`` variable has no value, or a value is malformed."""


@dataclass(frozen=True)
class Var:
    """One ``PDN_*`` variable: its meaning, its default per site and the sites that require it."""

    name: str
    help: str
    defaults: dict = field(default_factory=dict)
    required: tuple = ()
    kind: str = "str"  # str, path, int, float


# /hoyt, the fast scratch of Kraken (BeeGFS, purged after 60 days), since 2026-12-04: /bettik failed for minutes at a
# time (R22) and wrote at 11.5 MiB/s against 1745 MiB/s; the products and ledger are mirrored to /bettik
_HOYT = "/hoyt/PROJECTS/{PDN_PROJECT}/{USER}/prod_dmo_nbody"
_LAPTOPS = ("laptop", "generic")
# /silenus, the fast scratch of dahu (BeeGFS), which does not see /hoyt; /bettik was 95 per cent full on 2026-12-20
_SILENUS = "/silenus/PROJECTS/{PDN_PROJECT}/{USER}/prod_dmo_nbody"

VARIABLES = (
    Var("PDN_PROJECT", "OAR project charged for the jobs (`oarsub --project`); no default", {}, OAR_SITES),
    Var("PDN_DATA", "persistent outputs: products, ledger, catalogues, releases",
        {"laptop": "{HOME}/data/prod_dmo_nbody", "kraken-cpu": _HOYT, "kraken-gpu": _HOYT, "dahu": _SILENUS},
        SITES, "path"),
    Var("PDN_SCRATCH", "transient snapshots, deleted once analysed (node-local disk on Kraken)",
        {"laptop": "{PDN_DATA}/scratch", "generic": "{PDN_DATA}/scratch",
         "kraken-cpu": "/var/tmp/{USER}/pdn", "kraken-gpu": "/var/tmp/{USER}/pdn", "dahu": "/var/tmp/{USER}/pdn"},
        SITES, "path"),
    Var("PDN_RESTART", "GADGET-4 and PKDGRAV3 restart files, which must outlive a job",
        dict.fromkeys(SITES, "{PDN_DATA}/restart"), SITES, "path"),
    Var("PDN_CODES", "checkouts and builds of GADGET-4, Rockstar, consistent-trees and PKDGRAV3",
        dict.fromkeys(SITES, "{HOME}/software/nbody_codes"), SITES, "path"),
    Var("PDN_CONDA", "conda installation used by the job scripts",
        {"laptop": "{HOME}/software/miniforge3", "kraken-cpu": "{HOME}/miniforge3",
         "kraken-gpu": "{HOME}/miniforge3", "dahu": "{HOME}/miniforge3"}, SITES, "path"),
    Var("PDN_ENV", "conda environment name",
        {"laptop": "dev", "kraken-cpu": "dev-full", "kraken-gpu": "dev-full", "dahu": "dev-full"}, SITES),
    Var("PDN_SCHEDULER", "batch scheduler: local, oar or slurm",
        {"laptop": "local", "generic": "local", "kraken-cpu": "oar", "kraken-gpu": "oar", "dahu": "oar"}, SITES),
    Var("PDN_CORES_PER_NODE", "cores of one node (laptop: the cores this process may use)",
        {"laptop": "auto", "generic": "auto", "kraken-cpu": "192", "kraken-gpu": "auto", "dahu": "48"}, SITES, "int"),
    Var("PDN_MEM_PER_NODE_GB", "memory of one node usable by a run, in GB (laptop: 80% of the total)",
        {"laptop": "auto", "generic": "auto", "kraken-cpu": "672", "kraken-gpu": "auto", "dahu": "224"}, SITES,
        "float"),
    Var("PDN_NODES_PER_SUITE_NODE",
        "nodes of a job for each node a run has in the suite (a Kraken CPU node of 192 cores)",
        {**dict.fromkeys(SITES, "1"), "dahu": "4"}, SITES, "int"),
    Var("PDN_CPU_CONSTRAINT", "OAR property selecting the CPU nodes the codes were built for (-march=native)",
        {"kraken-cpu": "cpumodel='AMD EPYC 9654'", "dahu": "cpumodel='Gold 5318Y'"}),
    Var("PDN_GPU_CONSTRAINT", "OAR property selecting the GPU nodes", {"kraken-gpu": "gpumodel='H100'"}),
    Var("PDN_CUDA_ARCH", "CUDA architecture of the PKDGRAV3 build", {"laptop": "120", "kraken-gpu": "90"},
        (), "int"),
    Var("PDN_MAX_WALLTIME_H", "longest walltime of one job, in hours",
        {"kraken-cpu": "48", "kraken-gpu": "48", "dahu": "48"}, OAR_SITES, "float"),
    Var("PDN_MPIRUN", "MPI launcher", dict.fromkeys(SITES, "mpirun"), SITES),
    Var("PDN_MPI_AGENT", "program with which mpirun starts its daemons on the other nodes of a job",
        {"kraken-cpu": "oarsh", "kraken-gpu": "oarsh", "dahu": "oarsh"}),
    Var("PDN_SSH_HOST", "ssh alias of the cluster frontend, for deploy and fetch from a laptop; no default"),
)
"""Every variable, in resolution order."""

BY_NAME = {v.name: v for v in VARIABLES}


def detect(hostname=None):
    """Return the site of a host name: ``kraken-g*`` is kraken-gpu, ``kraken*`` kraken-cpu, ``dahu*`` dahu, anything
    else laptop."""
    host = hostname if hostname is not None else os.uname().nodename
    if host.startswith("kraken-g"):
        return "kraken-gpu"
    if host.startswith("kraken"):
        return "kraken-cpu"
    if host.startswith("dahu"):
        return "dahu"
    return "laptop"


def _auto(name):
    if name == "PDN_CORES_PER_NODE":
        cores = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else os.cpu_count()
        return str(cores)
    if name == "PDN_MEM_PER_NODE_GB":
        total = os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES")
        return f"{0.8 * total / 1e9:.1f}"
    raise SiteError(f"{name} has no automatic value")


@dataclass(frozen=True)
class Site:
    """A resolved site: its name and the value of every variable (None when unset and not required)."""

    name: str
    values: dict
    missing: tuple = ()

    def get(self, name):
        """Return the typed value of variable `name` (Path, int, float or str), or None if unset."""
        raw = self.values.get(name)
        if raw is None:
            return None
        kind = BY_NAME[name].kind
        try:
            return {"path": Path, "int": int, "float": float}.get(kind, str)(raw)
        except ValueError as err:
            raise SiteError(f"{name}={raw!r} is not a valid {kind}") from err

    def require(self, *names):
        """Return the typed values of `names`; raise SiteError naming every one that is unset."""
        unset = [n for n in names if self.values.get(n) is None]
        if unset:
            raise SiteError(_missing_message(self.name, unset))
        return tuple(self.get(n) for n in names) if len(names) > 1 else self.get(names[0])

    def shell(self):
        """Return ``export`` lines for every set variable, for ``eval`` in a job script."""
        return "\n".join(f"export {k}={shlex.quote(v)}" for k, v in self.values.items() if v is not None)


def run_nodes(site, run):
    """Return the nodes of a job of `run` on `site`: the run's nodes in the suite times ``PDN_NODES_PER_SUITE_NODE``.

    The suite sizes a run in Kraken CPU nodes of 192 cores and 672 GB; dahu gives four nodes of 48 cores for each.
    """
    return int(run["nodes"]) * (site.get("PDN_NODES_PER_SUITE_NODE") or 1)


def _missing_message(site, names):
    return (f"site {site}: {', '.join(names)} not set.  Export it, or copy sites/site.local.sh.example to "
            f"sites/site.local.sh and set it there (see docs/sites.md).")


def resolve(env=None, hostname=None, strict=True):
    """Return the :class:`Site` of this process.

    Parameters
    ----------
    env : mapping, optional
        The environment to read; ``os.environ`` by default.
    hostname : str, optional
        Host name used to detect the site when ``PDN_SITE`` is unset.
    strict : bool
        Raise :class:`SiteError` if a variable required on the site has no value; with False, the missing
        names are listed in :attr:`Site.missing` instead.
    """
    env = os.environ if env is None else env
    name = env.get("PDN_SITE") or detect(hostname)
    if name not in SITES:
        raise SiteError(f"PDN_SITE={name!r} is not one of {', '.join(SITES)}")
    ctx = {"HOME": env.get("HOME", str(Path.home())), "USER": env.get("USER", "")}
    values, missing = {}, []
    for var in VARIABLES:
        raw = env.get(var.name) or None
        if raw is None and name in var.defaults:
            try:
                raw = var.defaults[name].format(**ctx)
            except KeyError:  # refers to a variable that is unset
                raw = None
            if raw == "auto":
                raw = _auto(var.name)
        if raw is not None and var.kind == "path":
            raw = os.path.expanduser(raw)
        values[var.name] = raw
        ctx[var.name] = raw if raw is not None else "{" + var.name + "}"
        if raw is None and name in var.required:
            missing.append(var.name)
    for k, v in values.items():  # a default that kept a placeholder of an unset variable
        if v is not None and "{" in v:
            values[k] = None
            if name in BY_NAME[k].required and k not in missing:
                missing.append(k)
    if strict and missing:
        raise SiteError(_missing_message(name, missing))
    return Site(name, values, tuple(missing))
