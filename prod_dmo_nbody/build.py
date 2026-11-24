"""Executables of the external codes: one GADGET-4 build per Config.sh, and the PKDGRAV3, Rockstar and
consistent-trees builds.

GADGET-4 fixes NGENIC, PMGRID and the light-cone options at compile time, so each Config.sh has its own
executable, in ``$PDN_CODES/builds/gadget4-<hash>/Gadget4`` with ``<hash>`` from
:func:`prod_dmo_nbody.config.gadget.config_hash`.
Runs that share a Config.sh share the build.
:func:`build_gadget` builds it with ``nbody/gadget4/build.sh`` unless it exists already.
"""

import subprocess
from pathlib import Path

from prod_dmo_nbody.config.gadget import config_hash
from prod_dmo_nbody.io.atomic import write_text
from prod_dmo_nbody.lock import RunLock
from prod_dmo_nbody.provenance import ROOT

NBODY = ROOT / "nbody"
"""The build scripts of the external codes."""


def gadget_dir(codes, config_text):
    """Return the build directory of a Config.sh: ``<codes>/builds/gadget4-<hash>``."""
    return Path(codes) / "builds" / f"gadget4-{config_hash(config_text)}"


def gadget_exe(codes, config_text):
    """Return the path of the GADGET-4 executable of a Config.sh (which may not be built yet)."""
    return gadget_dir(codes, config_text) / "Gadget4"


def rockstar_exe(codes):
    """Return the path of the rockstar-galaxies executable."""
    return Path(codes) / "rockstar-galaxies" / "rockstar-galaxies"


def pkdgrav_exe(codes):
    """Return the path of the PKDGRAV3 executable (one build serves every run: nothing is set per run)."""
    return Path(codes) / "pkdgrav3" / "build" / "pkdgrav3"


def ctrees_dir(codes):
    """Return the directory of consistent-trees, which holds ``do_merger_tree.pl`` and its executables."""
    return Path(codes) / "consistent-trees"


def require(path, script):
    """Return `path` if it exists; raise FileNotFoundError naming the build script otherwise."""
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"{path} is missing: build it with nbody/{script}")
    return path


BUILD_WAIT_S = 3600.0
"""Longest wait for another job's build of the same configuration."""


def build_gadget(codes, config_text, script=None, log=None):
    """Return the GADGET-4 executable of a Config.sh, building it first if it is missing.

    Parameters
    ----------
    codes : path-like
        ``$PDN_CODES``.
    config_text : str
        The text of Config.sh.
    script : path-like, optional
        The build script; ``nbody/gadget4/build.sh`` by default.
    log : path-like, optional
        The build log; ``<build dir>/build.log`` by default.
    """
    d = gadget_dir(codes, config_text)
    exe = d / "Gadget4"
    cfg = d / "Config.sh"
    if exe.exists() and cfg.exists() and cfg.read_text() == config_text:
        return exe
    d.mkdir(parents=True, exist_ok=True)
    # two jobs of the same configuration build one directory: the second waits for the first, then finds it built
    with RunLock(d / ".build.lock", wait_s=BUILD_WAIT_S, poll_s=2.0, wait_same_host=True):
        if exe.exists() and cfg.exists() and cfg.read_text() == config_text:
            return exe
        return _build(d, exe, cfg, config_text, script, log)


def _build(d, exe, cfg, config_text, script, log):
    write_text(cfg, config_text)
    log = Path(log) if log else d / "build.log"
    with open(log, "w") as fh:
        rc = subprocess.run(["bash", str(script or NBODY / "gadget4" / "build.sh"), str(d)], stdout=fh,
                            stderr=subprocess.STDOUT).returncode
    if rc or not exe.exists():
        tail = "".join(log.read_text(errors="replace").splitlines(keepends=True)[-15:])
        raise RuntimeError(f"the GADGET-4 build in {d} failed (exit {rc}); last lines of {log}:\n{tail}")
    return exe
