"""The finalise stage: check that every output is done, keep the last catalogue and the mass shells, clean up.

1. Refuse a run whose nbody stage is not done or whose outputs are not all done, naming those missing.
2. A run that keeps its catalogues gzips the last ``out_<k>.list`` into ``catalogues/``, then builds its merger
   trees with consistent-trees (:func:`merger_trees`): ``catalogues/trees/`` and ``catalogues/hlists/``, gzipped.
3. The light-cone mass shells (``mapsdir_NNN`` under GADGET-4's ``OutputDir``) move to ``lightcone/``; the HEALPix
   maps of PKDGRAV3 (``maps/snap.<step>.hpb.<thread>``) to ``lightcone/healpix/``.
4. The restart files (PKDGRAV3's checkpoints), Rockstar's working files, the ``snapdir_NNN`` links and the scratch
   directory are deleted; the code's diagnostics (GADGET-4's ``cpu.txt``, ``info.txt``, ``powerspecs/``, its
   parameter file; PKDGRAV3's ``run.par``, ``restart.py`` and own log) move to ``logs/gadget/`` or
   ``logs/pkdgrav3/`` and ``OutputDir`` goes.
5. ``manifest.json`` lists the size and sha256 of every file kept (products, catalogues, light-cone).

A failure after the checks of step 1 is recorded ``failed`` with its error, and the next job retries the stage.
"""

import gzip
import shutil
import time

from prod_dmo_nbody import build, timing
from prod_dmo_nbody.config import ctrees as ctrees_cfg
from prod_dmo_nbody.io import rockstar
from prod_dmo_nbody.io.atomic import write_json, write_text
from prod_dmo_nbody.stages.nbody import STAGE as NBODY
from prod_dmo_nbody.stages.nbody import gzip_into, sha256

STAGE = "finalise"


def missing_outputs(ctx):
    """Return the outputs of the run not recorded done."""
    return sorted(set(range(ctx.n_outputs)) - set(ctx.ledger.outputs(ctx.id, "done")))


def manifest(ctx):
    """Return {relative path: {bytes, sha256}} of every file kept by the run."""
    lay = ctx.layout
    out = {}
    for d in (lay.products, lay.catalogues, lay.lightcone):
        if not d.is_dir():
            continue
        for p in sorted(d.rglob("*")):
            if p.is_file() and not p.name.startswith("."):
                out[str(p.relative_to(lay.run))] = {"bytes": p.stat().st_size, "sha256": sha256(p)}
    return out


def merger_trees(ctx, ctrees):
    """Build the merger trees of the kept catalogues with consistent-trees in `ctrees`; return what was done.

    The catalogues are unpacked into ``$PDN_RESTART/<run>/ctrees``, ``do_merger_tree.pl`` and
    ``halo_trees_to_catalog.pl`` run there (:mod:`prod_dmo_nbody.config.ctrees`), and the trees and hlists are
    gzipped into ``catalogues/``.  The trees start at the last output whose Rockstar ran unlinked
    (``rockstar_linked`` False in its ledger record): the output before it has no descendants, and
    consistent-trees stops there on too few haloes (c00 L1334_N0315, output 39, 2026-12-04).
    With fewer than two catalogues of at least
    :data:`~prod_dmo_nbody.config.ctrees.MIN_BYTES`, there is no tree to build.  Raise RuntimeError if
    consistent-trees fails.
    """
    lay = ctx.layout
    work = lay.output / "ctrees"
    shutil.rmtree(work, ignore_errors=True)
    for d in ("outputs", "trees", "hlists"):
        (work / d).mkdir(parents=True)
    first = max((k for k, rec in ctx.ledger.outputs(ctx.id, "done").items()
                 if rec["info"].get("rockstar_linked") is False), default=0)
    cats = []
    for gz in lay.catalogues.glob("out_*.list.gz"):
        if int(gz.name[4:-8]) < first:
            continue
        plain = work / gz.name[:-3]
        with gzip.open(gz, "rb") as src, open(plain, "wb") as dst:
            shutil.copyfileobj(src, dst)
        cats.append((int(plain.name[4:-5]), rockstar.scale_factor(plain), plain.stat().st_size))
    lines = ctrees_cfg.scales(cats)
    if len(lines) < 2:
        shutil.rmtree(work)
        return {"trees": f"none: {len(lines)} catalogue(s) of at least {ctrees_cfg.MIN_BYTES} bytes"}
    write_text(work / "outputs" / "scales.txt", "".join(lines))
    used = {int(line.split()[0]) for line in lines}
    cfg = work / "outputs" / "merger_tree.cfg"
    write_text(cfg, ctrees_cfg.merger_tree_cfg(
        omega_m=ctx.cosmo["omega_m"], h=ctx.cosmo["h"], box=ctx.box, particle_mass=ctx.particle_mass,
        inbase=str(work), outbase=str(work), n_scales=len(lines),
        total_bytes=sum(size for k, _, size in cats if k in used)))
    t0 = time.time()
    for script in ("do_merger_tree.pl", "halo_trees_to_catalog.pl"):
        log = lay.logs / f"ctrees_{script[:-3]}.log"
        rep = timing.timed(["perl", script, cfg], ctrees, log)
        if rep["returncode"]:
            raise RuntimeError(f"consistent-trees failed in {script} (exit {rep['returncode']}); see {log}")
    out = {"ctrees_wall_s": time.time() - t0, "tree_scales": len(lines), "tree_first_output": min(used)}
    for d in ("trees", "hlists"):
        files = sorted(p for p in (work / d).iterdir() if p.is_file())
        for f in files:
            gzip_into(f, lay.catalogues / d)
        out[d] = len(files)
    shutil.rmtree(work)
    return out


def run(ctx, force=False, ctrees=None):
    """Run the finalise stage of a run; return its ledger record.  Raise RuntimeError if the run is not complete.

    `ctrees` is the directory of consistent-trees, ``$PDN_CODES/consistent-trees`` by default; only the runs that
    keep their catalogues need it.
    """
    if not force and ctx.ledger.state(ctx.id, STAGE) == "done":
        return ctx.ledger.get(ctx.id, STAGE)
    if ctx.ledger.state(ctx.id, NBODY) != "done":
        raise RuntimeError(f"run {ctx.id}: the nbody stage is {ctx.ledger.state(ctx.id, NBODY)}, not done")
    missing = missing_outputs(ctx)
    if missing:
        raise RuntimeError(f"run {ctx.id}: outputs {missing} are not done")
    if ctx.keep_catalogues and ctrees is None:
        ctrees = build.require(build.ctrees_dir(ctx.site.require("PDN_CODES")) / "gravitational_consistency",
                               "consistent_trees/build.sh").parent
    ctx.ledger.start(ctx.id, STAGE)
    try:
        return _run(ctx, ctrees)
    except Exception as err:
        return ctx.ledger.finish(ctx.id, STAGE, "failed", error=f"{type(err).__name__}: {err}")


def _run(ctx, ctrees):
    t0 = time.time()
    lay = ctx.layout
    trees = {}
    if ctx.keep_catalogues:
        gzip_into(lay.rockstar / f"out_{ctx.n_outputs - 1}.list", lay.catalogues)
        trees = merger_trees(ctx, ctrees)
    shells = sorted(lay.output.glob("mapsdir_[0-9][0-9][0-9]"))
    for d in shells:
        dest = lay.lightcone / d.name
        if dest.exists():
            shutil.rmtree(dest)
        lay.lightcone.mkdir(parents=True, exist_ok=True)
        shutil.move(str(d), str(dest))
    maps = lay.output / "maps"  # PKDGRAV3: one HEALPix map per step, a file per thread
    if maps.is_dir():
        steps = sorted({p.name.split(".hpb")[0] for p in maps.glob("snap.*.hpb.*")})
        shells = steps
        dest = lay.lightcone / "healpix"
        dest.mkdir(parents=True, exist_ok=True)
        for f in sorted(maps.glob("snap.*.hpb.*")):
            shutil.move(str(f), str(dest / f.name))
        shutil.rmtree(maps)
    for d in lay.output.glob("snapdir_[0-9][0-9][0-9]"):
        if d.is_symlink():
            d.unlink()
        elif d.is_dir() and not any(d.iterdir()):
            d.rmdir()
    for d in (lay.output / "restartfiles", lay.output / "chk", lay.rockstar, lay.scratch):
        shutil.rmtree(d, ignore_errors=True)
    for name in ("stop", "STOP"):  # written in a part that reached its last output first
        (lay.output / name).unlink(missing_ok=True)
    diag = lay.logs / ("pkdgrav3" if ctx.run["code"] == "pkdgrav3" else "gadget")
    if lay.output.is_dir():  # the code's diagnostics (GADGET-4's cpu.txt, info.txt, powerspecs/, ...) join the logs
        for item in list(lay.output.iterdir()):
            dest = diag / item.name
            if dest.exists():
                shutil.rmtree(dest) if dest.is_dir() else dest.unlink()
            diag.mkdir(parents=True, exist_ok=True)
            shutil.move(str(item), str(dest))
        lay.output.rmdir()
    files = manifest(ctx)
    write_json(lay.run / "manifest.json", {"run": ctx.id, "suite_sha256": ctx.suite_sha256, "files": files})
    return ctx.ledger.finish(ctx.id, STAGE, "done", wall_s=time.time() - t0, n_files=len(files),
                             bytes_kept=sum(f["bytes"] for f in files.values()), n_shells=len(shells), **trees)
