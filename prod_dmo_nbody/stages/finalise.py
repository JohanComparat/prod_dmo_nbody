"""The finalise stage: check that every output is done, keep the last catalogue and the mass shells, clean up.

1. Refuse a run whose nbody stage is not done or whose outputs are not all done, naming those missing.
2. A run that keeps its catalogues gzips the last ``out_<k>.list`` into ``catalogues/``.
3. The light-cone mass shells (``mapsdir_NNN`` under GADGET-4's ``OutputDir``) move to ``lightcone/``.
4. The restart files, Rockstar's working files, the ``snapdir_NNN`` links and the scratch directory are deleted;
   GADGET-4's diagnostics (``cpu.txt``, ``info.txt``, ``powerspecs/``, its parameter file) move to ``logs/gadget/``
   and ``OutputDir`` goes.
5. ``manifest.json`` lists the size and sha256 of every file kept (products, catalogues, light-cone).

Merger trees (consistent-trees) of the runs that keep their catalogues are added in a later version.
"""

import shutil
import time

from prod_dmo_nbody.io.atomic import write_json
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


def run(ctx, force=False):
    """Run the finalise stage of a run; return its ledger record.  Raise RuntimeError if the run is not complete."""
    if not force and ctx.ledger.state(ctx.id, STAGE) == "done":
        return ctx.ledger.get(ctx.id, STAGE)
    if ctx.ledger.state(ctx.id, NBODY) != "done":
        raise RuntimeError(f"run {ctx.id}: the nbody stage is {ctx.ledger.state(ctx.id, NBODY)}, not done")
    missing = missing_outputs(ctx)
    if missing:
        raise RuntimeError(f"run {ctx.id}: outputs {missing} are not done")
    ctx.ledger.start(ctx.id, STAGE)
    t0 = time.time()
    lay = ctx.layout
    if ctx.keep_catalogues:
        gzip_into(lay.rockstar / f"out_{ctx.n_outputs - 1}.list", lay.catalogues)
    shells = sorted(lay.output.glob("mapsdir_[0-9][0-9][0-9]"))
    for d in shells:
        dest = lay.lightcone / d.name
        if dest.exists():
            shutil.rmtree(dest)
        lay.lightcone.mkdir(parents=True, exist_ok=True)
        shutil.move(str(d), str(dest))
    for d in lay.output.glob("snapdir_[0-9][0-9][0-9]"):
        if d.is_symlink():
            d.unlink()
        elif d.is_dir() and not any(d.iterdir()):
            d.rmdir()
    for d in (lay.output / "restartfiles", lay.rockstar, lay.scratch):
        shutil.rmtree(d, ignore_errors=True)
    (lay.output / "stop").unlink(missing_ok=True)  # written in a part that reached TimeMax first
    diag = lay.logs / "gadget"
    if lay.output.is_dir():  # GADGET-4's diagnostics (cpu.txt, info.txt, powerspecs/, ...) join the logs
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
                             bytes_kept=sum(f["bytes"] for f in files.values()), n_shells=len(shells))
