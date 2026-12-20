"""The command line, ``prod-dmo-nbody``.

    prod-dmo-nbody site [--shell]          the resolved site profile (or export lines for a job script)
    prod-dmo-nbody suite generate          write suite/suite.yaml from the code
    prod-dmo-nbody suite check             compare suite/suite.yaml with what the code builds
    prod-dmo-nbody suite show [--stage S]  the runs of the suite, in submission order
    prod-dmo-nbody suite tests --path P    write the suite of the laptop test runs (100 Mpc/h boxes)
    prod-dmo-nbody setup RUN               P_lin, config/ and the GADGET-4 build of a run
    prod-dmo-nbody run RUN --stage S       run a stage (setup, nbody, finalise or all) under the run's lock
    prod-dmo-nbody status [--all]          what is done and what remains, from the ledger
    prod-dmo-nbody next [--stage S]        the runs ready for a job, in the suite's order
    prod-dmo-nbody submit RUN              queue the jobs of a run with the site's scheduler (OAR on Kraken)
    prod-dmo-nbody certify [--submit]      the tests of tiers 0-2 and the certificate of the code (in a job)
    prod-dmo-nbody release build VERSION   gather the products of the finished runs for emulator training
    prod-dmo-nbody release list            the releases built
    prod-dmo-nbody ledger RUN              the ledger records of a run
    prod-dmo-nbody accretion RUN           add the accretion groups to a finished run that kept its catalogues
    prod-dmo-nbody version
"""

import argparse
import json
import shlex
import sys
import time

from prod_dmo_nbody import __version__, site
from prod_dmo_nbody.io.atomic import write_json, write_text
from prod_dmo_nbody.lock import LockHeld
from prod_dmo_nbody.suite import spec


def _site(args):
    s = site.resolve(strict=args.shell)
    if args.shell:
        print(s.shell())
        return 0
    print(f"site: {s.name}")
    for var in site.VARIABLES:
        val = s.values.get(var.name)
        mark = "MISSING (required)" if var.name in s.missing else ("-" if val is None else val)
        print(f"  {var.name:<20} {mark}")
    return 1 if s.missing else 0


def _suite(args):
    if args.action == "generate":
        digest = spec.write(args.path)
        print(f"wrote {args.path}  sha256 {digest}")
        return 0
    if args.action == "tests":
        write_text(args.path, spec.dumps(spec.test_suite(spec.load(spec.DEFAULT_PATH), every=args.every,
                                                         nodes=args.nodes, pkdgrav=args.pkdgrav)))
        print(f"wrote {args.path}  sha256 {spec.sha256(args.path)}")
        return 0
    if args.action == "check":
        diffs = spec.check(args.path)
        if diffs:
            print(f"{args.path} differs from the code in: {', '.join(diffs)}", file=sys.stderr)
            print("If the change is intended, run `prod-dmo-nbody suite generate` and record it in PLAN.md.",
                  file=sys.stderr)
            return 1
        print(f"{args.path} agrees with the code (sha256 {spec.sha256(args.path)})")
        return 0
    s = spec.load(args.path)
    print(f"{'priority':>8}  {'run':<24} {'stage':<10} {'nodes':>5} {'core-h':>10} {'H100-h':>7}")
    for r in s["runs"]:
        if args.stage and r["stage"] != args.stage:
            continue
        p = r["predicted"]
        print(f"{r['priority']:>8}  {r['id']:<24} {r['stage']:<10} {r['nodes']:>5} "
              f"{p['core_hours']:>10.3g} {p['h100_hours']:>7.0f}")
    t = s["totals"]["all"]
    print(f"{t['runs']} runs, {t['core_hours']:.3g} core-h, {t['h100_hours']:.0f} H100-h predicted")
    return 0


def _context(args):
    from prod_dmo_nbody.stages.context import Context

    return Context.load(args.run, suite_path=args.suite)


def _setup(args):
    from prod_dmo_nbody.stages import setup

    rec = setup.run(_context(args), build=not args.no_build, force=args.force)
    print(f"{args.run}: setup {rec['state']}")
    return 0 if rec["state"] == "done" else 1


def _codes(args, ctx):
    from prod_dmo_nbody import build, codes, nodes

    def rockstar():
        return tuple(shlex.split(args.rockstar_cmd)) if args.rockstar_cmd else (
            str(build.require(build.rockstar_exe(ctx.site.require("PDN_CODES")), "rockstar/build.sh")),)

    if ctx.run["code"] == "pkdgrav3":  # one process on one GPU node, its cores as threads
        pkd = tuple(shlex.split(args.pkdgrav_cmd)) if getattr(args, "pkdgrav_cmd", None) else (
            str(build.require(build.pkdgrav_exe(ctx.site.require("PDN_CODES")), "pkdgrav3/build.sh")), "-sz",
            str(ctx.resources.cores_per_node))
        return codes.Codes(gadget=(), rockstar=rockstar(), pkdgrav=pkd)
    launcher = nodes.launcher(ctx)  # None on one node; on several, the hostfile is written
    if args.gadget_cmd:
        gadget = tuple(shlex.split(args.gadget_cmd))
    else:
        config_sh = (ctx.layout.config / "Config.sh").read_text()
        exe = build.require(build.gadget_exe(ctx.site.require("PDN_CODES"), config_sh),
                            "gadget4/build.sh (prod-dmo-nbody setup)")
        if launcher is None:
            gadget = codes.mpi_prefix(ctx.site.require("PDN_MPIRUN"), ctx.resources.ranks, exe,
                                      shlex.split(args.mpi_extra))
        else:
            gadget = tuple(launcher.command([*shlex.split(args.mpi_extra), exe], ctx.resources.cores_per_node,
                                            bind=True))
    return codes.Codes(gadget=gadget, rockstar=rockstar(), nodes=launcher)


def _run(args):
    from prod_dmo_nbody.stages import STAGES, run_stages
    from prod_dmo_nbody.stages.nbody import Pace

    ctx = _context(args)
    stages = STAGES if args.stage == "all" else (args.stage,)
    deadline = args.deadline or (time.time() + 3600.0 * args.walltime_h if args.walltime_h else None)
    # found when nbody starts, from the Config.sh that setup writes
    codes = (lambda: _codes(args, ctx)) if "nbody" in stages and ctx.ledger.state(ctx.id, "nbody") != "done" else None
    pace = Pace(**{k: getattr(args, k) for k in ("reserve_s", "min_part_s", "post_margin_s", "poll_s")
                   if getattr(args, k) is not None})
    keep = range(ctx.n_outputs) if args.keep_outputs == "all" else \
        [int(k) for k in args.keep_outputs.split(",") if k.strip()]
    out = run_stages(ctx, stages, codes=codes, deadline=deadline, chunk=args.chunk, pace=pace,
                     build=not args.no_build, keep=keep)
    for stage, rec in out.items():
        err = rec["info"].get("error")
        print(f"{args.run}: {stage} {rec['state']}" + (f" ({err})" if err else ""))
    return 1 if any(r["state"] in ("failed", "failed-gate") for r in out.values()) else 0


def _status(args):
    from prod_dmo_nbody import status
    from prod_dmo_nbody.ledger import Ledger

    suite = spec.load(args.suite)
    rows = status.table(suite, Ledger(site.resolve().require("PDN_DATA") / "ledger"))
    summ = status.summary(rows)
    if args.json:
        write_json(args.json, {"time": time.strftime("%Y-%m-%dT%H:%M:%S"), "summary": summ, "runs": rows})
    print(status.format_table(rows, only_active=not args.all))
    for s, v in summ.items():
        if v["runs"]:
            print(f"{s:<10} {v['done']}/{v['runs']} runs done, {v['outputs_done']}/{v['outputs']} outputs, "
                  f"{v['core_hours_done']:.3g} of {v['core_hours']:.3g} core-h predicted done")
    return 0


def _next(args):
    from prod_dmo_nbody import status
    from prod_dmo_nbody.ledger import Ledger

    suite = spec.load(args.suite)
    rows = status.table(suite, Ledger(site.resolve().require("PDN_DATA") / "ledger"))
    for rid in status.next_runs(rows, args.stage)[: args.n]:
        print(rid)
    return 0


def _submit(args):
    from prod_dmo_nbody import sched
    from prod_dmo_nbody.submit import SubmitError, submit

    s = site.resolve()
    scheduler = sched.get(s.get("PDN_SCHEDULER"), s, gpu=s.name == "kraken-gpu")
    try:
        out = submit(args.run, site=s, scheduler=scheduler, suite_path=args.suite, walltime_h=args.walltime_h,
                     parts=args.parts, cores=args.cores, next_part=args.next, extra=shlex.split(args.run_options),
                     dry=args.print)
    except SubmitError as err:
        print(err, file=sys.stderr)
        return 1
    for item in out:
        print(shlex.join(item) if args.print else f"{item.name}: job {item.id} {item.state}")
    return 0


def _certify(args):
    from prod_dmo_nbody import provenance, sched
    from prod_dmo_nbody.certify import CertifyError, certify

    s = site.resolve()
    if args.submit:
        scheduler = sched.get(s.get("PDN_SCHEDULER"), s, gpu=s.name == "kraken-gpu")
        log = s.require("PDN_DATA") / "logs" / "pdn_certify"
        log.parent.mkdir(parents=True, exist_ok=True)
        job = scheduler.submit(provenance.ROOT / "jobs" / "certify.sh", ["--nodes", str(args.nodes)],
                               name="pdn_certify", nodes=args.nodes, walltime_h=args.walltime_h, log=log,
                               after=args.after, cores=args.cores)
        print(f"pdn_certify: job {job.id} {job.state}")
        return 0
    try:
        path = certify(s, nodes=args.nodes)
    except CertifyError as err:
        print(f"not certified: {err}", file=sys.stderr)
        return 1
    print(f"certified: {path}")
    return 0


def _release(args):
    from prod_dmo_nbody import load, release

    data = site.resolve().require("PDN_DATA")
    if args.action == "list":
        for v in load.releases(data):
            m = load.manifest(v, data)
            print(f"{v}  {len(m['runs'])} runs  built {m['built']}  ({m['code_version']})")
        return 0
    if not args.version:
        print("release build: give the version, for example v0.1", file=sys.stderr)
        return 2
    try:
        dest = release.build(args.version, data, suite_path=args.suite, stage=args.stage)
    except release.ReleaseError as err:
        print(f"release not built: {err}", file=sys.stderr)
        return 1
    m = load.manifest(dest)
    print(f"{dest}: {len(m['runs'])} runs, {len(m['inputs'])} product files, {len(m['files'])} files")
    return 0


def _ledger(args):
    from prod_dmo_nbody.ledger import Ledger

    items = Ledger(site.resolve().require("PDN_DATA") / "ledger").items(args.run)
    if not items:
        print(f"{args.run}: no record")
        return 1
    for item, rec in items.items():
        print(f"{item:<12} {rec['state']:<12} {rec.get('end') or rec.get('start')}  "
              f"{json.dumps({k: v for k, v in rec['info'].items() if k in ('error', 'wall_s', 'a', 'n_done')})}")
    return 0


def _accretion(args):
    from collections import Counter

    from prod_dmo_nbody.analysis import accretion
    from prod_dmo_nbody.stages.context import Context

    ctx = Context.load(args.run, suite_path=args.suite, resources=False)  # the catalogues, not the N-body's nodes
    try:
        out = accretion.backfill(ctx, force=args.force, dry_run=args.dry_run)
    except RuntimeError as err:
        print(f"accretion groups not added: {err}", file=sys.stderr)
        return 1
    counts = Counter(out.values())
    print(f"{ctx.id}{' (nothing written)' if args.dry_run else ''}: "
          + ", ".join(f"{n} {status}" for status, n in sorted(counts.items())))
    return 0


def parser():
    """Return the argument parser of ``prod-dmo-nbody``."""
    p = argparse.ArgumentParser(prog="prod-dmo-nbody", description=__doc__.splitlines()[0])
    sub = p.add_subparsers(dest="command", required=True)

    ps = sub.add_parser("site", help="print the resolved site profile")
    ps.add_argument("--shell", action="store_true", help="print export lines; fail if a required variable is unset")
    ps.set_defaults(func=_site)

    pu = sub.add_parser("suite", help="generate, check or show the suite specification")
    pu.add_argument("action", choices=("generate", "check", "show", "tests"))
    pu.add_argument("--path", default=spec.DEFAULT_PATH, help="the specification file (default: suite/suite.yaml)")
    pu.add_argument("--stage", choices=spec.STAGES, help="show: only the runs of this stage")
    pu.add_argument("--every", type=int, default=1, help="tests: keep every n-th output of the suite")
    pu.add_argument("--nodes", type=int, default=1, help="tests: nodes of each run (default 1)")
    pu.add_argument("--pkdgrav", action="store_true", help="tests: add the PKDGRAV3 twin of each box at 0 eV")
    pu.set_defaults(func=_suite)

    def run_arg(q):
        q.add_argument("run", help="a run of the suite, for example c00_L2896_N0420")
        q.add_argument("--suite", default=spec.DEFAULT_PATH, help="the suite specification (default: suite/suite.yaml)")

    pset = sub.add_parser("setup", help="write P_lin and config/ of a run, and build its GADGET-4")
    run_arg(pset)
    pset.add_argument("--no-build", action="store_true", help="do not build or check the executables")
    pset.add_argument("--force", action="store_true", help="redo a setup recorded done")
    pset.set_defaults(func=_setup)

    pr = sub.add_parser("run", help="run stages of a run under its lock")
    run_arg(pr)
    pr.add_argument("--stage", required=True, choices=("setup", "nbody", "finalise", "all"))
    pr.add_argument("--walltime-h", type=float, help="the job's walltime, in hours: the deadline of the stages")
    pr.add_argument("--deadline", type=float, help="the end of the job, in Unix time (instead of --walltime-h)")
    pr.add_argument("--chunk", type=int, help="outputs per part of GADGET-4 or PKDGRAV3 (default 10)")
    pr.add_argument("--no-build", action="store_true", help="setup: do not build or check the executables")
    pr.add_argument("--keep-outputs", default="", help="nbody: outputs whose snapshots are kept, '0,5' or 'all'")
    pr.add_argument("--gadget-cmd", help="the GADGET-4 command prefix instead of mpirun and the build (tests)")
    pr.add_argument("--rockstar-cmd", help="the Rockstar command instead of the build (tests)")
    pr.add_argument("--pkdgrav-cmd", help="the PKDGRAV3 command prefix instead of the build and its threads (tests)")
    pr.add_argument("--mpi-extra", default="", help="options of mpirun, for example '--bind-to none'")
    for name in ("reserve-s", "min-part-s", "post-margin-s", "poll-s"):
        pr.add_argument(f"--{name}", type=float, help=argparse.SUPPRESS)
    pr.set_defaults(func=_run)

    pst = sub.add_parser("status", help="what is done and what remains")
    pst.add_argument("--suite", default=spec.DEFAULT_PATH)
    pst.add_argument("--all", action="store_true", help="list the runs not started too")
    pst.add_argument("--json", help="also write the status to this JSON file")
    pst.set_defaults(func=_status)

    pn = sub.add_parser("next", help="the runs ready for a job")
    pn.add_argument("--suite", default=spec.DEFAULT_PATH)
    pn.add_argument("--stage", choices=spec.STAGES)
    pn.add_argument("-n", type=int, default=10, help="how many (default 10)")
    pn.set_defaults(func=_next)

    psb = sub.add_parser("submit", help="queue the jobs of a run with the site's scheduler")
    run_arg(psb)
    psb.add_argument("--walltime-h", type=float, help="walltime of each part, in hours (default PDN_MAX_WALLTIME_H)")
    psb.add_argument("--parts", type=int, default=1, help="parts queued one after the other (1 or 2)")
    psb.add_argument("--cores", type=int, help="part of one node, for the test runs")
    psb.add_argument("--next", action="store_true", help="queue one part after the run's running job")
    psb.add_argument("--run-options", default="", help="further options of `run`, for example '--chunk 2'")
    psb.add_argument("--print", action="store_true", help="print the commands instead of submitting (OAR)")
    psb.set_defaults(func=_submit)

    pc = sub.add_parser("certify", help="run the tests of tiers 0-2 and write the certificate of the code")
    pc.add_argument("--submit", action="store_true", help="queue the certification job instead (frontend)")
    pc.add_argument("--cores", type=int, default=16, help="--submit: cores of the job on each node (default 16)")
    pc.add_argument("--nodes", type=int, default=1, help="nodes of the job; above 1, the multi-node certificate")
    pc.add_argument("--walltime-h", type=float, default=1.0, help="--submit: walltime in hours (default 1)")
    pc.add_argument("--after", help="--submit: the id of a job the certification job starts after")
    pc.set_defaults(func=_certify)

    prl = sub.add_parser("release", help="build or list the releases for emulator training")
    prl.add_argument("action", choices=("build", "list"))
    prl.add_argument("version", nargs="?", help="build: the version, v<MAJOR>.<MINOR>")
    prl.add_argument("--suite", default=spec.DEFAULT_PATH)
    prl.add_argument("--stage", choices=spec.STAGES, help="build: only the runs of this stage")
    prl.set_defaults(func=_release)

    pl = sub.add_parser("ledger", help="the ledger records of a run")
    pl.add_argument("run")
    pl.set_defaults(func=_ledger)

    pa = sub.add_parser("accretion", help="add the accretion groups to the product files of a finished run that "
                                          "kept its catalogues")
    pa.add_argument("run")
    pa.add_argument("--suite", default=spec.DEFAULT_PATH)
    pa.add_argument("--dry-run", action="store_true", help="say what would change and write nothing")
    pa.add_argument("--force", action="store_true", help="replace accretion groups that differ from those of the "
                                                         "catalogues")
    pa.set_defaults(func=_accretion)

    pv = sub.add_parser("version", help="print the version")
    pv.set_defaults(func=lambda args: print(__version__) or 0)
    return p


def main(argv=None):
    """Run the command line; return the exit status."""
    args = parser().parse_args(argv)
    try:
        return args.func(args)
    except (site.SiteError, ValueError, KeyError, LockHeld) as err:
        print(f"prod-dmo-nbody: {err}", file=sys.stderr)
        return 2
    except (RuntimeError, FileNotFoundError) as err:
        print(f"prod-dmo-nbody: {err}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
