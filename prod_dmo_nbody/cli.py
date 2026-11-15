"""The command line, ``prod-dmo-nbody``.

    prod-dmo-nbody site [--shell]          the resolved site profile (or export lines for a job script)
    prod-dmo-nbody suite generate          write suite/suite.yaml from the code
    prod-dmo-nbody suite check             compare suite/suite.yaml with what the code builds
    prod-dmo-nbody suite show [--stage S]  the runs of the suite, in submission order
    prod-dmo-nbody version
"""

import argparse
import sys

from prod_dmo_nbody import __version__, site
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


def parser():
    """Return the argument parser of ``prod-dmo-nbody``."""
    p = argparse.ArgumentParser(prog="prod-dmo-nbody", description=__doc__.splitlines()[0])
    sub = p.add_subparsers(dest="command", required=True)

    ps = sub.add_parser("site", help="print the resolved site profile")
    ps.add_argument("--shell", action="store_true", help="print export lines; fail if a required variable is unset")
    ps.set_defaults(func=_site)

    pu = sub.add_parser("suite", help="generate, check or show the suite specification")
    pu.add_argument("action", choices=("generate", "check", "show"))
    pu.add_argument("--path", default=spec.DEFAULT_PATH, help="the specification file (default: suite/suite.yaml)")
    pu.add_argument("--stage", choices=spec.STAGES, help="show: only the runs of this stage")
    pu.set_defaults(func=_suite)

    pv = sub.add_parser("version", help="print the version")
    pv.set_defaults(func=lambda args: print(__version__) or 0)
    return p


def main(argv=None):
    """Run the command line; return the exit status."""
    args = parser().parse_args(argv)
    try:
        return args.func(args)
    except (site.SiteError, ValueError, KeyError) as err:
        print(f"prod-dmo-nbody: {err}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
