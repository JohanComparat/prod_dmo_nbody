"""Check GADGET-4's N-GenIC with the odd-grid patch (``nbody/gadget4/ngenic_odd_n.patch``): initial conditions only.

    python tools/check_ngenic.py <out dir> [--ranks 1,2,4,8,16] [--box 400] [--compare-with <dir>]
    python tools/check_ngenic.py <out dir> --grids 187:480,315:1334 --ranks 32,192 [--compare-with <dir>]

Builds GADGET-4 with and without the patches of ``nbody/gadget4`` for each grid of the campaign, writes the initial
conditions at z = 49 (snapshot 0, written at TimeBegin; TimeMax 0.025, a few steps later), and measures them from
the particles: the displacement
psi of each particle from its lattice site, and delta_k = -i k . psi_k on the lattice of the run (Zel'dovich order,
exact on the lattice, no mesh, no aliasing).  It writes ``<out dir>/ngenic_campaign.json``:

* C1, the patch leaves an even grid unchanged: positions and velocities of the patched and unpatched builds equal
  to the bit, particle by particle;
* C2, an odd grid is deterministic: the same initial conditions on every number of ranks (largest difference in
  units of the spacing), with no NaN;
* C3, the phases are nested: the modes of an odd grid against those of the grid four times finer and of the even
  grid one below (median |ratio - 1| and |phase| at |n| <= N/4, n the integer wavevector);
* C4, the amplitudes are fixed: |delta_k|^2 / V over P_lin(k) grown to z = 49, mean and scatter over the modes
  N-GenIC sets (the sphere |n| < N/2; the modes at |n| = N // 2 exactly are left out by its float comparison and
  counted apart), over those of the plane n_z = 0 (where the reality condition takes the conjugate phases) and over
  those with a component at the middle index N // 2;
* the positions of the first 4 096 particles by ID (``<out dir>/<run>.npz``), to compare machines.

With ``--grids`` (CHK6) it builds only the patched GADGET-4 for each odd grid N in its box and for the even grid
N + 1 in the same box, writes the initial conditions of the odd grid on every number of ranks of ``--ranks`` and
those of the even grid on the largest, and records for each: NaN, the rms and largest displacement from the lattice
in units of the spacing, the rms over that of the even grid (1 within the cosmic variance of the extra modes), and
the largest difference between the numbers of ranks.
With ``--compare-with`` the first 4 096 particles of each run are compared with those of the same name in another
directory (another machine): IDs equal and the largest difference of the positions, in units of the spacing.
"""

import argparse
import hashlib
import json
import os
import shutil
import subprocess
from pathlib import Path

import numpy as np

from prod_dmo_nbody import cosmology, linear, provenance
from prod_dmo_nbody.config import gadget
from prod_dmo_nbody.io import snapshots
from prod_dmo_nbody.io.atomic import write_json, write_text
from prod_dmo_nbody.stages import setup
from prod_dmo_nbody.stages.context import Context
from prod_dmo_nbody.suite import spec

ROOT = Path(__file__).resolve().parents[1]
EVEN, ODD, FINE = 32, 33, 132


def build_variant(codes, config_text, d, patched):
    """Build GADGET-4 for `config_text` in `d`, with the patches of nbody/gadget4 or without any."""
    exe = d / "Gadget4"
    if exe.exists():
        return exe
    d.mkdir(parents=True, exist_ok=True)
    write_text(d / "Config.sh", config_text)
    env = dict(os.environ)
    script = ROOT / "nbody" / "gadget4" / "build.sh"
    if not patched:  # a copy of the build script beside no patch
        bare = d / "bare"
        bare.mkdir(exist_ok=True)
        shutil.copy(script, bare / "build.sh")
        shutil.copy(ROOT / "nbody" / "_activate.sh", d / "_activate.sh")
        script = bare / "build.sh"
    with open(d / "build.log", "w") as fh:
        rc = subprocess.run(["bash", str(script), str(d)], stdout=fh, stderr=subprocess.STDOUT, env=env).returncode
    if rc or not exe.exists():
        raise RuntimeError(f"build in {d} failed; see {d / 'build.log'}")
    return exe


def initial_conditions(ctx, exe, work, ranks, mpirun="mpirun", reuse=False):
    """Run GADGET-4 to just after TimeBegin in `work`; return (ids, pos, vel) sorted by ID, float64.

    The particles are kept in ``<work>/ics.npz``; with `reuse` they are read from it when it exists."""
    keep = work / "ics.npz"
    if reuse and keep.exists():
        z = np.load(keep)
        return z["ids"], z["pos"], z["vel"]
    if work.exists():
        shutil.rmtree(work)
    (work / "out").mkdir(parents=True)
    text = (ctx.layout.config / "param.txt").read_text()
    write_text(work / "outputs.txt", "0.02\n")
    for k, v in (("OutputDir", str(work / "out")), ("OutputListFilename", str(work / "outputs.txt")),
                 ("TimeMax", "0.025"), ("NumFilesPerSnapshot", "1"), ("MaxFilesWithConcurrentIO", "1")):
        text = gadget.set_param(text, k, v)
    write_text(work / "param.txt", text)
    cmd = [mpirun, "-np", str(ranks), "--bind-to", "none", "--oversubscribe", str(exe), "param.txt"]
    with open(work / "gadget.log", "w") as fh:
        rc = subprocess.run(cmd, cwd=work, stdout=fh, stderr=subprocess.STDOUT).returncode
    files = sorted((work / "out").rglob("snapshot_000*.hdf5"))
    if rc or not files:
        raise RuntimeError(f"GADGET-4 in {work} ended with {rc}; see {work / 'gadget.log'}")
    parts = list(snapshots.iter_chunks(files, ("ParticleIDs", "Coordinates", "Velocities")))
    ids = np.concatenate([p["ParticleIDs"] for p in parts])
    o = np.argsort(ids)
    pos = np.concatenate([p["Coordinates"] for p in parts]).astype(np.float64)[o]
    vel = np.concatenate([p["Velocities"] for p in parts]).astype(np.float64)[o]
    shutil.rmtree(work / "out")
    np.savez(keep, ids=ids[o], pos=pos, vel=vel)
    return ids[o], pos, vel


def lattice_delta(pos, n, box):
    """Return delta_k (n, n, n//2+1) = -i k . psi_k of the displacements from the lattice, in (Mpc/h)^3."""
    sp = box / n
    off = np.angle(np.mean(np.exp(2j * np.pi * pos / sp), axis=0)) / (2 * np.pi)
    site = np.round(pos / sp - off)
    psi = pos - (site + off) * sp
    psi -= box * np.round(psi / box)
    idx = np.mod(site.astype(np.int64), n)
    grid = np.zeros((3, n, n, n))
    for a in range(3):
        grid[a][idx[:, 0], idx[:, 1], idx[:, 2]] = psi[:, a]
    filled = np.zeros((n, n, n), bool)
    filled[idx[:, 0], idx[:, 1], idx[:, 2]] = True
    if not filled.all():
        raise RuntimeError("the particles do not fill the lattice one per site")
    kf = 2 * np.pi / box
    kx = np.fft.fftfreq(n, 1.0 / n) * kf
    kz = np.fft.rfftfreq(n, 1.0 / n) * kf
    kk = np.meshgrid(kx, kx, kz, indexing="ij")
    d = sum(-1j * kk[a] * np.fft.rfftn(grid[a]) for a in range(3))
    return d * (box / n) ** 3


def displacements(pos, n, box):
    """Return the rms and the largest displacement of the particles from their lattice sites, in spacings."""
    sp = box / n
    off = np.angle(np.mean(np.exp(2j * np.pi * pos / sp), axis=0)) / (2 * np.pi)
    psi = pos - (np.round(pos / sp - off) + off) * sp
    psi -= box * np.round(psi / box)
    r = np.sqrt((psi**2).sum(axis=1)) / sp
    return float(np.sqrt(np.mean(r**2))), float(r.max())


def compare_machines(out, other):
    """Compare the first particles of each ``<run>_*.npz`` of `out` with the file of that name in `other`."""
    res = {}
    for f in sorted(out.glob("c00_L*_N*_*.npz")):
        g = other / f.name
        if not g.exists():
            continue
        a, b = np.load(f), np.load(g)
        box, n = int(f.name[5:9]), int(f.name[11:15])
        res[f.stem] = {"ids_equal": bool(np.array_equal(a["ids"], b["ids"])),
                       "max_position_difference_spacings": float(np.max(np.abs(a["pos"] - b["pos"]))) / (box / n)}
    return res


def odd_grids(args, out, ranks, codes):
    """CHK6: the patched build on odd grids and their even neighbours; return the record."""
    pairs = [tuple(x.split(":")) for x in args.grids.split(",")]
    boxes = []
    for n, box in pairs:
        boxes += [(float(box), int(n)), (float(box), int(n) + 1)]
    suite_path = out / "suite.yaml"
    write_text(suite_path, spec.dumps(spec.test_suite(spec.load(), boxes=tuple(boxes), every=1000)))
    rec = {}
    for box, n in boxes:
        rid = f"c00_L{round(box):04d}_N{n:04d}"
        ctx = Context.load(rid, suite_path=suite_path)
        assert setup.run(ctx, build=False, force=True)["state"] == "done"
        exe = build_variant(codes, (ctx.layout.config / "Config.sh").read_text(), out / "builds" / f"patched_{n}",
                            True)
        runs = {}
        for r in (ranks if n % 2 else [max(ranks)]):
            ids, pos, _ = initial_conditions(ctx, exe, out / "work" / f"patched_{n}_{r}", r, args.mpirun, args.reuse)
            np.savez(out / f"{rid}_patched_r{r}.npz", ids=ids[:4096], pos=pos[:4096])
            rms, big = displacements(pos, n, box)
            runs[str(r)] = {"nan": bool(np.isnan(pos).any()), "rms_spacings": rms, "max_spacings": big, "pos": pos}
        ref = runs[str(max(int(r) for r in runs))]["pos"]
        for v in runs.values():
            v["max_difference_to_largest_ranks_spacings"] = float(np.max(np.abs(v.pop("pos") - ref))) / (box / n)
        rec[rid] = runs
    for n, box in pairs:
        odd, even = (rec[f"c00_L{round(float(box)):04d}_N{int(m):04d}"] for m in (int(n), int(n) + 1))
        e = even[str(max(ranks))]["rms_spacings"]
        for v in odd.values():
            v["rms_over_even_grid"] = v["rms_spacings"] / e
    return rec


def modes(d, n):
    """Return {(nx, ny, nz): delta} of the modes N-GenIC sets (SphereMode 1: |n| <= n // 2), one of each conjugate
    pair: nz >= 1, or nz = 0 with nx > 0, or nz = nx = 0 with ny > 0."""
    f = np.round(np.fft.fftfreq(n, 1.0 / n)).astype(int)
    fz = np.arange(n // 2 + 1)
    out = {}
    for i, a in enumerate(f):
        for j, b in enumerate(f):
            for k, c in enumerate(fz):
                half = c >= 1 or (c == 0 and (a > 0 or (a == 0 and b > 0)))
                if half and a * a + b * b + c * c <= (n // 2) ** 2:
                    out[(int(a), int(b), int(c))] = d[i, j, k]
    return out


def compare(m1, m2, nmax):
    keys = [x for x in m1 if x in m2 and max(abs(v) for v in x) <= nmax]
    r = np.array([m1[x] for x in keys]) / np.array([m2[x] for x in keys])
    return {"modes": len(keys), "median_abs_ratio_minus_1": float(np.median(np.abs(r - 1))),
            "median_abs_phase_rad": float(np.median(np.abs(np.angle(r)))),
            "max_abs_phase_rad": float(np.max(np.abs(np.angle(r))))}


def amplitudes(m, n, box, lin, g):
    keys = list(m)
    k = 2 * np.pi / box * np.sqrt((np.array(keys, float) ** 2).sum(axis=1))
    q = np.abs(np.array([m[x] for x in keys])) ** 2 / box**3 / (np.interp(k, lin.k, lin.pk) * g**2)
    # N-GenIC's cut |k| L / 2 pi > N // 2 is a float comparison: the modes with |n| = N // 2 exactly come out just
    # above and are not set (the axis modes (N//2, 0, 0); at an even N the Nyquist modes, zero on the lattice anyway)
    edge = np.array([sum(v * v for v in x) == (n // 2) ** 2 for x in keys])
    inner = ~edge
    out = {"modes": int(inner.sum()), "mean": float(q[inner].mean()),
           "scatter": float(q[inner].std() / q[inner].mean()),
           "min": float(q[inner].min()), "max": float(q[inner].max()),
           "sphere_edge": {"modes": int(edge.sum()), "max": float(q[edge].max()) if edge.any() else None}}
    for name, sel in (("plane_z0", inner & np.array([x[2] == 0 for x in keys])),
                      ("middle_index", inner & np.array([n // 2 in (abs(x[0]), abs(x[1]), x[2]) for x in keys]))):
        if sel.any():
            out[name] = {"modes": int(sel.sum()), "mean": float(q[sel].mean()),
                         "scatter": float(q[sel].std() / q[sel].mean())}
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("out", type=Path)
    ap.add_argument("--ranks", default="1,2,4,8,16")
    ap.add_argument("--box", type=float, default=400.0)
    ap.add_argument("--mpirun", default="mpirun")
    ap.add_argument("--reuse", action="store_true", help="read the particles of earlier runs from <work>/ics.npz")
    ap.add_argument("--grids", help="CHK6: odd grids and their boxes, N:box[,N:box] (Mpc/h)")
    ap.add_argument("--compare-with", type=Path, help="the directory of the same runs on another machine")
    args = ap.parse_args(argv)
    out = args.out.resolve()
    ranks = [int(x) for x in args.ranks.split(",")]
    os.environ.setdefault("PDN_SITE", "laptop")
    os.environ["PDN_DATA"] = str(out / "data")
    os.environ["PDN_CORES_PER_NODE"] = str(max(ranks))
    from prod_dmo_nbody import site

    codes = site.resolve().require("PDN_CODES")
    head = {"code": provenance.git_hash(), "ranks": ranks, "host": os.uname().nodename,
            "patches": {p.name: hashlib.sha256(p.read_bytes()).hexdigest()[:12] for p in gadget.patches()}}
    if args.grids:
        rec = {**head, "grids": args.grids, "CHK6_odd_grids": odd_grids(args, out, ranks, codes)}
        if args.compare_with:
            rec["machines"] = compare_machines(out, args.compare_with.resolve())
        write_json(out / "ngenic_odd_grids.json", rec)
        print(json.dumps(rec, indent=1))
        return
    suite_path = out / "suite.yaml"
    grids = (EVEN, ODD, FINE)
    write_text(suite_path, spec.dumps(spec.test_suite(spec.load(), boxes=tuple((args.box, n) for n in grids),
                                                      every=1000)))
    rec = {**head, "box": args.box}
    ics, ctxs = {}, {}
    for n in grids:
        rid = f"c00_L{round(args.box):04d}_N{n:04d}"
        ctx = Context.load(rid, suite_path=suite_path)
        assert setup.run(ctx, build=False)["state"] == "done"
        ctxs[n] = ctx
        cfg = (ctx.layout.config / "Config.sh").read_text()
        variants = (("patched", True), ("bare", False)) if n == EVEN else (("patched", True),)
        for name, patched in variants:
            exe = build_variant(codes, cfg, out / "builds" / f"{name}_{n}", patched)
            for r in (ranks if n == ODD and name == "patched" else [4]):
                ics[(n, name, r)] = initial_conditions(ctx, exe, out / "work" / f"{name}_{n}_{r}", r, args.mpirun,
                                                 args.reuse)
                ids, pos, _ = ics[(n, name, r)]
                np.savez(out / f"{rid}_{name}_r{r}.npz", ids=ids[:4096], pos=pos[:4096])
    # C1
    a, b = ics[(EVEN, "patched", 4)], ics[(EVEN, "bare", 4)]
    rec["C1_even_unchanged"] = {"N": EVEN, "ids_equal": bool(np.array_equal(a[0], b[0])),
                                "positions_bitwise_equal": bool(np.array_equal(a[1], b[1])),
                                "velocities_bitwise_equal": bool(np.array_equal(a[2], b[2]))}
    # C2
    sp = args.box / ODD
    ref = ics[(ODD, "patched", 4)]
    rec["C2_odd_deterministic"] = {"N": ODD, "nan": {str(r): bool(np.isnan(ics[(ODD, "patched", r)][1]).any())
                                                    for r in ranks},
                                   "max_position_difference_spacings": {
                                       str(r): float(np.max(np.abs(ics[(ODD, "patched", r)][1] - ref[1])) / sp)
                                       for r in ranks}}
    # C3 and C4
    m = {n: modes(lattice_delta(ics[(n, "patched", 4)][1], n, args.box), n) for n in grids}
    rec["C3_nested"] = {f"{ODD}_vs_{FINE}": compare(m[ODD], m[FINE], ODD // 4),
                        f"{ODD}_vs_{EVEN}": compare(m[ODD], m[EVEN], EVEN // 4),
                        f"{EVEN}_vs_{FINE}": compare(m[EVEN], m[FINE], EVEN // 4)}
    cos = ctxs[ODD].cosmo
    lin = linear.camb_power(cos)
    a0 = ctxs[ODD].suite["outputs"]["a"][0]
    g = float(cosmology.growth_factor(a0, cos["omega_m"]) / cosmology.growth_factor(1.0, cos["omega_m"]))
    rec["C4_fixed_amplitudes"] = {str(n): amplitudes(m[n], n, args.box, lin, g) for n in grids}
    if args.compare_with:
        rec["machines"] = compare_machines(out, args.compare_with.resolve())
    write_json(out / "ngenic_campaign.json", rec)
    print(json.dumps(rec, indent=1))


if __name__ == "__main__":
    main()
