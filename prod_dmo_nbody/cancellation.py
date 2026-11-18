"""The cancellation test C8 of the feasibility study: does the resolution deficit cancel between cosmologies?

The ratio boxes of the suite resolve the lower edge of each mass window with 20 particles, where the mass function
is about 20 per cent low (feasibility L5), and rely on that deficit cancelling in n_c / n_Planck to 1 per cent.
At Planck (c00) and at two other cosmologies, a coarse box of n^3 particles and a fine one of (4 n)^3 in the same
volume, from the same seed and fixed amplitudes, so that the fine box has 1 280 particles where the coarse one
has 20 and both start from the same modes.  The test is

    D_c(M) = [N_coarse(M) / N_fine(M)]_c / [N_coarse(M) / N_fine(M)]_Planck

over the bins where the coarse box of cosmology c has 20-50 particles: 1 within 1 per cent is what the ratio
scheme needs.

* :func:`suite` writes the suite of the test from the frozen suite (its cosmologies, seed, timestep, initial
  conditions): no light-cone, the full catalogues kept (they give the jackknife errors), nine outputs (those of
  the feasibility study's ``scripts/69``, the nearest of the suite's);
* :func:`cell_counts` counts the distinct haloes of a catalogue per mass bin in each of jack^3 sub-cubes;
* :func:`dc` returns D_c and its delete-one jackknife error over the sub-cubes, common to the four boxes (they
  share the phases, so their counts are correlated, and the jackknife keeps that);
* :func:`measure` does both for every output of the runs of a suite and returns the table written by
  ``tools/c8_cancellation.py``.
"""

from pathlib import Path

import numpy as np

from prod_dmo_nbody import cosmology
from prod_dmo_nbody.analysis.hmf import MASS_EDGES
from prod_dmo_nbody.io import rockstar
from prod_dmo_nbody.suite import spec

A_OUT = (0.02, 1 / 6, 0.2, 0.25, 1 / 3, 0.5, 2 / 3, 0.80122, 1.0)
"""Scale factors of the outputs of the feasibility study's C8 (``scripts/69``)."""
COSMOLOGIES = ("c00", "c02", "c10")
"""Planck, the upper face in Omega_m (particle mass 1.29 times Planck's at fixed box) and in A_s."""
REFERENCE = "c00"
FINE = 4
"""The fine box has FINE times the particles per side of the coarse one."""
WINDOW = (20.0, 50.0)
"""Particles of the coarse box at the bins of the test."""


def run_ids(box, n, cosmologies=COSMOLOGIES):
    """Return {cosmology: (coarse run, fine run)}."""
    g = (f"L{round(box):04d}_N{int(n):04d}", f"L{round(box):04d}_N{FINE * int(n):04d}")
    return {c: tuple(f"{c}_{x}" for x in g) for c in cosmologies}


def suite(base, box, n, cosmologies=COSMOLOGIES):
    """Return the suite of the test, in the format of ``suite.yaml``, from the frozen suite `base`."""
    a = np.array(base["outputs"]["a"])
    keep = sorted({int(np.argmin(np.abs(a - x))) for x in A_OUT})
    parts = [spec.test_suite(base, boxes=((box, n), (box, FINE * n)), cosmology=c) for c in cosmologies]
    runs = [r for p in parts for r in p["runs"]]
    s = parts[0]
    s["sources"] = {"c8": {"base": "suite/suite.yaml", "box": float(box), "n_coarse": int(n), "n_fine": FINE * int(n),
                           "cosmologies": list(cosmologies), "outputs": [float(a[i]) for i in keep]}}
    s["outputs"] = dict(s["outputs"], n=len(keep), a=[float(a[i]) for i in keep])
    s["policies"] = dict(base["policies"], lightcone=dict(base["policies"]["lightcone"], enabled="none"))
    s["cosmologies"] = [p["cosmologies"][0] for p in parts]
    s["runs"] = [dict(r, stage="planck" if r["cosmology"] == REFERENCE else "axial", catalogues="full",
                      lightcone=False, priority=i) for i, r in enumerate(runs)]
    s["totals"] = spec.totals(s["runs"])
    return s


def cell_counts(cat, box, jack, edges=MASS_EDGES, mdef="200m"):
    """Return the counts of the distinct haloes of catalogue `cat` per sub-cube and mass bin, shape (jack^3, nbins).

    `cat` holds Rockstar's ``X``, ``Y``, ``Z`` (Mpc/h), ``Rvir`` (kpc/h), ``Mvir`` and the mass of `mdef`.
    """
    pos = np.mod(np.column_stack([cat["X"], cat["Y"], cat["Z"]]), box)
    host = rockstar.flag_hosts(pos, cat["Rvir"] / 1000.0, cat["Mvir"], box)
    cell = np.minimum((pos[host] / box * jack).astype(np.int64), jack - 1)
    idx = (cell[:, 0] * jack + cell[:, 1]) * jack + cell[:, 2]
    m = cat[rockstar.MASS_COLUMNS[mdef]][host]
    out = np.zeros((jack**3, len(edges) - 1), np.int64)
    b = np.digitize(m, edges) - 1
    ok = (b >= 0) & (b < len(edges) - 1)
    np.add.at(out, (idx[ok], b[ok]), 1)
    return out


def dc(cc, cf, pc, pf, sel):
    """Return (D, jackknife error, N_coarse, N_fine) of the bins `sel` (boolean, nbins).

    `cc`, `cf` are the cell counts (ncell, nbins) of the coarse and fine boxes of cosmology c, `pc`, `pf` those of
    the reference; D = (sum N_cc / sum N_cf) / (sum N_pc / sum N_pf) over the bins `sel`, and the error is the
    delete-one jackknife over the cells, the same cell removed from the four boxes.
    """
    t = [x[:, sel].sum(axis=1) for x in (cc, cf, pc, pf)]  # per cell
    tot = [x.sum() for x in t]
    if min(tot) == 0:
        return np.nan, np.nan, int(tot[0]), int(tot[1])
    d = tot[0] / tot[1] / (tot[2] / tot[3])
    n = len(t[0])
    with np.errstate(divide="ignore", invalid="ignore"):
        dj = ((tot[0] - t[0]) / (tot[1] - t[1])) / ((tot[2] - t[2]) / (tot[3] - t[3]))
    dj = dj[np.isfinite(dj)]
    err = float(np.sqrt((n - 1) / n * np.sum((dj - dj.mean()) ** 2))) if len(dj) > 1 else np.nan
    return float(d), err, int(tot[0]), int(tot[1])


def catalogues(data, run_id):
    """Return {output k: path} of the kept catalogues of a run (``catalogues/out_<k>.list.gz``)."""
    d = Path(data) / "runs" / run_id / "catalogues"
    return {int(p.name.split("_")[1].split(".")[0]): p for p in d.glob("out_*.list.gz")}


def _read(path):
    names = ("X", "Y", "Z", "Rvir", "Mvir", "M200b", "M200c")
    return rockstar.read(path, names), rockstar.scale_factor(path)


def measure(data, suite_spec, jack=3, mdef="200m", window=WINDOW):
    """Return the D_c table of the runs of `suite_spec` (a suite of :func:`suite`) found in the data dir `data`."""
    src = suite_spec["sources"]["c8"]
    box, n = src["box"], src["n_coarse"]
    ids = run_ids(box, n, src["cosmologies"])
    cos = {c["id"]: c for c in suite_spec["cosmologies"]}
    mp = {c: float(cosmology.particle_mass(box, n, cos[c]["omega_m"])) for c in ids}
    files = {c: tuple(catalogues(data, r) for r in ids[c]) for c in ids}
    centre = np.sqrt(MASS_EDGES[1:] * MASS_EDGES[:-1])
    rows = []
    common = set.intersection(*[set(f[0]) & set(f[1]) for f in files.values()])
    for k in sorted(common):
        counts, a = {}, None
        for c in ids:
            for j, path in enumerate(files[c]):
                cat, a = _read(path[k])
                counts[(c, j)] = cell_counts(cat, box, jack, mdef=mdef)
        for c in ids:
            if c == REFERENCE:
                continue
            npart = centre / mp[c]
            sel = (npart >= window[0]) & (npart < window[1])
            d, e, nc, nf = dc(counts[(c, 0)], counts[(c, 1)], counts[(REFERENCE, 0)], counts[(REFERENCE, 1)], sel)
            rows.append({"output": k, "a": float(a), "z": float(1 / a - 1), "cosmology": c, "D": d, "D_err": e,
                         "N_coarse": nc, "N_fine": nf, "bins": int(sel.sum()),
                         "mass_range": [float(MASS_EDGES[:-1][sel].min()), float(MASS_EDGES[1:][sel].max())]
                         if sel.any() else None,
                         "deficit_coarse": float(counts[(c, 0)][:, sel].sum() / max(counts[(c, 1)][:, sel].sum(), 1))})
    return {"box": box, "n_coarse": n, "n_fine": FINE * n, "jack": jack, "mass_definition": mdef,
            "window_particles": list(window), "particle_mass": mp, "runs": ids, "rows": rows}
