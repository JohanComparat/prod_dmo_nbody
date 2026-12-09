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
* :func:`joint` combines the outputs below a redshift: their jackknife covariance (the same cell removed at every
  output), the mean of D_c with its jackknife error, the generalised least-squares mean, and the chi^2 of D_c = 1;
* :func:`measure` does all three for every output of the runs of a suite and returns the table written by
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
ZMAX_JOINT = (0.5, 1.0)
"""Redshifts below which the outputs are combined (:func:`joint`)."""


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


def dc_cells(cc, cf, pc, pf, sel):
    """Return (D, D without each cell, N_coarse, N_fine) of the bins `sel` (boolean, nbins).

    `cc`, `cf` are the cell counts (ncell, nbins) of the coarse and fine boxes of cosmology c, `pc`, `pf` those of
    the reference; D = (sum N_cc / sum N_cf) / (sum N_pc / sum N_pf) over the bins `sel`, and the second value holds
    D with one cell removed from the four boxes, per cell (NaN where a sum vanishes).
    """
    t = [x[:, sel].sum(axis=1) for x in (cc, cf, pc, pf)]  # per cell
    tot = [x.sum() for x in t]
    if min(tot) == 0:
        return np.nan, np.full(len(t[0]), np.nan), int(tot[0]), int(tot[1])
    d = tot[0] / tot[1] / (tot[2] / tot[3])
    with np.errstate(divide="ignore", invalid="ignore"):
        dj = ((tot[0] - t[0]) / (tot[1] - t[1])) / ((tot[2] - t[2]) / (tot[3] - t[3]))
    return float(d), np.where(np.isfinite(dj), dj, np.nan), int(tot[0]), int(tot[1])


def jackknife_error(dj):
    """Return the delete-one jackknife error of the values `dj` (one per cell), NaN ignored."""
    dj = np.asarray(dj, float)
    dj = dj[np.isfinite(dj)]
    n = len(dj)
    return float(np.sqrt((n - 1) / n * np.sum((dj - dj.mean()) ** 2))) if n > 1 else np.nan


def dc(cc, cf, pc, pf, sel):
    """Return (D, jackknife error, N_coarse, N_fine) of the bins `sel` (boolean, nbins).

    The error is the delete-one jackknife over the cells, the same cell removed from the four boxes
    (:func:`dc_cells`).
    """
    d, dj, nc, nf = dc_cells(cc, cf, pc, pf, sel)
    return d, (jackknife_error(dj) if np.isfinite(d) else np.nan), nc, nf


def joint(d, dj):
    """Return the combination of D_c over several outputs, with errors that keep their correlation.

    Parameters
    ----------
    d : array_like
        D_c of each of the p outputs (:func:`dc_cells`).
    dj : array_like
        D_c with each of the n cells removed, shape (p, n), the same cell at every output.

    Returns
    -------
    dict
        ``cov`` and ``corr``, the jackknife covariance (n - 1)/n sum (dj - <dj>)(dj - <dj>)^T of the outputs;
        ``mean`` and ``mean_err``, the plain mean of D_c over the outputs and its jackknife error;
        ``gls`` and ``gls_err``, the mean weighted by the inverse covariance, w = C^-1 1 / (1^T C^-1 1), with
        error (1^T C^-1 1)^-1/2; ``chi2`` of D_c = 1 for all outputs, (D - 1)^T C^-1 (D - 1), times the factor
        (n - p - 2)/(n - 1) of an inverse covariance estimated from n samples (Hartlap et al. 2007, Eq. 17), with
        ``dof`` = p; ``n_cells`` = n.
    """
    d, dj = np.asarray(d, float), np.asarray(dj, float)
    ok = np.all(np.isfinite(dj), axis=0)
    dj = dj[:, ok]
    p, n = dj.shape
    dev = dj - dj.mean(axis=1, keepdims=True)
    cov = (n - 1) / n * dev @ dev.T
    sig = np.sqrt(np.diag(cov))
    out = {"n_cells": int(n), "dof": int(p), "D": d.tolist(), "cov": cov.tolist(),
           "corr": (cov / np.outer(sig, sig)).tolist() if np.all(sig > 0) else None,
           "mean": float(d.mean()), "mean_err": jackknife_error(dj.mean(axis=0))}
    if np.all(sig > 0) and n > p + 2 and np.linalg.matrix_rank(cov / np.outer(sig, sig)) == p:
        ci = np.linalg.inv(cov)
        one = np.ones(p)
        norm = float(one @ ci @ one)
        r = d - 1
        out.update(gls=float(ci @ one @ d / norm), gls_err=float(norm**-0.5),
                   chi2=float(r @ ci @ r * (n - p - 2) / (n - 1)))
    else:
        out.update(gls=np.nan, gls_err=np.nan, chi2=np.nan)
    return out


def catalogues(data, run_id):
    """Return {output k: path} of the kept catalogues of a run (``catalogues/out_<k>.list.gz``)."""
    d = Path(data) / "runs" / run_id / "catalogues"
    return {int(p.name.split("_")[1].split(".")[0]): p for p in d.glob("out_*.list.gz")}


def _read(path):
    names = ("X", "Y", "Z", "Rvir", "Mvir", "M200b", "M200c")
    return rockstar.read(path, names), rockstar.scale_factor(path)


def read_counts(data, suite_spec, jack=3, mdef="200m"):
    """Return the cell counts of the six runs of `suite_spec` (a suite of :func:`suite`) at every common output.

    The result holds ``box``, ``n_coarse``, ``jack``, ``mass_definition``, ``runs`` ({cosmology: (coarse, fine)}),
    ``particle_mass`` (of the coarse box, per cosmology, Msun/h) and ``outputs``: {k: {"a": a, "counts":
    {(cosmology, 0 coarse or 1 fine): :func:`cell_counts`}}}.
    """
    src = suite_spec["sources"]["c8"]
    box, n = src["box"], src["n_coarse"]
    ids = run_ids(box, n, src["cosmologies"])
    cos = {c["id"]: c for c in suite_spec["cosmologies"]}
    mp = {c: float(cosmology.particle_mass(box, n, cos[c]["omega_m"])) for c in ids}
    files = {c: tuple(catalogues(data, r) for r in ids[c]) for c in ids}
    common = set.intersection(*[set(f[0]) & set(f[1]) for f in files.values()])
    outs = {}
    for k in sorted(common):
        counts, a = {}, None
        for c in ids:
            for j, path in enumerate(files[c]):
                cat, a = _read(path[k])
                counts[(c, j)] = cell_counts(cat, box, jack, mdef=mdef)
        outs[k] = {"a": float(a), "counts": counts}
    return {"box": box, "n_coarse": n, "jack": jack, "mass_definition": mdef, "runs": ids, "particle_mass": mp,
            "outputs": outs}


def measure(data, suite_spec, jack=3, mdef="200m", window=WINDOW, zmax_joint=ZMAX_JOINT):
    """Return the D_c table of the runs of `suite_spec` (a suite of :func:`suite`) found in the data dir `data`.

    ``rows`` holds D_c per output and cosmology; ``joint`` holds, per cosmology, :func:`joint` of the outputs at
    z <= each of `zmax_joint` (:func:`table` of :func:`read_counts`).
    """
    return table(read_counts(data, suite_spec, jack, mdef), window, zmax_joint)


def table(cnt, window=WINDOW, zmax_joint=ZMAX_JOINT):
    """Return the D_c table of the cell counts `cnt` (:func:`read_counts`) over the coarse particles `window`."""
    box, n, ids, mp = cnt["box"], cnt["n_coarse"], cnt["runs"], cnt["particle_mass"]
    centre = np.sqrt(MASS_EDGES[1:] * MASS_EDGES[:-1])
    rows, cells = [], {}
    for k, out in cnt["outputs"].items():
        counts, a = out["counts"], out["a"]
        for c in ids:
            if c == REFERENCE:
                continue
            npart = centre / mp[c]
            sel = (npart >= window[0]) & (npart < window[1])
            d, dj, nc, nf = dc_cells(counts[(c, 0)], counts[(c, 1)], counts[(REFERENCE, 0)],
                                     counts[(REFERENCE, 1)], sel)
            e = jackknife_error(dj) if np.isfinite(d) else np.nan
            cells[(k, c)] = dj
            rows.append({"output": k, "a": float(a), "z": float(1 / a - 1), "cosmology": c, "D": d, "D_err": e,
                         "N_coarse": nc, "N_fine": nf, "bins": int(sel.sum()),
                         "mass_range": [float(MASS_EDGES[:-1][sel].min()), float(MASS_EDGES[1:][sel].max())]
                         if sel.any() else None,
                         "deficit_coarse": float(counts[(c, 0)][:, sel].sum() / max(counts[(c, 1)][:, sel].sum(), 1))})
    combined = {}
    for c in ids:
        for zmax in zmax_joint:
            use = [r for r in rows if r["cosmology"] == c and r["z"] <= zmax + 1e-6 and np.isfinite(r["D"])]
            if len(use) > 1:
                j = joint([r["D"] for r in use], [cells[(r["output"], c)] for r in use])
                combined.setdefault(c, []).append(dict(j, zmax=zmax, outputs=[r["output"] for r in use],
                                                       z=[r["z"] for r in use]))
    return {"box": box, "n_coarse": n, "n_fine": FINE * n, "jack": cnt["jack"],
            "mass_definition": cnt["mass_definition"], "window_particles": list(window), "particle_mass": mp,
            "runs": ids, "rows": rows, "joint": combined}


WINDOWS = ((20.0, 50.0), (50.0, 100.0), (100.0, 200.0), (200.0, 400.0), (400.0, 1000.0))
"""Windows of coarse particles at the bin centre in which :func:`pair_table` measures D (R1, D41)."""


def product_counts(products, mdef="200m"):
    """Return {output: (z, counts)} of the distinct haloes per mass bin, from ``hmf/<mdef>/counts`` of the product
    files ``out_*.h5`` in the directory `products`.

    An output without haloes is left out; a file whose mass bins differ from :data:`MASS_EDGES`, the bins every
    geometry shares, is refused.
    """
    import h5py

    out = {}
    for path in sorted(Path(products).glob("out_*.h5")):
        with h5py.File(path, "r") as f:
            if f"hmf/{mdef}" not in f:  # an output without haloes (output 0)
                continue
            edges = f[f"hmf/{mdef}/mass_edges"][()]
            if edges.shape != MASS_EDGES.shape or not np.allclose(edges, MASS_EDGES):
                raise ValueError(f"{path}: mass bins differ from those of prod_dmo_nbody.analysis.hmf")
            out[int(path.stem[4:])] = (float(1.0 / f.attrs["a"] - 1.0), f[f"hmf/{mdef}/counts"][()].astype(np.int64))
    return out


def ratio_of_ratios(nc, nf, pc, pf, sel):
    """Return (D, Poisson error of D, N_coarse, N_fine) of the bins `sel` (boolean, nbins).

    `nc`, `nf` are the counts per bin of the coarse and fine boxes of cosmology c, `pc`, `pf` those of the
    reference; D = (sum N_cc / sum N_cf) / (sum N_pc / sum N_pf), and its Poisson error treats the four sums as
    independent (NaN where a sum vanishes).
    """
    t = [int(np.asarray(x)[sel].sum()) for x in (nc, nf, pc, pf)]
    if min(t) == 0:
        return np.nan, np.nan, t[0], t[1]
    d = t[0] / t[1] / (t[2] / t[3])
    return float(d), float(d * np.sqrt(sum(1.0 / n for n in t))), t[0], t[1]


def window_bins(mp, window):
    """Return the bins (boolean) whose centre holds between window[0] and window[1] particles of mass `mp`."""
    npart = np.sqrt(MASS_EDGES[1:] * MASS_EDGES[:-1]) / mp
    return (npart >= window[0]) & (npart < window[1])


def calibration(cnt, windows=WINDOWS, zmax=1.0):
    """Return {window: median of jackknife over Poisson error of D} from the cell counts `cnt` of :func:`read_counts`.

    The ratio of two boxes with the same phases cancels part of the sample variance, which the Poisson error of
    :func:`ratio_of_ratios` ignores; this factor, measured where both are known, scales it.
    """
    out = {}
    for w in windows:
        f = []
        for o in cnt["outputs"].values():
            if 1.0 / o["a"] - 1.0 > zmax + 1e-6:
                continue
            for c in cnt["runs"]:
                if c == REFERENCE:
                    continue
                sel = window_bins(cnt["particle_mass"][c], w)
                cc = o["counts"]
                d, dj, _, _ = dc_cells(cc[(c, 0)], cc[(c, 1)], cc[(REFERENCE, 0)], cc[(REFERENCE, 1)], sel)
                _, ep, _, _ = ratio_of_ratios(*(cc[key].sum(axis=0) for key in
                                                ((c, 0), (c, 1), (REFERENCE, 0), (REFERENCE, 1))), sel)
                if np.isfinite(d) and ep > 0:
                    f.append(jackknife_error(dj) / ep)
        out[w] = float(np.median(f)) if f else np.nan
    return out


def pair_table(coarse, fine, mp, windows=WINDOWS, scale=None, zmax=1.0):
    """Return D of two geometries at the same mass, per output, cosmology and window of coarse particles.

    Parameters
    ----------
    coarse, fine : dict
        {cosmology: :func:`product_counts`} of the coarse and the fine geometry; :data:`REFERENCE` among them.
    mp : dict
        Particle mass of the coarse geometry per cosmology (Msun/h).
    scale : dict, optional
        {window: factor} applied to the Poisson error (:func:`calibration`); 1 by default.

    Returns ``rows`` (one per output, cosmology and window, at the outputs of both geometries within 0.001 in z)
    and ``joint``: per cosmology and window, the inverse-variance mean of D over the outputs at z <= `zmax`, whose
    error ignores the correlation of the outputs (a lower bound).
    """
    rows = []
    for c in sorted(set(coarse) & set(fine) - {REFERENCE}):
        for k, (z, nc) in sorted(coarse[c].items()):
            match = [kk for kk, (zz, _) in fine[c].items() if abs(zz - z) < 1e-3]
            if not match or k not in coarse[REFERENCE]:
                continue
            kf = match[0]
            if kf not in fine[REFERENCE]:
                continue
            for w in windows:
                sel = window_bins(mp[c], w)
                d, e, n1, n2 = ratio_of_ratios(nc, fine[c][kf][1], coarse[REFERENCE][k][1], fine[REFERENCE][kf][1],
                                               sel)
                s = 1.0 if scale is None or not np.isfinite(scale.get(w, np.nan)) else scale[w]
                rows.append({"output": k, "z": z, "cosmology": c, "window": list(w), "D": d, "D_err": e * s,
                             "N_coarse": n1, "N_fine": n2,
                             "mass_range": [float(MASS_EDGES[:-1][sel].min()), float(MASS_EDGES[1:][sel].max())]
                             if sel.any() else None})
    joint_ = {}
    for r in rows:
        if r["z"] <= zmax + 1e-6 and np.isfinite(r["D"]) and r["D_err"] > 0:
            joint_.setdefault((r["cosmology"], tuple(r["window"])), []).append(r)
    out = []
    for (c, w), rs in sorted(joint_.items()):
        wt = np.array([1.0 / r["D_err"] ** 2 for r in rs])
        d = np.array([r["D"] for r in rs])
        out.append({"cosmology": c, "window": list(w), "D": float((wt * d).sum() / wt.sum()),
                    "D_err": float(wt.sum() ** -0.5), "outputs": [r["output"] for r in rs],
                    "N_coarse": int(sum(r["N_coarse"] for r in rs)), "N_fine": int(sum(r["N_fine"] for r in rs))})
    return {"rows": rows, "joint": out}
