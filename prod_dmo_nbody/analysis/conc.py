"""Concentrations of the distinct haloes per mass bin, at the four mass definitions.

The concentration of a halo at mass definition Delta is c_Delta = R_Delta / r_s, with R_Delta from Rockstar's
M_Delta (:func:`prod_dmo_nbody.cosmology.radius`) and r_s the NFW scale radius Rockstar fits (``Rs``), both
comoving; this is the feasibility study's estimator (``wp1feas/products.py``, ``measure_definitions``).
The mass bins are those of the halo power spectra (:func:`prod_dmo_nbody.analysis.bias.adaptive_edges`).
Per mass bin the product keeps the number of haloes, the mean, error of the mean and scatter of ln c, and the
16th, 50th and 84th percentiles of c; a bin with fewer than :data:`MIN_HALOES` haloes is NaN.
Haloes without a scale radius (``Rs <= 0``) are left out.
"""

import numpy as np

from prod_dmo_nbody import cosmology
from prod_dmo_nbody.io.store import Column, Group

MIN_HALOES = 5
"""Fewest haloes of a bin with statistics (feasibility)."""
ESTIMATOR = "c = R_Delta / Rs, R_Delta from Rockstar's M_Delta, Rs Rockstar's NFW scale radius"


def concentrations(masses, rs, mdef, a, omega_m):
    """Return c_Delta of haloes of masses `masses` (Msun/h) and scale radii `rs` (comoving Mpc/h); NaN if rs <= 0."""
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(rs > 0, cosmology.radius(masses, mdef, a, omega_m) / rs, np.nan)


def statistics(masses, c, edges, min_haloes=MIN_HALOES):
    """Return the per-bin statistics of the concentrations `c` of haloes of masses `masses` (Msun/h)."""
    nb = len(edges) - 1
    ok = np.isfinite(c) & (c > 0)
    which = np.digitize(masses, edges) - 1
    out = {k: np.full(nb, np.nan) for k in ("mean_mass", "mean_lnc", "err_mean_lnc", "sigma_lnc", "c16", "c50", "c84")}
    out["n_halos"] = np.zeros(nb, np.int64)
    for b in range(nb):
        sel = ok & (which == b)
        n = int(sel.sum())
        out["n_halos"][b] = n
        if n < min_haloes:
            continue
        lnc = np.log(c[sel])
        out["mean_mass"][b] = float(np.mean(masses[sel]))
        out["mean_lnc"][b] = float(lnc.mean())
        out["sigma_lnc"][b] = float(lnc.std(ddof=1))
        out["err_mean_lnc"][b] = out["sigma_lnc"][b] / np.sqrt(n)
        out["c16"][b], out["c50"][b], out["c84"][b] = np.percentile(c[sel], [16, 50, 84])
    return out


def group(mdef, stats, particle_mass, edges, min_haloes=MIN_HALOES):
    """Return the product group ``conc/<mdef>`` of :func:`statistics`."""
    return Group(f"conc/{mdef}", {
        "mass_edges": Column(np.asarray(edges, float), "Msun/h", f"bin edges in M_{mdef}"),
        "n_halos": Column(stats["n_halos"], "1", "distinct haloes with a scale radius per bin"),
        "mean_mass": Column(stats["mean_mass"], "Msun/h", f"mean M_{mdef} of the haloes of each bin"),
        "mean_lnc": Column(stats["mean_lnc"], "1", f"mean of ln c_{mdef}"),
        "err_mean_lnc": Column(stats["err_mean_lnc"], "1", "error of the mean of ln c"),
        "sigma_lnc": Column(stats["sigma_lnc"], "1", "scatter of ln c"),
        "c16": Column(stats["c16"], "1", "16th percentile of c"),
        "c50": Column(stats["c50"], "1", "median of c"),
        "c84": Column(stats["c84"], "1", "84th percentile of c"),
    }, {"mass_definition": mdef, "estimator": ESTIMATOR, "particle_mass": float(particle_mass),
        "min_haloes": int(min_haloes)})
