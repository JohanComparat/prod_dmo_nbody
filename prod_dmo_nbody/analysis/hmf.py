"""Halo mass function dn/dln M of the distinct haloes of one output, from additive histograms.

:func:`histogram` counts haloes and sums their masses in bins of ln M; the histograms of disjoint
halo sets add, so each rank histograms its own haloes and the sums are reduced.
:func:`finish` turns the summed histogram into dn/dln M = N / (V Delta ln M), its Poisson error
sqrt(N) / (V Delta ln M) and the mean mass of each bin.
:func:`group` returns the product group ``hmf/<mdef>``.
"""

import numpy as np

from prod_dmo_nbody.io.store import Column, Group

MASS_EDGES = 10.0 ** np.round(np.arange(9.0, 16.0 + 1e-9, 0.1), 1)
"""Default bin edges, in Msun/h: 0.1 dex from 10^9 to 10^16."""


def histogram(masses, edges=MASS_EDGES):
    """Return the counts (int64) and the sum of the masses (Msun/h) of haloes in each mass bin.

    Haloes outside the edges are ignored.
    """
    masses = np.asarray(masses, float)
    counts = np.histogram(masses, bins=edges)[0].astype(np.int64)
    msum = np.histogram(masses, bins=edges, weights=masses)[0]
    return counts, msum


def finish(counts, msum, edges, volume):
    """Return (dn/dln M, Poisson error, mean mass) from summed histograms; volume in (Mpc/h)^3.

    The mean mass is NaN in an empty bin; dn/dln M and its error are 0 there.
    """
    dlnm = np.diff(np.log(edges))
    dn = counts / (volume * dlnm)
    err = np.sqrt(counts) / (volume * dlnm)
    with np.errstate(invalid="ignore", divide="ignore"):
        mean = np.where(counts > 0, msum / counts, np.nan)
    return dn, err, mean


def group(mdef, counts, msum, edges, volume, particle_mass, haloes="distinct"):
    """Return the product group ``hmf/<mdef>`` of summed histograms.

    Parameters
    ----------
    mdef : str
        Mass definition: vir, 200m, 200c or 500c.
    counts, msum : numpy.ndarray
        Summed outputs of :func:`histogram`.
    edges : numpy.ndarray
        Bin edges, in Msun/h.
    volume : float
        Volume of the box, in (Mpc/h)^3.
    particle_mass : float
        Particle mass of the run, in Msun/h.
    haloes : str
        Which haloes were counted.
    """
    dn, err, mean = finish(counts, msum, edges, volume)
    return Group(f"hmf/{mdef}", {
        "mass_edges": Column(np.asarray(edges, float), "Msun/h", f"bin edges in M_{mdef}"),
        "counts": Column(np.asarray(counts, np.int64), "1", "haloes per bin"),
        "mean_mass": Column(mean, "Msun/h", f"mean M_{mdef} of the haloes of each bin"),
        "dndlnm": Column(dn, "(Mpc/h)^-3", "dn/dln M"),
        "dndlnm_err": Column(err, "(Mpc/h)^-3", "Poisson error of dn/dln M"),
    }, {"mass_definition": mdef, "volume": float(volume), "particle_mass": float(particle_mass), "haloes": haloes})
