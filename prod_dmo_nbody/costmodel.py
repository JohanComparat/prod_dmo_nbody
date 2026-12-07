"""The cost of the analysis of an output, predicted from the halo mass function and measured times.

The analysis of one output (:func:`prod_dmo_nbody.analysis.output.products`) has three parts:

* the matter meshes, painted from the snapshot files of every node and transformed on rank 0 (one per fold);
* Rockstar, on every node;
* the halo products, whose cost is one mesh of the halo field per mass bin: the halo power spectra and b(k) take one
  ng^3 mesh per bin of :func:`prod_dmo_nbody.analysis.bias.adaptive_edges` (at least 200 haloes in slices of
  0.05 dex above 50 particles) and one per threshold at the lower edge of each bin, per mass definition and per
  fold that reaches the halo spectra's k_max;
  beta^NL takes one mesh of at most 512^3 per occupied bin of peak height (0.2 wide) above 50 particles, per mass
  definition; the halo statistics take meshes of 50^3-74^3, whose cost is negligible.

:func:`meshes` counts the halo meshes of an output from the expected abundance of Tinker et al. (2008) at 200m
(every mass definition is given the counts of 200m), and :func:`output_wall` adds up the wall time of an output
on a run of several nodes for one of the layouts of the halo meshes of :data:`LAYOUTS`.
"""

import math

import numpy as np

from prod_dmo_nbody import cosmology, gates, resolution
from prod_dmo_nbody.analysis import bias, bnl, output

MASS_DEFINITIONS = 4
LAYOUTS = ("serial", "threads", "distributed")
"""How the halo meshes run: on rank 0 with one FFT thread (the code of the C8 runs), on rank 0 with every core
of its node, or spread over `procs` processes per node on every node of the run (each with cores / procs
threads; the matter modes are broadcast to them)."""


def expected_counts(edges, z, cosmo, volume):
    """Return the expected number of haloes per bin of `edges` (Msun/h, 200m) in `volume` ((Mpc/h)^3)."""
    lm = np.log(np.asarray(edges, float))
    fine = np.exp(np.linspace(lm[0], lm[-1], 8 * (len(edges) - 1) + 1))
    dn = gates.tinker08(fine, z, cosmo)
    cum = np.concatenate([[0.0], np.cumsum(0.5 * (dn[1:] + dn[:-1]) * np.diff(np.log(fine)))])
    return np.diff(cum[::8]) * volume


def top_mass(z, cosmo, volume, m_lo=1e10):
    """Return the mass above which `volume` expects one halo (Msun/h)."""
    edges = np.geomspace(m_lo, 1e16, 601)
    above = np.cumsum(expected_counts(edges, z, cosmo, volume)[::-1])[::-1]
    i = np.flatnonzero(above >= 1.0)
    return float(edges[i[-1]]) if len(i) else m_lo


def adaptive_bins(z, cosmo, volume, m_min, n_per_bin=bias.N_PER_BIN, dlog=bias.DLOG):
    """Return the expected number of bins of :func:`~prod_dmo_nbody.analysis.bias.adaptive_edges` above `m_min`."""
    top = top_mass(z, cosmo, volume)
    if top <= m_min:
        return 0
    n_sl = max(1, int(math.floor(math.log10(top / m_min) / dlog + 1e-9)))
    edges = top * 10.0 ** (-dlog * np.arange(n_sl + 1))[::-1]
    counts = expected_counts(edges, z, cosmo, volume)[::-1]  # from the top down
    bins, acc = 0, 0.0
    for c in counts:
        acc += c
        if acc >= n_per_bin:
            bins, acc = bins + 1, 0.0
    return max(bins, 1) if counts.sum() >= 1 else 0


def nu_bins(z, cosmo, plin, volume, m_min, nu_edges=bnl.NU_EDGES):
    """Return the number of bins of peak height with haloes above `m_min` (Msun/h) in `volume`."""
    top = top_mass(z, cosmo, volume)
    if top <= m_min:
        return 0
    a = 1.0 / (1.0 + z)
    lo, hi = resolution.peak_height(np.array([m_min, top]), a, plin, cosmo["omega_m"])
    return int(np.sum((nu_edges[1:] > lo) & (nu_edges[:-1] < hi)))


def meshes(box, n, z, cosmo, plin):
    """Return the halo meshes of an output: {"spectra": (count, ng), "bnl": (count, ng)}."""
    mp = float(cosmology.particle_mass(box, n, cosmo["omega_m"]))
    volume = box**3
    ng = output.mesh_size(n)
    folds = output.folds_for(box, ng, output.kmax_matter(box, n))
    halo_folds = [f for f in folds if f <= max(output.folds_for(box, ng, output.kmax_halo(box, n)))]
    m_min = bias.MIN_PARTICLES * mp
    nb = adaptive_bins(z, cosmo, volume, m_min)
    nn = nu_bins(z, cosmo, plin, volume, bnl.MIN_PARTICLES * mp)
    return {"spectra": (MASS_DEFINITIONS * 2 * nb * len(halo_folds), ng),
            "bnl": (MASS_DEFINITIONS * nn, bnl.mesh_size(box, n)), "matter": (len(folds), ng)}


class MeshTimes:
    """Wall time of one halo mesh (paint, transform, shells) against its side, threads and processes.

    Built from the JSON of ``tools/bench_mesh.py``: ``single`` (one process, a number of threads) and
    ``concurrent`` (processes sharing a node).  Times between the measured sides scale as ng^3 ln ng.
    """

    def __init__(self, bench):
        self.single = {(r["ng"], r["threads"]): r["total_s"] for r in bench["single"]}
        self.concurrent = {(r["ng"], r["procs"]): r["s_per_mesh"] for r in bench["concurrent"]}
        self.cores = bench["cores"]

    @staticmethod
    def _scale(table, ng, key):
        sides = sorted({s for s, k in table if k == key})
        ref = min(sides, key=lambda s: abs(math.log(s / ng)))
        return table[(ref, key)] * (ng**3 * math.log(ng)) / (ref**3 * math.log(ref))

    def one(self, ng, threads):
        """Return the wall time of one mesh by one process with `threads` threads."""
        return self._scale(self.single, ng, threads)

    def per_mesh(self, ng, procs):
        """Return the wall time per mesh of a node whose `procs` processes each transform meshes in turn."""
        return self._scale(self.concurrent, ng, procs)


def output_wall(m, times, nodes, layout, procs=1, fixed_s=0.0, threads_serial=1):
    """Return the wall time of the halo meshes `m` (:func:`meshes`) of one output, in s.

    `layout` is one of :data:`LAYOUTS`; `fixed_s` adds the parts that do not scale with the meshes.
    """
    t = fixed_s
    for kind in ("spectra", "bnl"):
        count, ng = m[kind]
        if layout == "serial":
            t += count * times.one(ng, threads_serial)
        elif layout == "threads":
            t += count * times.one(ng, times.cores)
        elif layout == "distributed":
            t += math.ceil(count / nodes) * times.per_mesh(ng, procs) if count else 0.0
        else:
            raise ValueError(f"layout {layout!r} is not one of {LAYOUTS}")
    return t
