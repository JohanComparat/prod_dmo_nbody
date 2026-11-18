"""The halo properties of one output, kept for models of their distributions (Seppi et al. 2021, A&A 652, A155).

The catalogue of an output is not kept (except in the runs that keep their catalogues), so every output keeps,
from the distinct haloes of Rockstar's catalogue:

* ``halotable/table``: the haloes above :data:`MIN_PARTICLES` particles of M200m, at most :data:`N_PER_BIN` per
  0.1 dex of M200m, drawn at random, with ``weight`` = (haloes in the bin) / (haloes kept in it), so that
  weighted sums are those of all haloes;
* ``halotable/mc/<mdef>``: N(log10 M, log10 c) of every halo above :data:`HIST_MIN_PARTICLES` particles of
  M_Delta, at the four mass definitions, with c = R_Delta / r_s (:mod:`~prod_dmo_nbody.analysis.conc`);
* ``halotable/mxs/<mdef>``: N(log10 M, log10 X_off / R_vir, log10 lambda) at 200m and vir, with lambda the
  Peebles spin, for the same haloes.

Ported from the feasibility study (``wp1feas/halotable.py``); the lengths are in comoving Mpc/h.
"""

import zlib

import numpy as np

from prod_dmo_nbody.analysis import conc
from prod_dmo_nbody.io.store import Column, Group

MIN_PARTICLES = 100
N_PER_BIN = 2000
HIST_MIN_PARTICLES = 50
M_EDGES = np.round(np.arange(9.0, 16.0001, 0.05), 6)
"""Edges in log10 M_Delta (Msun/h) of the mass-concentration histograms."""
C_EDGES = np.round(np.arange(-0.5, 2.0001, 0.025), 6)
"""Edges in log10 c_Delta."""
M3_EDGES = np.round(np.arange(9.0, 16.0001, 0.1), 6)
"""Edges in log10 M of the joint offset and spin histograms."""
XOFF_EDGES = np.round(np.arange(-3.5, 0.0001, 0.1), 6)
"""Edges in log10 X_off / R_vir."""
SPIN_EDGES = np.round(np.arange(-3.5, 0.0001, 0.1), 6)
"""Edges in log10 lambda (Peebles)."""
TABLE = (("M200m", "M200b", "Msun/h", 1.0, "Rockstar's M200b (bound particles)"),
         ("M200c", "M200c", "Msun/h", 1.0, "Rockstar's M200c"),
         ("M500c", "M500c", "Msun/h", 1.0, "Rockstar's M500c"),
         ("Mvir", "Mvir", "Msun/h", 1.0, "Rockstar's Mvir (Bryan & Norman 1998)"),
         ("Mvir_all", "Mvir_all", "Msun/h", 1.0, "Rockstar's Mvir_all (bound and unbound particles)"),
         ("Rvir", "Rvir", "Mpc/h", 1e-3, "comoving R_vir"),
         ("rs", "Rs", "Mpc/h", 1e-3, "comoving NFW scale radius (Rockstar's fit; NaN where it failed)"),
         ("Xoff", "Xoff", "Mpc/h", 1e-3, "offset of the density peak from the centre of mass, comoving"),
         ("Voff", "Voff", "km/s", 1.0, "offset of the peak velocity from the mean velocity"),
         ("spin", "Spin", "1", 1.0, "Peebles spin lambda"),
         ("spin_bullock", "spin_bullock", "1", 1.0, "Bullock spin lambda'"),
         ("T_U", "T/|U|", "1", 1.0, "virial ratio as Rockstar writes it (T/|U|)"),
         ("b_to_a", "b_to_a", "1", 1.0, "axis ratio b/a"),
         ("c_to_a", "c_to_a", "1", 1.0, "axis ratio c/a"),
         ("Vmax", "Vmax", "km/s", 1.0, "maximum circular velocity"),
         ("Vrms", "Vrms", "km/s", 1.0, "velocity dispersion"))
"""The table's columns: name, Rockstar's column, unit, factor from Rockstar's unit, description."""


def seed(run_id, output):
    """Return the seed of the random draw of the table of an output: a CRC32 of the run and the output."""
    return zlib.crc32(f"{run_id}_{int(output):03d}_table".encode())


def sample(m200m, particle_mass, rng_seed):
    """Return the indices kept (at most N_PER_BIN per 0.1 dex above MIN_PARTICLES) and the weight of each."""
    with np.errstate(divide="ignore"):
        lm = np.log10(np.asarray(m200m, float))
    ok = np.flatnonzero(lm >= np.log10(MIN_PARTICLES * particle_mass))
    rng = np.random.default_rng(rng_seed)
    b = np.floor(lm[ok] / 0.1).astype(int)
    keep, weight = [np.zeros(0, int)], [np.zeros(0)]
    for v in np.unique(b):
        idx = ok[b == v]
        k = idx if len(idx) <= N_PER_BIN else np.sort(rng.choice(idx, N_PER_BIN, replace=False))
        keep.append(k)
        weight.append(np.full(len(k), len(idx) / len(k)))
    return np.concatenate(keep), np.concatenate(weight)


def groups(hosts, a, omega_m, particle_mass, rng_seed):
    """Return the ``halotable`` groups of the distinct haloes `hosts` (Rockstar's columns) of one output."""
    keep, w = sample(hosts["M200b"], particle_mass, rng_seed)
    table = {name: Column((np.asarray(hosts[col], float)[keep] * f).astype(np.float32), unit, desc)
             for name, col, unit, f, desc in TABLE}
    table["weight"] = Column(w.astype(np.float32), "1", "haloes in the 0.1 dex bin of M200m over those kept")
    table["id"] = Column(np.asarray(hosts["ID"], np.int64)[keep], "1", "Rockstar ID in the output's catalogue")
    out = [Group("halotable/table", table, {"min_particles": MIN_PARTICLES, "n_per_bin": N_PER_BIN,
                                            "seed": int(rng_seed), "n_hosts": len(hosts["ID"])})]
    hmin = HIST_MIN_PARTICLES * particle_mass
    for mdef, col in (("vir", "Mvir"), ("200m", "M200b"), ("200c", "M200c"), ("500c", "M500c")):
        m = np.asarray(hosts[col], float)
        c = conc.concentrations(m, 1e-3 * np.asarray(hosts["Rs"], float), mdef, a, omega_m)
        s = (m >= hmin) & np.isfinite(c) & (c > 0)
        h = np.histogram2d(np.log10(m[s]), np.log10(c[s]), [M_EDGES, C_EDGES])[0].astype(np.int64)
        out.append(Group(f"halotable/mc/{mdef}", {
            "counts": Column(h, "1", f"haloes per bin of log10 M_{mdef} and log10 c_{mdef}"),
            "log10m_edges": Column(M_EDGES, "log10(Msun/h)", "edges in log10 M"),
            "log10c_edges": Column(C_EDGES, "1", "edges in log10 c"),
        }, {"mass_definition": mdef, "min_particles": HIST_MIN_PARTICLES}))
    with np.errstate(divide="ignore", invalid="ignore"):
        x = np.log10(np.asarray(hosts["Xoff"], float) / np.asarray(hosts["Rvir"], float))
        lam = np.log10(np.asarray(hosts["Spin"], float))
    for mdef, col in (("vir", "Mvir"), ("200m", "M200b")):
        m = np.asarray(hosts[col], float)
        s = (m >= hmin) & np.isfinite(x) & np.isfinite(lam)
        h = np.histogramdd(np.stack([np.log10(m[s]), x[s], lam[s]], 1), [M3_EDGES, XOFF_EDGES, SPIN_EDGES])[0]
        out.append(Group(f"halotable/mxs/{mdef}", {
            "counts": Column(h.astype(np.int64), "1",
                             f"haloes per bin of log10 M_{mdef}, log10 X_off/R_vir, log10 lambda"),
            "log10m_edges": Column(M3_EDGES, "log10(Msun/h)", "edges in log10 M"),
            "log10xoff_edges": Column(XOFF_EDGES, "1", "edges in log10 X_off / R_vir"),
            "log10spin_edges": Column(SPIN_EDGES, "1", "edges in log10 lambda"),
        }, {"mass_definition": mdef, "min_particles": HIST_MIN_PARTICLES}))
    return out
