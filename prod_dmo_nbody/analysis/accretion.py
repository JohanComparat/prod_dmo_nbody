"""Accretion rates of the distinct haloes of one output, from Rockstar's links to the outputs before.

Rockstar on output k writes ``out_<k-1>.list`` again with the descendant of every halo of k - 1 (``DescID``).
The main progenitor of a halo of output k is the most massive halo (M_vir) of k - 1 whose descendant it is
(:func:`main_progenitors`).
Two products follow, both for the distinct haloes of output k, on the mass bins of the mass function
(:data:`MASS_EDGES`, 0.1 dex), which are the same in every output and run:

* ``accretion/<mdef>``, the growth between two consecutive outputs (50 to 110 Myr) at the four mass definitions:
  the mean, its error and the scatter of Delta ln M and of Delta M, for the haloes whose main progenitor is distinct.
  The bins are in the midpoint mass sqrt(M_k M_k-1): the noise of the two masses then cancels to first order in the
  mean, while bins of M_k raise it and bins of M_k-1 lower it; the means in those two binnings are kept as a bracket.
  The mean rate is ``mean_dm / dt_gyr`` and Gamma = d ln M / d ln a is ``mean_dlnm / dlna``.
  Over one interval the scatter is that of the masses, not of the accretion;
* ``accretion_dyn/200m``, Gamma_dyn = Delta ln M_200m / Delta ln a over one crossing time
  t_dyn = 2 R_200m / V_200m (:func:`crossing_time`), the accretion rate that Bera & Diemer (2026,
  arXiv:2606.09997, Eqs. 3 and 4) fit: its histogram N(log10 M_200m, Gamma_dyn) and, per mass
  bin, its median, percentiles, mean and scatter, for the distinct haloes of at least :data:`MIN_PARTICLES_DYN`
  particles whose main progenitor one crossing time before is distinct.
  Bera & Diemer also ask :data:`MIN_PARTICLES_DYN` particles of the progenitor, which removes the haloes that grew
  most from the bins within a factor of about three of that mass; ``counts_min`` is the histogram with their cut,
  and ``n_below_min`` counts the haloes it removes.

The catalogues are not kept, so the main branch is carried from output to output in a state file
(:class:`State`, ``mainbranch_<NNN>.h5``): the identifier, the host flag and the masses of every halo of the
output, and M_200m of its main progenitors at the outputs of the last 1.25 crossing times.
:func:`run` computes the groups of an output in the nbody stage; :func:`from_catalogues` computes those of every
output of a run that kept its catalogues, and :func:`backfill` adds them to its product files.
"""

import time
from dataclasses import dataclass, field
from pathlib import Path

import h5py
import numpy as np

from prod_dmo_nbody import cosmology
from prod_dmo_nbody.analysis import hmf
from prod_dmo_nbody.io import rockstar
from prod_dmo_nbody.io.atomic import atomic_path
from prod_dmo_nbody.io.schema import MASS_DEFINITIONS
from prod_dmo_nbody.io.store import Column, Group

MASS_EDGES = hmf.MASS_EDGES
"""Bin edges, in Msun/h: those of the mass function, 0.1 dex from 10^9 to 10^16."""
MIN_PARTICLES_DYN = 50
"""Fewest particles of M_200m of a halo in ``accretion_dyn``, and of its progenitor in ``counts_min`` (Bera & Diemer
2026, Sec. 2.3)."""
MIN_HALOES_DYN = 5
"""Fewest haloes of a mass bin with percentiles of Gamma_dyn."""
LAG_TOLERANCE = 0.25
"""Largest distance of the earlier output from one crossing time before, in crossing times."""
GAMMA_EDGES = np.round(np.arange(-5.0, 15.0 + 1e-9, 0.1), 6)
"""Edges of the histogram of Gamma_dyn; values outside are counted in the first and last bins."""
I200M = MASS_DEFINITIONS.index("200m")
STATE_FORMAT = "prod_dmo_nbody.mainbranch/1"
ESTIMATOR = ("main progenitor: the most massive halo (Mvir) of the output before whose DescID is the halo; distinct "
             "haloes with a distinct main progenitor; bins of the midpoint mass sqrt(M M_progenitor)")
ESTIMATOR_DYN = ("Gamma_dyn = ln(M / M_progenitor) / ln(a / a_previous) along the main branch, over one crossing "
                 "time 2 R200m / V200m; distinct haloes above min_particles with a distinct progenitor; bins of M "
                 "at the output")


def crossing_time(a, omega_m, h):
    """Return the crossing time t_dyn = 2 R_200m / V_200m, in Gyr, at scale factor `a`.

    With V_200m^2 = G M_200m / R_200m and a mean density of 200 times the mean matter density inside R_200m,
    t_dyn = a^{3/2} / (5 H_0 sqrt(Omega_m)), the same for every halo of an output (Bera & Diemer 2026, Eq. 4).

    Parameters
    ----------
    a : float or numpy.ndarray
        Scale factor.
    omega_m : float
        Total matter density today.
    h : float
        H_0 / (100 km/s/Mpc).
    """
    return np.asarray(a, float) ** 1.5 * cosmology.GYR_KM_S_MPC / (500.0 * h * np.sqrt(omega_m))


def lag_column(a, a_history, omega_m, h, tolerance=LAG_TOLERANCE):
    """Return the index in `a_history` of the output closest to one crossing time before `a`, or None.

    None when `a_history` is empty or its closest output lies more than `tolerance` crossing times from the target.
    """
    if len(a_history) == 0:
        return None
    t_dyn = crossing_time(a, omega_m, h)
    lag = cosmology.cosmic_time(a, omega_m, h) - cosmology.cosmic_time(np.asarray(a_history), omega_m, h)
    j = int(np.argmin(np.abs(lag - t_dyn)))
    return j if abs(lag[j] - t_dyn) <= tolerance * t_dyn else None


def main_progenitors(desc, mvir, ids):
    """Return, for each halo of `ids`, the index of its main progenitor among the haloes before, -1 without one.

    Parameters
    ----------
    desc : numpy.ndarray
        ``DescID`` of the haloes of the output before.
    mvir : numpy.ndarray
        Their virial masses, in Msun/h; the most massive progenitor is the main one, ties going to the first in
        the catalogue.
    ids : numpy.ndarray
        ``ID`` of the haloes of the output.
    """
    ids = np.asarray(ids, np.int64)
    desc = np.asarray(desc, np.int64)
    out = np.full(len(ids), -1, np.int64)
    if len(desc) == 0 or len(ids) == 0:
        return out
    order = np.lexsort((-np.asarray(mvir, float), desc))
    d = desc[order]
    first = np.concatenate([[True], d[1:] != d[:-1]])
    did, idx = d[first], order[first]
    pos = np.minimum(np.searchsorted(did, ids), len(did) - 1)
    ok = did[pos] == ids
    out[ok] = idx[pos[ok]]
    return out


@dataclass
class State:
    """The haloes of one output and the M_200m of their main progenitors at the outputs before.

    `history` has one column per earlier output, the most recent first: M_200m of the main progenitor there, in
    Msun/h, negative when that progenitor was a subhalo and NaN when the branch does not reach it.
    """

    output: int
    a: float
    id: np.ndarray
    host: np.ndarray
    mass: np.ndarray
    outputs: np.ndarray = field(default_factory=lambda: np.zeros(0, np.int64))
    a_history: np.ndarray = field(default_factory=lambda: np.zeros(0))
    history: np.ndarray = None

    def __post_init__(self):
        if self.history is None:
            self.history = np.zeros((len(self.id), 0), np.float32)

    @classmethod
    def from_catalogue(cls, cat, up, output, a):
        """Return the state, without history, of the catalogue `cat` (:func:`~prod_dmo_nbody.io.rockstar.read`) of
        output `output` at scale factor `a`; `up` is :func:`~prod_dmo_nbody.io.rockstar.ultimate_hosts` of it."""
        mass = np.stack([np.asarray(rockstar.masses(cat, m), float) for m in MASS_DEFINITIONS], axis=1)
        return cls(int(output), float(a), np.asarray(cat["ID"]).astype(np.int64), np.asarray(up) == -1,
                   mass.reshape(len(cat["ID"]), len(MASS_DEFINITIONS)))

    def write(self, path):
        """Write the state to `path` atomically and return the path."""
        with atomic_path(path) as tmp:
            with h5py.File(tmp, "w") as f:
                f.attrs.update(format=STATE_FORMAT, output=self.output, a=self.a)
                for name in ("id", "host", "mass", "outputs", "a_history", "history"):
                    f.create_dataset(name, data=getattr(self, name))
        return Path(path)

    @classmethod
    def read(cls, path):
        """Return the state written by :meth:`write`; raise ValueError for a file of another format."""
        with h5py.File(path, "r") as f:
            fmt = f.attrs.get("format")
            if fmt != STATE_FORMAT:
                raise ValueError(f"{path}: format {fmt!r}, expected {STATE_FORMAT!r}")
            return cls(int(f.attrs["output"]), float(f.attrs["a"]),
                       *(f[name][()] for name in ("id", "host", "mass", "outputs", "a_history", "history")))

    @property
    def nbytes(self):
        """Bytes of the arrays of the state."""
        return int(sum(getattr(self, n).nbytes for n in ("id", "host", "mass", "outputs", "a_history", "history")))


def state_path(directory, output):
    """Return the state file of output `output` in `directory`: ``mainbranch_<NNN>.h5``."""
    return Path(directory) / f"mainbranch_{int(output):03d}.h5"


def advance(prev, prog, cur, omega_m, h, tolerance=LAG_TOLERANCE):
    """Give `cur` the history of the main branches: `prev` as its first column, then the history of `prev`.

    `prog` is the index in `prev` of the main progenitor of each halo of `cur` (:func:`main_progenitors`).
    The columns older than 1 + `tolerance` crossing times before `cur` are dropped: no later output reads them,
    since the time one crossing time before an output grows with the output.
    """
    has = prog >= 0
    m = prev.mass[:, I200M]
    signed = np.where(prev.host, m, -m).astype(np.float32)
    hist = np.full((len(cur.id), prev.history.shape[1] + 1), np.nan, np.float32)
    hist[has, 0] = signed[prog[has]]
    hist[has, 1:] = prev.history[prog[has]]
    outputs = np.concatenate([[prev.output], prev.outputs]).astype(np.int64)
    a_hist = np.concatenate([[prev.a], prev.a_history])
    lag = cosmology.cosmic_time(cur.a, omega_m, h) - cosmology.cosmic_time(a_hist, omega_m, h)
    keep = lag <= (1.0 + tolerance) * crossing_time(cur.a, omega_m, h)
    cur.outputs, cur.a_history, cur.history = outputs[keep], a_hist[keep], np.ascontiguousarray(hist[:, keep])
    return cur


def _which(x, edges):
    """Return the bin of each value of `x` in `edges`, -1 outside or for a NaN."""
    nb = len(edges) - 1
    x = np.asarray(x, float)
    b = np.digitize(x, edges) - 1
    return np.where((b >= 0) & (b < nb) & np.isfinite(x), b, -1)


def _moments(x, which, nb):
    """Return (n, mean, error of the mean, scatter) of `x` per bin; the mean needs one value, the others two."""
    ok = which >= 0
    n = np.bincount(which[ok], minlength=nb).astype(np.int64)
    if not ok.any():
        return n, *(np.full(nb, np.nan) for _ in range(3))
    c = float(np.mean(x[ok]))  # the sums are taken about the overall mean, against cancellation
    s1 = np.bincount(which[ok], weights=x[ok] - c, minlength=nb)
    s2 = np.bincount(which[ok], weights=(x[ok] - c) ** 2, minlength=nb)
    with np.errstate(invalid="ignore", divide="ignore"):
        mean = np.where(n > 0, s1 / n, np.nan)
        var = np.where(n > 1, (s2 - n * mean**2) / (n - 1), np.nan)
    sigma = np.sqrt(np.clip(var, 0.0, None))
    with np.errstate(invalid="ignore", divide="ignore"):
        return n, mean + c, sigma / np.sqrt(n), sigma


def interval_statistics(m, m_prog, prog_host, edges=MASS_EDGES):
    """Return the statistics of the growth of distinct haloes since the output before, per mass bin.

    Parameters
    ----------
    m : numpy.ndarray
        Masses of the distinct haloes of the output, in Msun/h.
    m_prog : numpy.ndarray
        Masses of their main progenitors, in Msun/h; NaN without one.
    prog_host : numpy.ndarray
        True where the main progenitor is distinct.
    edges : numpy.ndarray
        Bin edges, in Msun/h.
    """
    m, m_prog = np.asarray(m, float), np.asarray(m_prog, float)
    nb = len(edges) - 1
    has = np.isfinite(m_prog)
    ok = has & np.asarray(prog_host, bool) & (m > 0) & (np.where(has, m_prog, 0.0) > 0)
    mo, mp = m[ok], m_prog[ok]
    dlnm, dm, mid = np.log(mo / mp), mo - mp, np.sqrt(mo * mp)
    w = _which(mid, edges)
    out = {}
    out["n_halos"], out["mean_dlnm"], out["err_mean_dlnm"], out["sigma_dlnm"] = _moments(dlnm, w, nb)
    _, out["mean_dm"], out["err_mean_dm"], out["sigma_dm"] = _moments(dm, w, nb)
    out["mean_mass"] = _moments(mid, w, nb)[1]
    out["n_halos_final"], out["mean_dlnm_final"] = _moments(dlnm, _which(mo, edges), nb)[:2]
    out["n_halos_initial"], out["mean_dlnm_initial"] = _moments(dlnm, _which(mp, edges), nb)[:2]
    wm = _which(m, edges)
    out["n_no_progenitor"] = np.bincount(wm[~has & (wm >= 0)], minlength=nb).astype(np.int64)
    sub = has & ~np.asarray(prog_host, bool)
    out["n_sub_progenitor"] = np.bincount(wm[sub & (wm >= 0)], minlength=nb).astype(np.int64)
    return out


def interval_group(mdef, stats, *, a, a_previous, omega_m, h, particle_mass, edges=MASS_EDGES):
    """Return the product group ``accretion/<mdef>`` of :func:`interval_statistics`."""
    dt = float(cosmology.cosmic_time(a, omega_m, h) - cosmology.cosmic_time(a_previous, omega_m, h))
    f = "of the haloes binned in the midpoint mass"
    return Group(f"accretion/{mdef}", {
        "mass_edges": Column(np.asarray(edges, float), "Msun/h", f"bin edges in M_{mdef}"),
        "n_halos": Column(stats["n_halos"], "1", "distinct haloes with a distinct main progenitor per bin of the "
                                                 "midpoint mass sqrt(M M_progenitor)"),
        "mean_mass": Column(stats["mean_mass"], "Msun/h", f"mean midpoint M_{mdef} {f}"),
        "mean_dlnm": Column(stats["mean_dlnm"], "1", f"mean of ln(M / M_progenitor) {f}"),
        "err_mean_dlnm": Column(stats["err_mean_dlnm"], "1", "error of the mean of ln(M / M_progenitor)"),
        "sigma_dlnm": Column(stats["sigma_dlnm"], "1", "scatter of ln(M / M_progenitor), mass noise included"),
        "mean_dm": Column(stats["mean_dm"], "Msun/h", f"mean of M - M_progenitor {f}"),
        "err_mean_dm": Column(stats["err_mean_dm"], "Msun/h", "error of the mean of M - M_progenitor"),
        "sigma_dm": Column(stats["sigma_dm"], "Msun/h", "scatter of M - M_progenitor, mass noise included"),
        "n_halos_final": Column(stats["n_halos_final"], "1", "the same haloes per bin of M at the output"),
        "mean_dlnm_final": Column(stats["mean_dlnm_final"], "1",
                                  "mean of ln(M / M_progenitor) in bins of M at the output (raised by the noise)"),
        "n_halos_initial": Column(stats["n_halos_initial"], "1", "the same haloes per bin of M_progenitor"),
        "mean_dlnm_initial": Column(stats["mean_dlnm_initial"], "1",
                                    "mean of ln(M / M_progenitor) in bins of M_progenitor (lowered by the noise)"),
        "n_no_progenitor": Column(stats["n_no_progenitor"], "1",
                                  "distinct haloes without a progenitor, per bin of M at the output"),
        "n_sub_progenitor": Column(stats["n_sub_progenitor"], "1",
                                   "distinct haloes whose main progenitor is a subhalo, per bin of M at the output"),
    }, {"mass_definition": mdef, "estimator": ESTIMATOR, "a_previous": float(a_previous),
        "dlna": float(np.log(a / a_previous)), "dt_gyr": dt, "particle_mass": float(particle_mass), "min_haloes": 1})


def dyn_statistics(m, signed_prog, dlna, m_min, edges=MASS_EDGES, gamma_edges=GAMMA_EDGES,
                   min_haloes=MIN_HALOES_DYN):
    """Return the statistics of Gamma_dyn of distinct haloes, per bin of their mass.

    Parameters
    ----------
    m : numpy.ndarray
        M_200m of the distinct haloes of the output, in Msun/h.
    signed_prog : numpy.ndarray
        M_200m of their main progenitors one crossing time before, negative for a subhalo, NaN without one.
    dlna : float
        ln(a / a_previous) between the two outputs.
    m_min : float
        Smallest mass of a halo, in Msun/h; ``counts_min`` also asks it of the progenitor.
    """
    m, p = np.asarray(m, float), np.asarray(signed_prog, float)
    nb = len(edges) - 1
    big = m >= m_min
    none, sub = big & np.isnan(p), big & (p < 0)
    ok = big & (p > 0)
    below = ok & (p < m_min)
    wm = _which(m, edges)
    out = {k: np.bincount(wm[s & (wm >= 0)], minlength=nb).astype(np.int64)
           for k, s in (("n_no_progenitor", none), ("n_sub_progenitor", sub), ("n_below_min", below))}
    gamma = np.log(m[ok] / p[ok]) / dlna
    w = wm[ok]
    out["n_halos"], out["mean_gamma"], _, out["sigma_gamma"] = _moments(gamma, w, nb)
    out["mean_mass"] = _moments(m[ok], w, nb)[1]
    for k in ("gamma16", "gamma50", "gamma84"):
        out[k] = np.full(nb, np.nan)
    for b in np.flatnonzero(out["n_halos"] >= min_haloes):
        out["gamma16"][b], out["gamma50"][b], out["gamma84"][b] = np.percentile(gamma[w == b], [16, 50, 84])
    few = out["n_halos"] < min_haloes
    out["mean_gamma"][few] = out["sigma_gamma"][few] = np.nan
    out["counts"], out["n_clipped"] = _histogram(gamma, w, nb, gamma_edges)
    large = p[ok] >= m_min
    out["counts_min"], _ = _histogram(gamma[large], w[large], nb, gamma_edges)
    return out


def _histogram(gamma, which, nb, gamma_edges):
    """Return N(mass bin, Gamma) and the number of values of `gamma` outside `gamma_edges`, which go to the first
    and last bins."""
    inside = which >= 0
    g, ng = gamma[inside], len(gamma_edges) - 1
    clipped = int(((g < gamma_edges[0]) | (g >= gamma_edges[-1])).sum())
    flat = which[inside] * ng + np.clip(np.digitize(g, gamma_edges) - 1, 0, ng - 1)
    return np.bincount(flat, minlength=nb * ng).reshape(nb, ng).astype(np.int32), clipped


def dyn_group(mdef, stats, *, a, a_previous, output_previous, omega_m, h, particle_mass, edges=MASS_EDGES,
              gamma_edges=GAMMA_EDGES, min_particles=MIN_PARTICLES_DYN, min_haloes=MIN_HALOES_DYN):
    """Return the product group ``accretion_dyn/<mdef>`` of :func:`dyn_statistics`."""
    t_dyn = float(crossing_time(a, omega_m, h))
    dt = float(cosmology.cosmic_time(a, omega_m, h) - cosmology.cosmic_time(a_previous, omega_m, h))
    sel = "distinct haloes above min_particles"
    return Group(f"accretion_dyn/{mdef}", {
        "mass_edges": Column(np.asarray(edges, float), "Msun/h", f"bin edges in M_{mdef} at the output"),
        "gamma_edges": Column(np.asarray(gamma_edges, float), "1", "bin edges in Gamma_dyn"),
        "counts": Column(stats["counts"], "1", f"haloes per bin of M_{mdef} and Gamma_dyn; Gamma_dyn outside the "
                                               "edges is counted in the first and last bins"),
        "counts_min": Column(stats["counts_min"], "1", "the same for the haloes whose progenitor is above "
                                                       "min_particles (Bera & Diemer 2026)"),
        "n_halos": Column(stats["n_halos"], "1", f"{sel} with a distinct progenitor"),
        "mean_mass": Column(stats["mean_mass"], "Msun/h", f"mean M_{mdef} of these haloes"),
        "gamma16": Column(stats["gamma16"], "1", "16th percentile of Gamma_dyn"),
        "gamma50": Column(stats["gamma50"], "1", "median of Gamma_dyn"),
        "gamma84": Column(stats["gamma84"], "1", "84th percentile of Gamma_dyn"),
        "mean_gamma": Column(stats["mean_gamma"], "1", "mean of Gamma_dyn"),
        "sigma_gamma": Column(stats["sigma_gamma"], "1", "scatter of Gamma_dyn"),
        "n_no_progenitor": Column(stats["n_no_progenitor"], "1", f"{sel} whose main branch ends before"),
        "n_sub_progenitor": Column(stats["n_sub_progenitor"], "1", f"{sel} whose progenitor was a subhalo"),
        "n_below_min": Column(stats["n_below_min"], "1", "those of n_halos whose progenitor is below min_particles"),
    }, {"mass_definition": mdef, "estimator": ESTIMATOR_DYN, "output_previous": int(output_previous),
        "a_previous": float(a_previous), "dlna": float(np.log(a / a_previous)), "t_dyn_gyr": t_dyn,
        "lag_over_t_dyn": dt / t_dyn, "min_particles": int(min_particles), "min_haloes": int(min_haloes),
        "particle_mass": float(particle_mass), "n_clipped": int(stats["n_clipped"])})


def groups(cur, prev, desc, *, omega_m, h, particle_mass):
    """Return the accretion groups of the output of `cur` and what the ledger records of them.

    `cur` leaves with the history of its main branches (:func:`advance`).

    Parameters
    ----------
    cur : State
        The haloes of the output, without history.
    prev : State or None
        The haloes of the output before, with their history; None when the output is not linked to it.
    desc : numpy.ndarray or None
        ``DescID`` of the haloes of `prev`, in their order.
    omega_m, h : float
        Cosmology of the run, for the cosmic time and the crossing time.
    particle_mass : float
        Particle mass, in Msun/h.
    """
    out, info = [], {}
    if prev is None:
        return out, info
    prog = main_progenitors(desc, prev.mass[:, 0], cur.id)
    advance(prev, prog, cur, omega_m, h)
    host = cur.host
    has = prog[host] >= 0
    safe = np.where(has, prog[host], 0)
    prog_host = has & prev.host[safe] if len(prev.id) else np.zeros(int(host.sum()), bool)
    for i, mdef in enumerate(MASS_DEFINITIONS):
        m_prog = np.where(has, prev.mass[safe, i], np.nan) if len(prev.id) else np.full(int(host.sum()), np.nan)
        st = interval_statistics(cur.mass[host, i], m_prog, prog_host)
        out.append(interval_group(mdef, st, a=cur.a, a_previous=prev.a, omega_m=omega_m, h=h,
                                  particle_mass=particle_mass))
    info["accretion_linked"] = int(has.sum())
    j = lag_column(cur.a, cur.a_history, omega_m, h)
    if j is not None:
        a_j = float(cur.a_history[j])
        st = dyn_statistics(cur.mass[host, I200M], cur.history[host, j], np.log(cur.a / a_j),
                            MIN_PARTICLES_DYN * particle_mass)
        out.append(dyn_group("200m", st, a=cur.a, a_previous=a_j, output_previous=int(cur.outputs[j]),
                             omega_m=omega_m, h=h, particle_mass=particle_mass))
        info["accretion_dyn_output"] = int(cur.outputs[j])
    return out, info


LINK_COLUMNS = ("ID", "DescID")
STATE_COLUMNS = ("ID", "DescID", "Mvir", "M200b", "M200c", "M500c", "Rvir", "X", "Y", "Z")
"""The columns of a catalogue that its state and its links need."""


def catalogue_state(path, output, box):
    """Return the state, without history, of the catalogue at `path` and the ``DescID`` of its haloes."""
    cat = rockstar.read(path, STATE_COLUMNS)
    pos = np.mod(np.stack([cat["X"], cat["Y"], cat["Z"]], axis=1), box)
    up = rockstar.ultimate_hosts(pos, 1e-3 * cat["Rvir"], cat["Mvir"], box)
    return State.from_catalogue(cat, up, output, rockstar.scale_factor(path)), cat["DescID"].astype(np.int64)


def previous_state(previous, directory, output, box):
    """Return (state, ``DescID``, reason) of the output before `output`, whose catalogue with descendants is
    `previous`.

    The state is that of ``mainbranch_<NNN>.h5`` in `directory`, with its history, and only the identifiers and
    descendants of the catalogue are read.
    When the file is missing or does not hold the haloes of the catalogue, the state is made from the catalogue,
    the history starts again and `reason` says why; it is None otherwise.
    Without a descendant in the catalogue (Rockstar ran unlinked), the state is None.
    """
    path = state_path(directory, output - 1)
    reason = f"no state of output {output - 1}"
    if path.exists():
        st = State.read(path)
        links = rockstar.read(previous, LINK_COLUMNS)
        ids = links["ID"].astype(np.int64)
        order = np.argsort(ids, kind="stable")
        at = np.argsort(st.id, kind="stable")
        if len(ids) == len(st.id) and np.array_equal(ids[order], st.id[at]):
            desc = np.empty(len(ids), np.int64)
            desc[at] = links["DescID"].astype(np.int64)[order]
            return (st, desc, None) if (desc >= 0).any() or len(desc) == 0 else (None, None, None)
        reason = f"the haloes of out_{output - 1}.list are not those of its state"
    st, desc = catalogue_state(previous, output - 1, box)
    if len(desc) and not (desc >= 0).any():
        return None, None, None
    return st, desc, reason


@dataclass(frozen=True)
class Task:
    """What the analysis of an output needs for its accretion groups.

    `previous` is ``out_<k-1>.list`` with the descendants, None when Rockstar did not link the output to the one
    before; `directory` holds the state files; `h` is the Hubble parameter of the run.
    """

    output: int
    previous: Path | None
    directory: Path
    h: float


def run(task, cat, up, a, *, box, omega_m, particle_mass):
    """Return (groups, info) of the output of `task` and write its state file.

    `cat` is the catalogue of the output (:func:`~prod_dmo_nbody.io.rockstar.read`), `up`
    :func:`~prod_dmo_nbody.io.rockstar.ultimate_hosts` of it and `a` its scale factor.
    """
    t0 = time.time()
    cur = State.from_catalogue(cat, up, task.output, a)
    prev = desc = reason = None
    if task.previous is not None:
        prev, desc, reason = previous_state(task.previous, task.directory, task.output, box)
    out, info = groups(cur, prev, desc, omega_m=omega_m, h=task.h, particle_mass=particle_mass)
    if reason:
        info["accretion_history_reset"] = reason
    cur.write(state_path(task.directory, task.output))
    info.update(accretion_state_bytes=cur.nbytes, accretion_wall_s=time.time() - t0)
    return out, info


def catalogue_outputs(directory):
    """Return {output: path} of the catalogues ``out_<k>.list`` or ``out_<k>.list.gz`` in `directory`."""
    out = {}
    for p in Path(directory).glob("out_*.list*"):
        stem = p.name.removesuffix(".gz")
        if stem.endswith(".list") and stem[4:-5].isdigit():
            out[int(stem[4:-5])] = p
    return dict(sorted(out.items()))


def from_catalogues(directory, *, box, omega_m, h, particle_mass):
    """Yield (output, scale factor, groups, info) for every catalogue of `directory`, in order.

    The catalogues are those a run keeps, written with their descendants.
    An output whose catalogue before is missing or carries no descendant has no group, and the history starts
    again there.
    """
    prev = desc = None
    for k, path in catalogue_outputs(directory).items():
        cur, cur_desc = catalogue_state(path, k, box)
        linked = prev is not None and prev.output == k - 1 and (len(desc) == 0 or (desc >= 0).any())
        out, info = groups(cur, prev if linked else None, desc, omega_m=omega_m, h=h, particle_mass=particle_mass)
        info["accretion_state_bytes"] = cur.nbytes
        yield k, cur.a, out, info
        prev, desc = cur, cur_desc


def same_group(one, two):
    """Return True if two groups have the same path, attributes and datasets (NaN equal to NaN)."""
    if one.path != two.path or set(one.attrs) != set(two.attrs) or set(one.data) != set(two.data):
        return False
    if not all(np.array_equal(v, two.attrs[k]) for k, v in one.attrs.items()):
        return False
    return all(c.units == two.data[k].units
               and np.array_equal(c.data, two.data[k].data, equal_nan=np.asarray(c.data).dtype.kind in "fc")
               for k, c in one.data.items())


def backfill(ctx, force=False, dry_run=False):
    """Add the accretion groups to the product files of a finished run from its kept catalogues.

    Each product file is written again atomically with the groups of :func:`from_catalogues`; its size and sha256
    are updated in the ledger record of the output and in ``manifest.json``.
    A file whose accretion groups are already those of the catalogues is left as it is.

    Parameters
    ----------
    ctx : prod_dmo_nbody.stages.context.Context
        The run.
    force : bool
        Replace accretion groups that differ from those of the catalogues.
    dry_run : bool
        Write nothing.

    Returns
    -------
    dict
        {output: status}, with status ``added``, ``replaced``, ``same``, ``none`` (an output without group, such
        as the first) or ``no product file``.

    Raises
    ------
    RuntimeError
        For a run that keeps no catalogue, whose finalise stage is not done or without a catalogue on disk, and,
        without `force` or `dry_run`, for a product file that already holds accretion groups.
    """
    from prod_dmo_nbody.io import store
    from prod_dmo_nbody.io.atomic import write_json
    from prod_dmo_nbody.ledger import output_item
    from prod_dmo_nbody.stages.nbody import sha256

    lay = ctx.layout
    if not ctx.keep_catalogues:
        raise RuntimeError(f"run {ctx.id} keeps no catalogue: its accretion groups cannot be computed afterwards")
    state = ctx.ledger.state(ctx.id, "finalise")
    if state != "done":
        raise RuntimeError(f"run {ctx.id}: the finalise stage is {state}, not done, so its catalogues are not "
                           "all kept")
    if not catalogue_outputs(lay.catalogues):
        raise RuntimeError(f"run {ctx.id}: no catalogue in {lay.catalogues}")
    product = {k: lay.products / f"out_{k:03d}.h5" for k in catalogue_outputs(lay.catalogues)}
    if not (force or dry_run):
        for path in product.values():
            if path.exists():
                with h5py.File(path, "r") as f:
                    if "accretion" in f or "accretion_dyn" in f:
                        raise RuntimeError(f"run {ctx.id}: {path.name} already holds accretion groups; --force "
                                           "replaces those that differ")
    manifest_path = lay.run / "manifest.json"
    manifest = None
    if manifest_path.exists():
        import json

        manifest = json.loads(manifest_path.read_text())
    out = {}
    for k, _, new, info in from_catalogues(lay.catalogues, box=ctx.box, omega_m=ctx.cosmo["omega_m"],
                                           h=float(ctx.cosmo["h"]), particle_mass=ctx.particle_mass):
        path = product[k]
        if not path.exists():
            out[k] = "no product file"
            continue
        attrs, groups = store.read(path)
        mine = ("accretion", "accretion_dyn")
        old = [g for g in groups if g.path.split("/")[0] in mine]
        by = {g.path: g for g in old}
        if set(by) == {g.path for g in new} and all(same_group(by[g.path], g) for g in new):
            out[k] = "same" if new else "none"
            continue
        out[k] = "replaced" if old else "added"
        if dry_run:
            continue
        store.write(path, attrs, [g for g in groups if g.path.split("/")[0] not in mine] + new)
        size, digest = path.stat().st_size, sha256(path)
        if ctx.ledger.get(ctx.id, output_item(k)) is not None:
            ctx.ledger.annotate(ctx.id, output_item(k), product_bytes=size, sha256=digest,
                                accretion_backfill=ctx.code_version(), **info)
        if manifest is not None:
            manifest["files"][str(path.relative_to(lay.run))] = {"bytes": size, "sha256": digest}
    if manifest is not None and not dry_run and any(v in ("added", "replaced") for v in out.values()):
        write_json(manifest_path, manifest)
    return out
