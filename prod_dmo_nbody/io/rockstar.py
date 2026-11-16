"""Rockstar's halo catalogues: reading the ``out_<k>.list`` of an output and flagging its distinct haloes.

Rockstar writes ``out_<k>.list`` (the merger catalogue, one line per halo) for every snapshot, whatever its
``OUTPUT_FORMAT``; the column names are on the first header line (``meta_io.c``, ``gen_merger_catalog``).
Masses are in Msun/h, ``Rvir`` and ``Rs`` in comoving kpc/h, positions in comoving Mpc/h and velocities in
physical km/s.
The masses at the four mass definitions of the products are the columns of :data:`MASS_COLUMNS`.
The catalogue holds hosts and subhaloes alike; :func:`flag_hosts` marks the distinct haloes with Rockstar's
own rule (a halo inside the virial radius of a more massive one is a subhalo), and :func:`ultimate_hosts` gives
each subhalo its distinct halo.
A catalogue may be gzipped (``out_<k>.list.gz``) once kept.
Ported from the feasibility study (``wp1feas/hlist.py``, ``wp1feas/halos.py``, ``wp1feas/products.py``).
"""

import gzip
import re
import warnings
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

MASS_COLUMNS = {"vir": "Mvir", "200m": "M200b", "200c": "M200c", "500c": "M500c"}
"""The column of each mass definition (Rockstar's ``200b`` is 200 times the mean matter density)."""

COLUMNS = ("ID", "DescID", "Mvir", "Mvir_all", "Vmax", "Vrms", "Rvir", "Rs", "Np", "X", "Y", "Z", "VX", "VY", "VZ",
           "M200b", "M200c", "M500c", "Spin", "spin_bullock", "Xoff", "Voff", "b_to_a", "c_to_a",
           "A[x]", "A[y]", "A[z]", "T/|U|")
"""The columns read by default."""


def out_list(outbase, k):
    """Return the catalogue of output `k` in `outbase`, plain or gzipped; raise FileNotFoundError if neither."""
    p = Path(outbase) / f"out_{int(k)}.list"
    for cand in (p, p.with_name(p.name + ".gz")):
        if cand.exists():
            return cand
    raise FileNotFoundError(f"no catalogue of output {k} in {outbase} (out_{int(k)}.list)")


def _open(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def columns(path):
    """Return the column names of a catalogue, from its first line, without a trailing ``(n)``."""
    with _open(path) as f:
        head = f.readline().lstrip("#").split()
    return [re.sub(r"\(\d+\)$", "", h) for h in head]


def scale_factor(path):
    """Return the scale factor written in a catalogue's header (``#a = ...``)."""
    with _open(path) as f:
        for line in f:
            if not line.startswith("#"):
                break
            m = re.match(r"#a\s*=\s*([0-9.eE+-]+)", line)
            if m:
                return float(m.group(1))
    raise ValueError(f"{path}: no '#a = ' line in the header")


def read(path, names=COLUMNS):
    """Return the requested columns of a catalogue as a dictionary of arrays; raise KeyError naming a missing one."""
    cols = columns(path)
    missing = [n for n in names if n not in cols]
    if missing:
        raise KeyError(f"{path}: no column {', '.join(missing)}")
    with warnings.catch_warnings():  # a catalogue without haloes (early outputs, small boxes) is valid
        warnings.filterwarnings("ignore", message="loadtxt: input contained no data")
        data = np.loadtxt(path, comments="#", usecols=[cols.index(n) for n in names], ndmin=2)
    return {n: np.ascontiguousarray(data[:, i]) for i, n in enumerate(names)}


def flag_hosts(pos, rvir, mass, box):
    """Return True for the distinct haloes: those whose centre lies within the virial radius of no more massive halo.

    Parameters
    ----------
    pos : numpy.ndarray
        Centres, shape (n, 3), in comoving Mpc/h.
    rvir : numpy.ndarray
        Virial radii, in comoving Mpc/h (Rockstar's ``Rvir`` / 1000).
    mass : numpy.ndarray
        Virial masses, in Msun/h; ties are broken by the order of the catalogue.
    box : float
        Side of the periodic box, in Mpc/h.
    """
    n = len(mass)
    host = np.ones(n, dtype=bool)
    if n == 0:
        return host
    order = np.argsort(-np.asarray(mass), kind="stable")
    rank = np.empty(n, dtype=np.int64)
    rank[order] = np.arange(n)
    tree = cKDTree(np.mod(pos, box), boxsize=box)
    for i, near in zip(range(n), tree.query_ball_point(np.mod(pos, box), np.asarray(rvir)), strict=True):
        near = np.asarray(near, dtype=np.int64)
        host[near[rank[near] > rank[i]]] = False
    return host


def ultimate_hosts(pos, rvir, mass, box):
    """Return the index of the distinct halo that holds each halo, -1 for a distinct halo.

    Going down in mass, a halo not yet inside a more massive one is distinct; the haloes inside its virial radius
    not yet assigned take its distinct halo (itself if it is distinct).
    The distinct haloes are those of :func:`flag_hosts`; the arguments are the same.
    """
    n = len(mass)
    up = np.full(n, -2, dtype=np.int64)
    if n == 0:
        return up
    order = np.argsort(-np.asarray(mass), kind="stable")
    rank = np.empty(n, dtype=np.int64)
    rank[order] = np.arange(n)
    wrapped = np.mod(pos, box)
    tree = cKDTree(wrapped, boxsize=box)
    for i, near in zip(order, tree.query_ball_point(wrapped[order], np.asarray(rvir)[order]), strict=True):
        if up[i] == -2:
            up[i] = -1
        root = i if up[i] == -1 else up[i]
        near = np.asarray(near, dtype=np.int64)
        near = near[(rank[near] > rank[i]) & (up[near] == -2)]
        up[near] = root
    return up


def masses(cat, mdef):
    """Return the masses at mass definition `mdef` (Msun/h) of a catalogue read by :func:`read`."""
    if mdef not in MASS_COLUMNS:
        raise ValueError(f"unknown mass definition {mdef!r}: one of {', '.join(MASS_COLUMNS)}")
    return cat[MASS_COLUMNS[mdef]]


def write_out_list(path, a, cat):
    """Write a catalogue in Rockstar's format with the columns of `cat` (the fake codes and the tests).

    The header has the column names and ``#a = <a>``; every column of :data:`COLUMNS` must be present.
    """
    n = len(cat["ID"])
    with open(path, "w") as f:
        f.write("#" + " ".join(COLUMNS) + "\n")
        f.write(f"#a = {a:.6f}\n")
        for i in range(n):
            f.write(" ".join(f"{cat[c][i]:.6g}" for c in COLUMNS) + "\n")
    return Path(path)
