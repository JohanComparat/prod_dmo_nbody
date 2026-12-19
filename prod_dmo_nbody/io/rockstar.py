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

import numba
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


def header_lines(path):
    """Return the number of lines of the header of a catalogue (those starting with ``#``) and its first data line
    ('' if none)."""
    n = 0
    with _open(path) as f:
        for line in f:
            if not line.startswith("#"):
                return n, line
            n += 1
    return n, ""


def read(path, names=COLUMNS):
    """Return the requested columns of a catalogue as a dictionary of float64 arrays; raise KeyError naming a missing
    one.

    The lines are parsed by pyarrow's multithreaded CSV reader, the columns separated by one space as Rockstar writes
    them; its values equal those of ``numpy.loadtxt`` bit for bit (both round correctly).
    A catalogue whose first line does not split by single spaces into the columns of its header, or in which pyarrow
    finds an empty field, is read by ``numpy.loadtxt``, as is one without haloes.
    """
    cols = columns(path)
    missing = [n for n in names if n not in cols]
    if missing:
        raise KeyError(f"{path}: no column {', '.join(missing)}")
    idx = [cols.index(n) for n in names]
    skip, first = header_lines(path)
    data = None
    if first and len(first.rstrip("\r\n").rstrip(" ").split(" ")) == len(cols):
        data = _read_arrow(path, idx, skip)
    if data is None:
        with warnings.catch_warnings():  # a catalogue without haloes (early outputs, small boxes) is valid
            warnings.filterwarnings("ignore", message="loadtxt: input contained no data")
            table = np.loadtxt(path, comments="#", usecols=idx, ndmin=2)
        data = [table[:, i] for i in range(len(idx))]
    return {n: np.ascontiguousarray(d, dtype=np.float64) for n, d in zip(names, data, strict=True)}


def _read_arrow(path, idx, skip):
    """Return the columns `idx` of a catalogue read by pyarrow, skipping its `skip` header lines; None if pyarrow
    cannot split it or finds an empty field."""
    import pyarrow as pa
    import pyarrow.csv as pc

    names = [f"f{i}" for i in idx]
    try:
        table = pc.read_csv(path, read_options=pc.ReadOptions(skip_rows=skip, autogenerate_column_names=True),
                            parse_options=pc.ParseOptions(delimiter=" "),
                            convert_options=pc.ConvertOptions(include_columns=names,
                                                              column_types={n: pa.float64() for n in names}))
    except (pa.ArrowInvalid, KeyError):  # a line with another number of columns
        return None
    if any(table.column(n).null_count for n in names):
        return None
    return [table.column(n).to_numpy() for n in names]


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


CELLS_MAX = 256
"""Most cells per side of the cell list of :func:`ultimate_hosts` (a start index per cell: 134 MB at 256^3)."""
CELL_RADII = 2.0
"""Side of a cell of :func:`ultimate_hosts` in median virial radii, unless :data:`CELLS_MAX` makes it larger."""
CELL_MARGIN = 1e-9
"""Margin of the cells searched around a halo, in units of the box side: wider than any rounding of a cell index."""


def ultimate_hosts(pos, rvir, mass, box):
    """Return the index of the distinct halo that holds each halo, -1 for a distinct halo.

    Going down in mass, a halo not yet inside a more massive one is distinct; the haloes inside its virial radius
    not yet assigned take its distinct halo (itself if it is distinct).
    The distinct haloes are those of :func:`flag_hosts`; the arguments are the same.

    The neighbours come from a periodic cell list in numba (:func:`_ultimate`), the haloes stored in the order of
    their cells, with the distance arithmetic of scipy's ``cKDTree.query_ball_point`` (the wrapped difference of
    each axis, squared and summed in axis order, kept if at most the squared radius), so that the result is that of
    a loop over ``query_ball_point``, index for index (``tests/test_halo_products.py``).
    """
    n = len(mass)
    up = np.full(n, -2, dtype=np.int64)
    if n == 0:
        return up
    order = np.argsort(-np.asarray(mass), kind="stable")
    rank = np.empty(n, dtype=np.int64)
    rank[order] = np.arange(n)
    wrapped = np.ascontiguousarray(np.mod(pos, box), dtype=np.float64)
    rvir = np.ascontiguousarray(rvir, dtype=np.float64)
    side = max(CELL_RADII * float(np.median(rvir)), box / CELLS_MAX)
    nc = max(1, min(CELLS_MAX, int(box / side))) if side > 0 else 1
    cell = np.minimum((wrapped * (nc / box)).astype(np.int64), nc - 1)
    flat = (cell[:, 0] * nc + cell[:, 1]) * nc + cell[:, 2]
    members = np.argsort(flat, kind="stable")
    start = np.zeros(nc**3 + 1, dtype=np.int64)
    np.cumsum(np.bincount(flat, minlength=nc**3), out=start[1:])
    where = np.empty(n, dtype=np.int64)
    where[members] = np.arange(n)
    in_cells = np.full(n, -2, dtype=np.int64)
    _ultimate(np.ascontiguousarray(wrapped[members]), rvir, order, where, np.ascontiguousarray(rank[members]),
              float(box), nc, start, CELL_MARGIN * float(box), in_cells)
    up[members] = in_cells
    return up


@numba.njit(cache=True)
def _wrap(d, half, full):
    """scipy's ``wrap_distance`` of ``cKDTree`` with a periodic box."""
    if d < -half:
        return d + full
    if d > half:
        return d - full
    return d


@numba.njit(cache=True)
def _ultimate(pos, r, order, where, rank, box, nc, start, margin, up):
    """Fill `up` going down the haloes in `order` (see :func:`ultimate_hosts`).

    `pos`, `rank` and `up` are in the order of the cells (halo i at `where`[i]); `up` holds catalogue indices.
    The cells searched reach `margin` beyond the radius, so that no halo within it is missed by the rounding of a
    cell index.
    """
    half, c = 0.5 * box, box / nc
    lo = np.empty(3, np.int64)
    span = np.empty(3, np.int64)
    for t in range(order.shape[0]):
        i = order[t]
        q = where[i]
        if up[q] == -2:
            up[q] = -1
        root = i if up[q] == -1 else up[q]
        ri = r[i]
        ub = ri * ri
        for a in range(3):
            first = int(np.floor((pos[q, a] - ri - margin) / c))
            last = int(np.floor((pos[q, a] + ri + margin) / c))
            if last - first + 1 >= nc:
                first, last = 0, nc - 1
            lo[a], span[a] = first, last - first + 1
        for ax in range(span[0]):
            cx = (lo[0] + ax) % nc
            for ay in range(span[1]):
                cy = (lo[1] + ay) % nc
                for az in range(span[2]):
                    cz = (lo[2] + az) % nc
                    cell = (cx * nc + cy) * nc + cz
                    for p in range(start[cell], start[cell + 1]):
                        if rank[p] <= t or up[p] != -2:
                            continue
                        dd = _wrap(pos[p, 0] - pos[q, 0], half, box)
                        d = dd * dd
                        if d > ub:
                            continue
                        dd = _wrap(pos[p, 1] - pos[q, 1], half, box)
                        d += dd * dd
                        if d > ub:
                            continue
                        dd = _wrap(pos[p, 2] - pos[q, 2], half, box)
                        d += dd * dd
                        if d <= ub:
                            up[p] = root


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
