"""Loaders of the products for emulator training: the tables of a release and the product files of a run.

* :func:`load_training_set` returns the rows of a release's table, cut in redshift and in particles per halo,
  as arrays shaped for ``emu_hmf``: ``theta`` of shape (n, 8) in the order of ``emu_hmf.box.PARAMS``, and
  ``sigma``, ``z`` and the measured multiplicity ``f`` of shape (n,), so that
  ``HmfCorrection().fsigma(sigma[i], theta[i], z[i])`` is compared with ``f[i]``;
* :func:`load_spectra` returns the matter or halo power spectra of a release on the k grid of emu_pk, cut at a multiple
  of the Nyquist frequency of each run's particles;
* :func:`ratio_pairs` pairs each run of a release with its twin at the Planck cosmology (the same geometry and
  phases), whose ratio cancels the resolution and the cosmic variance;
* :func:`stacked` returns the groups of one output from a release file of :mod:`prod_dmo_nbody.release`;
* :func:`run_products` returns the groups of one product file of a run.

A release is named by its version; without one, the latest in ``$PDN_DATA/releases`` is read.
"""

import json
from pathlib import Path

import h5py
import numpy as np

from prod_dmo_nbody.io import store
from prod_dmo_nbody.io.schema import MASS_DEFINITIONS
from prod_dmo_nbody.release import THETA, VERSION

PLANCK = "c00"
"""The cosmology every ratio box is paired with."""


def _data(data):
    if data is not None:
        return Path(data)
    from prod_dmo_nbody import site

    return site.resolve(strict=False).require("PDN_DATA")


def releases(data=None):
    """Return the versions of the releases in the data directory, oldest first."""
    root = _data(data) / "releases"
    found = [p.name for p in root.iterdir() if p.is_dir() and VERSION.match(p.name)] if root.is_dir() else []
    return sorted(found, key=lambda v: tuple(int(x) for x in v[1:].split(".")))


def release_dir(release=None, data=None):
    """Return the directory of release `release` (a version, or a path), the latest by default."""
    if release is not None and Path(release).is_dir():
        return Path(release)
    found = releases(data)
    if release is None:
        if not found:
            raise FileNotFoundError(f"no release in {_data(data) / 'releases'}")
        release = found[-1]
    path = _data(data) / "releases" / release
    if not path.is_dir():
        raise FileNotFoundError(f"release {release} is not in {path.parent} ({', '.join(found) or 'none'})")
    return path


def manifest(release=None, data=None):
    """Return the MANIFEST.json of a release."""
    return json.loads((release_dir(release, data) / "MANIFEST.json").read_text())


def load_training_set(kind="hmf", mdef="200m", zmax=2.0, min_particles=20, release=None, data=None):
    """Return the training rows of a release as a dict of arrays.

    Parameters
    ----------
    kind : str
        The table: ``hmf``, the multiplicity f(sigma) of the distinct haloes.
    mdef : str
        Mass definition: vir, 200m, 200c or 500c.
    zmax : float
        Largest redshift kept.
    min_particles : float
        Fewest particles at the mean mass of a bin (20 at M_min in the ratio boxes, 500 in the absolute ones).
    release : str, optional
        A version or the path of a release; the latest by default.

    Returns
    -------
    dict
        ``theta`` (n, 8) in the order of :data:`~prod_dmo_nbody.release.THETA`, and the columns of the table
        (``z``, ``sigma``, ``dlnsigma_dlnm``, ``nu``, ``f``, ``f_err``, ``mean_mass``, ``n_particles``, ``run``
        as str, ...) of shape (n,).
    """
    if kind != "hmf":
        raise ValueError(f"no training table {kind!r}: the releases hold hmf")
    if mdef not in MASS_DEFINITIONS:
        raise ValueError(f"mass definition {mdef!r} is not one of {', '.join(MASS_DEFINITIONS)}")
    path = release_dir(release, data) / f"hmf_{mdef}.h5"
    with h5py.File(path, "r") as f:
        cols = {k: f["table"][k][()] for k in f["table"]}
    keep = (cols["z"] <= zmax + 1e-9) & (cols["n_particles"] >= min_particles)
    out = {k: v[keep] for k, v in cols.items()}
    for k in ("run", "cosmology"):
        out[k] = out[k].astype(str)
    out["theta_columns"] = THETA
    return out


def load_spectra(kind="mm", mdef="200m", zmax=2.0, nyquist_factor=1.0, release=None, data=None):
    """Return the power spectra of a release on the k grid of emu_pk as a dict of arrays.

    Parameters
    ----------
    kind : str
        ``mm`` (matter), ``hm`` (halo-matter) or ``hh`` (halo-halo, shot noise not subtracted).
    mdef : str
        Mass definition of the halo bins (``hm``, ``hh``).
    zmax : float
        Largest redshift kept.
    nyquist_factor : float
        The power spectra are NaN beyond this multiple of the Nyquist frequency of the particles of each run; the matter
        power spectrum is stored to 4, the halo power spectra to 1.

    Returns
    -------
    dict
        ``k`` (411,) in h/Mpc; ``pk`` and ``n_modes`` (n, 411); ``theta`` (n, 8); ``z``, ``run``, ``output``,
        ``shot_noise``, ``k_nyquist_particles`` and, for the haloes, ``mass_lo``, ``mass_hi`` and ``n_halos`` (n,).
    """
    if kind not in ("mm", "hm", "hh"):
        raise ValueError(f"no spectrum {kind!r}: mm, hm or hh")
    if kind != "mm" and mdef not in MASS_DEFINITIONS:
        raise ValueError(f"mass definition {mdef!r} is not one of {', '.join(MASS_DEFINITIONS)}")
    name = "pk_mm" if kind == "mm" else f"pk_{kind}_{mdef}"
    with h5py.File(release_dir(release, data) / f"{name}.h5", "r") as f:
        cols = {k: f["table"][k][()] for k in f["table"]}
    k = cols.pop("k")
    keep = cols["z"] <= zmax + 1e-9
    out = {q: v[keep] for q, v in cols.items()}
    out["pk"] = np.where(k[None, :] <= nyquist_factor * out["k_nyquist_particles"][:, None], out["pk"], np.nan)
    for q in ("run", "cosmology"):
        out[q] = out[q].astype(str)
    out["k"] = k
    return out


def ratio_pairs(release=None, data=None):
    """Return (run, twin) for every run of a release whose twin at Planck, of the same geometry, is in it too."""
    runs = manifest(release, data)["runs"]
    planck = {(r["geometry"], r["code"], r["m_nu_eV"]): r["id"] for r in runs if r["cosmology"] == PLANCK}
    return [(r["id"], planck[key]) for r in runs
            if r["cosmology"] != PLANCK and (key := (r["geometry"], r["code"], r["m_nu_eV"])) in planck]


def stacked(fam, run, output, release=None, data=None):
    """Return {group path: ({dataset: array}, attrs)} of one output in the release file of family `fam`."""
    path = release_dir(release, data) / f"{fam}.h5"
    out = {}
    with h5py.File(path, "r") as f:
        base = f[f"{run}/out_{int(output):03d}"]

        def visit(name, obj):
            if isinstance(obj, h5py.Group) and any(isinstance(v, h5py.Dataset) for v in obj.values()):
                out[name] = ({k: v[()] for k, v in obj.items() if isinstance(v, h5py.Dataset)}, dict(obj.attrs))

        base.visititems(visit)
    return out


def run_products(run_id, output, data=None):
    """Return {group path: store.Group} of the product file of output `output` of a run."""
    path = _data(data) / "runs" / run_id / "products" / f"out_{int(output):03d}.h5"
    _, groups = store.read(path)
    return {g.path: g for g in groups}

