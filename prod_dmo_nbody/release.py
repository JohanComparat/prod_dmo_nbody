"""Releases: the products of the finished runs, gathered into the tables the emulators are trained on.

``prod-dmo-nbody release build v<MAJOR>.<MINOR>`` reads the product files of every run of the suite whose
finalise stage is done (or of one stage of the suite) and writes ``$PDN_DATA/releases/v<MAJOR>.<MINOR>/``:

* ``hmf_<mdef>.h5``: the halo mass function as one flat table (group ``table``), one row per run, output and
  mass bin holding haloes, with the cosmology vector :data:`THETA` in the column order of ``emu_hmf.box.PARAMS``,
  sigma(M) and dln sigma / dln M of the cb field at the output, the peak height nu = delta_c / sigma, the mean
  density of the cb field, the multiplicity f(sigma) = (dn/dln M) (M / rho_cb) / abs(dln sigma / dln M) with its
  Poisson error, and the particles per halo at the bin's mean mass, so that a resolution cut is made at load
  time; the per-output groups follow, as in the other files;
* ``pk_mm.h5``, ``pk_hm_<mdef>.h5`` and ``pk_hh_<mdef>.h5``: the power spectra as one table each (group ``table``), one
  row per run and output (and mass bin, for the haloes), on the k grid of emu_pk (:func:`k_grid`, 411 nodes from
  1e-4 to 300 h/Mpc), each node the mode-weighted mean of the shells between it and its neighbours and NaN without
  one, with the Nyquist frequency of the particles of the run, so that a loader cuts at a multiple of it;
  the per-output groups follow, with the shells as measured;
* one file per family of the other product groups (:func:`family`):
  ``bias_<mdef>.h5``, ``conc_<mdef>.h5``, ``accretion_<mdef>.h5``, ``accretion_dyn_200m.h5``, ``bnl_<mdef>.h5``,
  ``bnl_sigma.h5``, ``profiles_200m.h5``, ``halotable.h5``, ``halostats.h5``, ``subhalos.h5`` and
  ``alignments.h5``, each holding the groups of every run
  and output as ``/<run>/out_<NNN>/<group path>``, datasets and attributes as in the product files;
* ``cosmologies.csv`` (the cosmologies and their vector :data:`THETA`), ``outputs.csv`` (run, output, a, z and the
  sha256 of each product file), ``MANIFEST.json`` (the runs, the sha256 of every input and output file, the code
  version and the suite's sha256) and ``README.md``.

The matter and halo modes (``spectra/modes``, ``halostats/modes``) are left out (:data:`EXCLUDED`): they are
the largest groups and no emulator is trained on them.
A release is built from the product files alone, and the same products give files with the same bytes; it is
written to a temporary directory and renamed, and an existing release is never replaced.
sigma(M) is that of the linear power spectrum of the setup stage, the power spectrum of the cb field in the runs without
massive neutrinos, which are the only runs built so far (the PKDGRAV3 runs come with phase P5).
"""

import csv
import hashlib
import io
import json
import re
import shutil
import time
from pathlib import Path

import h5py
import numpy as np

from prod_dmo_nbody import __version__, cosmology, linear, provenance
from prod_dmo_nbody.io import store
from prod_dmo_nbody.io.atomic import write_json, write_text
from prod_dmo_nbody.ledger import Ledger
from prod_dmo_nbody.suite import spec

FORMAT = "prod_dmo_nbody.release/1"
THETA = ("Omegab", "Omegam", "H0", "ns", "A", "w", "wa", "mnu")
"""The cosmology vector of a row, in the order and with the names of ``emu_hmf.box.PARAMS``: Omega_b, Omega_m,
H0 (km/s/Mpc), n_s, 10^9 A_s, w0, wa and the sum of the neutrino masses (eV)."""
DELTA_C = 1.686
"""The linear collapse threshold of the peak height nu = delta_c / sigma(M)."""
EXCLUDED = ("spectra/modes", "halostats/modes")
"""Product groups left out of a release."""
VERSION = re.compile(r"^v\d+\.\d+$")
K_GRID = (1e-4, 300.0, 411)
"""The k grid of emu_pk, in h/Mpc: ``emu_pk.grid.K_MIN``, ``K_MAX`` and ``N_K`` (a contract test compares them)."""
DLNM = 1e-3
"""Half step in ln M of the centred difference giving dln sigma / dln M."""


class ReleaseError(RuntimeError):
    """A release was not built, and why."""


def k_grid():
    """Return the k grid of emu_pk: :data:`K_GRID` nodes spaced evenly in ln k, in h/Mpc."""
    return np.logspace(np.log10(K_GRID[0]), np.log10(K_GRID[1]), K_GRID[2])


def rebin(k, pk, n_modes, grid=None):
    """Return (P, modes) on the nodes of `grid` (:func:`k_grid` by default): the mode-weighted mean of the shells
    whose k lies between the geometric midpoints around each node, NaN at a node without a shell.

    `pk` is one power spectrum (n_shells,) or several (n, n_shells); a power spectrum of NaN stays NaN.
    """
    grid = k_grid() if grid is None else np.asarray(grid)
    lg = np.log(grid)
    edges = np.exp(np.concatenate([[1.5 * lg[0] - 0.5 * lg[1]], 0.5 * (lg[1:] + lg[:-1]),
                                   [1.5 * lg[-1] - 0.5 * lg[-2]]]))
    idx = np.digitize(k, edges) - 1
    ok = (idx >= 0) & (idx < len(grid))
    n = np.bincount(idx[ok], weights=n_modes[ok], minlength=len(grid))
    pk2 = np.atleast_2d(pk)
    s = np.zeros((len(pk2), len(grid)))
    for i, row in enumerate(pk2):
        s[i] = np.bincount(idx[ok], weights=n_modes[ok] * row[ok], minlength=len(grid))
    with np.errstate(invalid="ignore", divide="ignore"):
        out = np.where(n > 0, s / n, np.nan)
    return (out[0] if np.ndim(pk) == 1 else out), n


def spectrum_rows(run, cosmo, output, a, group, k_nyq):
    """Return the rows of the table of a ``spectra/mm``, ``spectra/hm/<mdef>``, ``spectra/hh/<mdef>``,
    ``spectra/hm_thr/<mdef>`` or ``spectra/hh_thr/<mdef>`` group (``mass_min`` for a threshold sample)."""
    d = {k: v.data for k, v in group.data.items()}
    pk, n = rebin(d["k"], d["pk"], d["n_modes"])
    rows = 1 if pk.ndim == 1 else len(pk)
    out = {"run": np.full(rows, run.encode(), "S32"), "cosmology": np.full(rows, cosmo["id"].encode(), "S8"),
           "output": np.full(rows, output, np.int32), "a": np.full(rows, a), "z": np.full(rows, 1.0 / a - 1.0),
           "theta": np.tile(theta(cosmo), (rows, 1)), "pk": np.atleast_2d(pk), "n_modes": np.tile(n, (rows, 1)),
           "kmax": np.full(rows, float(group.attrs["kmax"])), "k_nyquist_particles": np.full(rows, k_nyq)}
    if pk.ndim == 1:
        out["shot_noise"] = np.full(rows, float(group.attrs["shot_noise"]))
    elif "mass_min" in d:
        out.update(mass_min=d["mass_min"], n_halos=d["n_halos"], shot_noise=d["shot_noise"])
    else:
        out.update(mass_lo=d["mass_edges"][:-1], mass_hi=d["mass_edges"][1:], n_halos=d["n_halos"],
                   shot_noise=d["shot_noise"])
    return out


def family(path):
    """Return the release file (without ``.h5``) that holds the product group `path`, or None if it is excluded."""
    if path in EXCLUDED:
        return None
    parts = path.split("/")
    if parts[0] == "spectra":
        return "_".join(["pk", *parts[1:]])
    if parts[0] in ("hmf", "bias", "conc", "bnl", "profiles", "accretion", "accretion_dyn"):
        return f"{parts[0]}_{parts[1]}"
    return parts[0]


def theta(cosmo):
    """Return the vector :data:`THETA` of a cosmology of the suite."""
    return np.array([cosmo["omega_b"], cosmo["omega_m"], 100.0 * cosmo["h"], cosmo["n_s"], cosmo["A_s_1e9"],
                     cosmo["w0"], cosmo["wa"], cosmo["m_nu_eV"]])


def omega_cb(cosmo):
    """Return Omega_cb = Omega_m - Omega_nu, with Omega_nu h^2 = sum m_nu / 93.14 eV."""
    return cosmo["omega_m"] - cosmo["m_nu_eV"] / (93.14 * cosmo["h"] ** 2)


def sigma_and_slope(k, pk, m, a, omega_m, rho):
    """Return sigma(M) and dln sigma / dln M at scale factor `a`, for masses `m` (Msun/h) of mean density `rho`.

    `k` and `pk` are the linear power spectrum at z = 0 (h/Mpc, (Mpc/h)^3), grown with the growth factor of
    :func:`prod_dmo_nbody.cosmology.growth_factor`.
    """
    def sig(mm):
        return linear.sigma_r(k, pk, (3.0 * mm / (4.0 * np.pi * rho)) ** (1.0 / 3.0))

    m = np.asarray(m, float)
    d = float(cosmology.growth_factor(a, omega_m))
    slope = (np.log(sig(m * np.exp(DLNM))) - np.log(sig(m * np.exp(-DLNM)))) / (2.0 * DLNM)
    return d * sig(m), slope


def hmf_rows(run, cosmo, output, a, group, plin):
    """Return the rows (a dict of arrays) of the HMF table for one ``hmf/<mdef>`` group of one output."""
    d = {k: v.data for k, v in group.data.items()}
    keep = d["counts"] > 0
    m = d["mean_mass"][keep]
    rho = cosmology.rho_m(omega_cb(cosmo))
    sigma, slope = sigma_and_slope(*plin, m, a, cosmo["omega_m"], rho)
    f = d["dndlnm"][keep] * m / rho / np.abs(slope)
    n = int(keep.sum())
    pm = float(group.attrs["particle_mass"])
    return {"run": np.full(n, run.encode(), "S32"), "cosmology": np.full(n, cosmo["id"].encode(), "S8"),
            "output": np.full(n, output, np.int32), "a": np.full(n, a), "z": np.full(n, 1.0 / a - 1.0),
            "theta": np.tile(theta(cosmo), (n, 1)), "mass_lo": d["mass_edges"][:-1][keep],
            "mass_hi": d["mass_edges"][1:][keep], "mean_mass": m, "counts": d["counts"][keep],
            "n_particles": m / pm, "dndlnm": d["dndlnm"][keep], "dndlnm_err": d["dndlnm_err"][keep],
            "sigma": sigma, "dlnsigma_dlnm": slope, "nu": DELTA_C / sigma, "rho_cb": np.full(n, rho), "f": f,
            "f_err": f * d["dndlnm_err"][keep] / d["dndlnm"][keep], "volume": np.full(n, float(group.attrs["volume"])),
            "particle_mass": np.full(n, pm)}


UNITS = {"pk": "(Mpc/h)^3", "n_modes": "1", "kmax": "h/Mpc", "k_nyquist_particles": "h/Mpc",
         "shot_noise": "(Mpc/h)^3", "n_halos": "1", "k": "h/Mpc", "a": "1", "z": "1", "theta": ",".join(THETA),
         "mass_lo": "Msun/h", "mass_min": "Msun/h", "mass_hi": "Msun/h", "mean_mass": "Msun/h",
         "counts": "1", "n_particles": "1", "dndlnm": "(Mpc/h)^-3", "dndlnm_err": "(Mpc/h)^-3", "sigma": "1",
         "dlnsigma_dlnm": "1", "nu": "1", "rho_cb": "Msun/h / (Mpc/h)^3", "f": "1", "f_err": "1",
         "volume": "(Mpc/h)^3", "particle_mass": "Msun/h", "output": "1", "run": "", "cosmology": ""}
"""Units of the columns of the tables."""


def _group(parent, name):
    """Create a group without modification times, so that the same content gives the same bytes."""
    gcpl = h5py.h5p.create(h5py.h5p.GROUP_CREATE)
    gcpl.set_obj_track_times(False)
    return h5py.Group(h5py.h5g.create(parent.id, name.encode(), gcpl=gcpl))


def _path(root, path):
    g = root
    for part in path.split("/"):
        g = g[part] if part in g else _group(g, part)
    return g


def _attrs(h, attrs):
    for k in sorted(attrs):
        v = attrs[k]
        h.attrs[k] = np.asarray(v) if isinstance(v, list | tuple) else v


def write_family(path, name, entries, table=None):
    """Write one release file: `entries` is a list of (run, output, Group); `table` the columns of its table, if any.

    The file holds no version and no time, which MANIFEST.json holds, so that the same products give the same
    bytes.
    """
    with h5py.File(path, "w", track_order=False) as f:
        _attrs(f, {"format": FORMAT, "family": name})
        if table is not None:
            t = _group(f, "table")
            for col in sorted(table):
                ds = t.create_dataset(col, data=table[col], track_times=False)
                ds.attrs["units"] = UNITS[col]
        for run, output, group in entries:
            g = _path(f, f"{run}/out_{output:03d}/{group.path}")
            _attrs(g, group.attrs)
            for col in sorted(group.data):
                ds = g.create_dataset(col, data=group.data[col].data, track_times=False)
                ds.attrs["units"] = group.data[col].units


def sha256(path):
    """Return the sha256 of a file."""
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def finished_runs(suite, ledger, stage=None):
    """Return the runs of `suite` (of `stage` only, if given) whose finalise stage is done, in the suite's order."""
    return [r for r in suite["runs"] if (stage is None or r["stage"] == stage) and
            ledger.state(r["id"], "finalise") == "done"]


def _csv(rows, header):
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\n")
    w.writerow(header)
    w.writerows(rows)
    return buf.getvalue()


def build(version, data, suite_path=spec.DEFAULT_PATH, stage=None):
    """Build release `version` from the finished runs in the data directory `data`; return its directory.

    Raise ReleaseError if the version is malformed or exists, if no run is finished, if a product file differs
    from the sha256 its ledger record holds, or if a run has massive neutrinos.
    """
    if not VERSION.match(version):
        raise ReleaseError(f"release {version!r}: a version is v<MAJOR>.<MINOR>, for example v0.1")
    data = Path(data)
    dest = data / "releases" / version
    if dest.exists():
        raise ReleaseError(f"release {version} exists ({dest}); a release is never replaced")
    suite = spec.load(suite_path)
    ledger = Ledger(data / "ledger")
    runs = finished_runs(suite, ledger, stage)
    if not runs:
        raise ReleaseError(f"no run of {suite_path}{f' (stage {stage})' if stage else ''} has finished")
    cosmos = {c["id"]: c for c in suite["cosmologies"]}
    geoms = {g["name"]: g for g in suite["geometries"]}
    nu_runs = [r["id"] for r in runs if r["m_nu_eV"] > 0]
    if nu_runs:
        raise ReleaseError(f"runs with massive neutrinos ({', '.join(nu_runs)}) need sigma(M) of P_cb (phase P5)")
    families, tables, inputs, outputs = {}, {}, {}, []
    for r in runs:
        cosmo = cosmos[r["cosmology"]]
        lin = json.loads((data / "linear" / r["cosmology"] / "plin.json").read_text())
        plin = (np.asarray(lin["k"]), np.asarray(lin["pk"]))
        for k, rec in sorted(ledger.outputs(r["id"], "done").items()):
            path = data / "runs" / r["id"] / "products" / f"out_{k:03d}.h5"
            digest = sha256(path)
            if digest != rec["info"].get("sha256"):
                raise ReleaseError(f"{path} differs from the sha256 of its ledger record")
            inputs[str(path.relative_to(data))] = digest
            attrs, groups = store.read(path)
            outputs.append((r["id"], k, attrs["a"], attrs["z"], digest))
            for g in groups:
                fam = family(g.path)
                if fam is None:
                    continue
                families.setdefault(fam, []).append((r["id"], k, g))
                if g.path.startswith("hmf/"):
                    tables.setdefault(fam, []).append(hmf_rows(r["id"], cosmo, k, attrs["a"], g, plin))
                elif fam.startswith("pk_"):
                    geom = geoms[r["geometry"]]
                    tables.setdefault(fam, []).append(spectrum_rows(r["id"], cosmo, k, attrs["a"], g,
                                                                    np.pi * geom["N"] / geom["box"]))
    tmp = data / "releases" / f".{version}.tmp"
    shutil.rmtree(tmp, ignore_errors=True)
    tmp.mkdir(parents=True)
    for fam in sorted(families):
        table = None
        if tables.get(fam):
            table = {c: np.concatenate([t[c] for t in tables[fam]]) for c in tables[fam][0]}
            if fam.startswith("pk_"):
                table["k"] = k_grid()
        write_family(tmp / f"{fam}.h5", fam, families[fam], table)
    used = sorted({r["cosmology"] for r in runs})
    write_text(tmp / "cosmologies.csv", _csv(
        [[c, *(f"{x:.10g}" for x in theta(cosmos[c])), f"{cosmos[c]['sigma8']:.10g}", f"{omega_cb(cosmos[c]):.10g}"]
         for c in used], ["cosmology", *THETA, "sigma8", "omega_cb"]))
    write_text(tmp / "outputs.csv", _csv([[r, k, f"{a:.10g}", f"{z:.10g}", d] for r, k, a, z, d in outputs],
                                         ["run", "output", "a", "z", "product_sha256"]))
    write_text(tmp / "README.md", readme(version, runs, sorted(families)))
    files = {p.name: {"bytes": p.stat().st_size, "sha256": sha256(p)} for p in sorted(tmp.iterdir())}
    write_json(tmp / "MANIFEST.json", {
        "format": FORMAT, "version": version, "built": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "code_version": f"prod_dmo_nbody {__version__} ({provenance.git_hash()})", "suite": str(suite_path),
        "suite_sha256": spec.sha256(suite_path), "stage": stage, "theta": list(THETA), "excluded": list(EXCLUDED),
        "runs": [{k: r[k] for k in ("id", "cosmology", "geometry", "code", "m_nu_eV", "stage")} for r in runs],
        "inputs": inputs, "files": files})
    tmp.rename(dest)
    return dest


def readme(version, runs, families):
    """Return the text of a release's README.md."""
    lines = [f"# Release {version}", "",
             f"Products of {len(runs)} runs of the WP1 dark-matter-only suite, written by prod_dmo_nbody "
             f"{__version__}.",
             "`MANIFEST.json` lists the runs, the product files read and their sha256, and the sha256 of every file "
             "here.",
             "Masses are in Msun/h, lengths in comoving Mpc/h and wavenumbers in h/Mpc.", "",
             "| File | Content |", "|---|---|",
             "| `cosmologies.csv` | the cosmologies and their vector " + ", ".join(THETA) + " |",
             "| `outputs.csv` | run, output, a, z and the sha256 of each product file |"]
    for fam in families:
        what = "the flat table `table` of the HMF and the groups of every output" if fam.startswith("hmf_") else \
            "the groups of every output, as `/<run>/out_<NNN>/<group>`"
        lines.append(f"| `{fam}.h5` | {what} |")
    lines += ["", "The matter and halo modes are not in a release; they are in the product files of each run.", ""]
    return "\n".join(lines)
