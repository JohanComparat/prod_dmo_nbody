"""PKDGRAV3 outputs: their HDF5 snapshots rewritten in GADGET-4's layout, and their HEALPix maps.

PKDGRAV3 writes one HDF5 file per output (``snap.<step:05d>``) in its code units: positions in [-0.5, 0.5) of the
box, velocities with H0 = sqrt(8 pi / 3) and L = 1, the particle IDs from 0, the mass of a particle class in
``PartType1/classes`` (the total mass of the box is ``dOmega0``).
:func:`to_gadget` rewrites an output as a multi-file snapshot of GADGET-4 (``snapdir_NNN/snapshot_NNN.<i>.hdf5``,
with the ``Parameters`` group that :func:`prod_dmo_nbody.io.snapshots.add_rockstar_header` reads), so that the
inventory, Rockstar and the products of the nbody stage read it as they read a GADGET-4 snapshot.
The conversion is that of PKDGRAV3's own GADGET writer (``io/fio.c``), ported from the feasibility study
(``wp1feas/snapshots.py``, ``pkdgrav_to_arepo``): x = (x' + 1/2) L and u = v' L 100 sqrt(a) / sqrt(8 pi / 3) in
GADGET's km/s / sqrt(a); the IDs are shifted by one, to start at 1 as N-GenIC's.
It reads and writes the particles in chunks, one output file at a time, each written atomically.

:func:`read_healpix` reads the map of one step of the light-cone (``snap.<step:05d>.hpb.<thread>``): each thread
writes its share of the pixels as records of (uint32 grouped, uint32 ungrouped, float32 potential)
(``pkdLightConeClose``, ``healpixData``), padded to a multiple of 16 records.
"""

import re
from pathlib import Path

import h5py
import numpy as np

from prod_dmo_nbody.io.atomic import atomic_path

VELOCITY_UNIT = 100.0 / np.sqrt(8.0 * np.pi / 3.0)
"""PKDGRAV3's unit of velocity in km/s, per Mpc/h of box side; its H0 is sqrt(8 pi / 3) in units of 100 h km/s/Mpc."""

CHUNK = 16_777_216
"""Particles converted at once."""

RAW = re.compile(r"^snap\.(\d{5})$")
HEALPIX = np.dtype([("grouped", "<u4"), ("ungrouped", "<u4"), ("potential", "<f4")])


def scale_factor(path):
    """Return the scale factor of a PKDGRAV3 HDF5 output, from its ``Redshift`` attribute (``Time`` is code time)."""
    with h5py.File(path, "r") as f:
        return 1.0 / (1.0 + float(f["Header"].attrs["Redshift"]))


def particle_omega(path):
    """Return the density parameter of the particles of an output: the mass of one times their number."""
    with h5py.File(path, "r") as f:
        n = int(np.asarray(f["Header"].attrs["NumPart_Total"]).sum())
        return float(f["PartType1"]["classes"][0]["mass"]) * n


def raw_outputs(directory):
    """Return {step: path} of the PKDGRAV3 snapshots ``snap.<step>`` in `directory` (none if it does not exist)."""
    directory = Path(directory)
    if not directory.is_dir():
        return {}
    return {int(m.group(1)): p for p in directory.iterdir() if (m := RAW.match(p.name))}


def to_gadget(src, snapdir, num, box, particle_mass, n_files, omega_m, h, id_offset=1, chunk=CHUNK):
    """Rewrite the PKDGRAV3 output `src` as snapshot `num` of GADGET-4 in `n_files` files under `snapdir`.

    Parameters
    ----------
    src : path-like
        The PKDGRAV3 HDF5 output.
    snapdir : path-like
        ``snapdir_NNN``, created if needed.
    num : int
        The output number.
    box : float
        Box side, in Mpc/h.
    particle_mass : float
        Particle mass, in Msun/h (``MassTable``).
    n_files : int
        Files of the snapshot: the particles are split into `n_files` contiguous pieces.
    omega_m, h : float
        Cosmology of the header (``Parameters``: Omega0, OmegaLambda = 1 - Omega0, HubbleParam).
    id_offset : int
        Added to PKDGRAV3's IDs.
    chunk : int
        Particles read and written at once.

    Returns
    -------
    (float, list of Path)
        The scale factor and the files written.
    """
    snapdir = Path(snapdir)
    snapdir.mkdir(parents=True, exist_ok=True)
    paths = []
    with h5py.File(src, "r") as f:
        a = 1.0 / (1.0 + float(f["Header"].attrs["Redshift"]))
        g = f["PartType1"]
        n = g["Coordinates"].shape[0]
        vfac = box * VELOCITY_UNIT * np.sqrt(a)
        bounds = np.linspace(0, n, int(n_files) + 1).astype(np.int64)
        for i in range(int(n_files)):
            lo, hi = int(bounds[i]), int(bounds[i + 1])
            path = snapdir / f"snapshot_{num:03d}.{i}.hdf5"
            with atomic_path(path) as tmp, h5py.File(tmp, "w") as out:
                hdr = out.create_group("Header").attrs
                hdr["BoxSize"] = np.float64(box)
                hdr["Time"] = np.float64(a)
                hdr["Redshift"] = np.float64(1.0 / a - 1.0)
                hdr["NumFilesPerSnapshot"] = np.int32(n_files)
                hdr["NumPart_ThisFile"] = np.array([0, hi - lo], np.uint64)
                hdr["NumPart_Total"] = np.array([0, n], np.uint64)
                hdr["MassTable"] = np.array([0.0, particle_mass / 1e10])
                par = out.create_group("Parameters").attrs
                par["Omega0"] = np.float64(omega_m)
                par["OmegaLambda"] = np.float64(1.0 - omega_m)
                par["HubbleParam"] = np.float64(h)
                o = out.create_group("PartType1")
                pos = o.create_dataset("Coordinates", (hi - lo, 3), np.float32)
                vel = o.create_dataset("Velocities", (hi - lo, 3), np.float32)
                ids = o.create_dataset("ParticleIDs", (hi - lo,), np.uint64)
                for s in range(lo, hi, int(chunk)):
                    e = min(s + int(chunk), hi)
                    x = (g["Coordinates"][s:e].astype(np.float64) + 0.5) * box
                    pos[s - lo:e - lo] = np.mod(x, box).astype(np.float32)
                    vel[s - lo:e - lo] = (g["Velocities"][s:e].astype(np.float64) * vfac).astype(np.float32)
                    ids[s - lo:e - lo] = g["ParticleIDs"][s:e].astype(np.uint64) + np.uint64(id_offset)
            paths.append(path)
    return a, paths


def healpix_files(directory, step):
    """Return the files of the map of `step` (``snap.<step:05d>.hpb.<i>``) in `directory`, by thread."""
    rx = re.compile(rf"^snap\.{int(step):05d}\.hpb\.(\d+)$")
    found = sorted((int(m.group(1)), p) for p in Path(directory).iterdir() if (m := rx.match(p.name)))
    return [p for _, p in found]


def read_healpix(files, nside):
    """Return the particle counts per pixel (grouped plus ungrouped) of one map of `nside`, in HEALPix order."""
    npix = 12 * int(nside) ** 2
    rec = np.concatenate([np.fromfile(p, HEALPIX) for p in files])
    if len(rec) < npix:
        raise ValueError(f"the {len(files)} files hold {len(rec)} pixels, fewer than the {npix} of nside {nside}")
    rec = rec[:npix]
    return rec["grouped"].astype(np.int64) + rec["ungrouped"]
