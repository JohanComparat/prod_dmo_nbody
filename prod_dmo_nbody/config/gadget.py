"""GADGET-4 run files: Config.sh, the parameter file, the output list and the light-cone settings.

Ported from the feasibility study (``wp1feas/runs.py``, ``wp1feas/onthefly.py``) with three changes:
snapshots are written in ``NumFilesPerSnapshot`` files (16 per node), the light-cone mass shells
(``LIGHTCONE_MASSMAPS``) are on in every run, and the parameters come from :func:`params` as an ordered
dictionary, so that a test can read every value back.

GADGET-4 writes everything under ``OutputDir``: the snapshots in ``snapdir_NNN/``, the restart files in
``restartfiles/``, the mass shells in ``mapsdir_NNN/`` and the power spectra in ``powerspecs/``.
The pipeline puts ``OutputDir`` on persistent storage (``$PDN_RESTART``) and makes each ``snapdir_NNN``
a symbolic link to the same path on the node-local scratch disk, so that restart files outlive a job
while each node writes its snapshot files to its own disk.
"""

import hashlib
import math
import re
from pathlib import Path

import numpy as np

from prod_dmo_nbody import cosmology

BASE_OPTIONS = ("LEAN", "PERIODIC", "SELFGRAVITY", "RANDOMIZE_DOMAINCENTER", "NSOFTCLASSES=1", "NTYPES=2",
                "POSITIONS_IN_32BIT", "DOUBLEPRECISION=2", "IDS_64BIT", "POWERSPEC_ON_OUTPUT")
"""Compile-time options of every run (the feasibility study's set)."""

LIGHTCONE_OPTIONS = ("LIGHTCONE", "LIGHTCONE_MASSMAPS")
"""Compile-time options of the HEALPix mass shells; GADGET-4 links ``-lchealpix -lcfitsio`` with them."""

MAX_BOX_REPLICAS = 1000
"""GADGET-4's ``LIGHTCONE_MAX_BOXREPLICAS``: the most box replicas the light-cone may overlap (``lightcone.cc``)."""

ERR_TOL_FORCE_ACC = 0.002
"""``ErrTolForceAcc`` of every run (feasibility, ``results/54_force_accuracy.json``)."""

UNIT_LENGTH_CM = 3.085678e24
UNIT_MASS_G = 1.989e43


def config_sh(n, pmgrid, ngenic=True, lightcone=True, listeners=0, fixed_amplitudes=False):
    """Return the text of Config.sh for an n^3 run.

    Parameters
    ----------
    n : int
        Particles per dimension (``NGENIC`` grid); an odd grid needs the patch ``nbody/gadget4/ngenic_odd_n.patch``,
        which every build applies.
    pmgrid : int
        Side of the PM mesh.
    ngenic : bool
        Create the initial conditions with N-GenIC (2LPT) at start; False reads ``InitCondFile``.
    lightcone : bool
        Write the HEALPix mass shells.
    listeners : int
        Ranks per node set aside for communication on several nodes (:func:`prod_dmo_nbody.config.run.listeners`);
        above 1, ``NUMBER_OF_MPI_LISTENERS_PER_NODE``, whose default is 1.
    fixed_amplitudes : bool
        Set every mode of the initial conditions to the amplitude of the power spectrum, the phases kept random
        (``NGENIC_FIX_MODE_AMPLITUDES``; Angulo & Pontzen 2016): the suite's choice (feasibility
        ``docs/24_suite_errors.md``), under which the halo counts of a periodic box scatter as Poisson.
    """
    lines = list(BASE_OPTIONS) + [f"PMGRID={pmgrid}"]
    if listeners > 1:
        lines += [f"NUMBER_OF_MPI_LISTENERS_PER_NODE={int(listeners)}"]
    if ngenic:
        lines += [f"NGENIC={n}", "NGENIC_2LPT", "CREATE_GRID"]
        if fixed_amplitudes:
            lines.append("NGENIC_FIX_MODE_AMPLITUDES")
    if lightcone:
        lines += list(LIGHTCONE_OPTIONS)
    return "\n".join(lines) + "\n"


PATCHES = Path(__file__).resolve().parents[2] / "nbody" / "gadget4"
"""The directory of the patches every GADGET-4 build applies to its copy of the source (``*.patch``)."""


def patches():
    """Return the patches of GADGET-4 (:data:`PATCHES`), sorted by name."""
    return sorted(PATCHES.glob("*.patch"))


def config_hash(text):
    """Return the first 12 hex digits of the sha256 of a Config.sh and of the patches: the name of its build.

    The patches enter the hash so that a build made before a patch changed is never taken for one made after.
    """
    h = hashlib.sha256(text.encode())
    for p in patches():
        h.update(p.name.encode() + b"\0" + p.read_bytes())
    return h.hexdigest()[:12]


def shell_boundary(z_max, omega_m, thickness):
    """Return the outer boundary of the mass shells, in Mpc/h: the first multiple of `thickness` beyond `z_max`.

    GADGET-4 adds shells of `thickness` until one ends at a redshift above ``LightConeMassMapMaxRedshift``
    (``lightcone_init_massmaps``).
    """
    n = int(cosmology.comoving_distance(z_max, omega_m)[0] // thickness) + 2
    z = cosmology.redshift_at_distance(thickness * np.arange(1, n + 1), omega_m)
    return thickness * (1 + int(np.argmax(z > z_max)))


def box_replicas(r_max, box):
    """Return the box replicas GADGET-4 checks for a light-cone out to `r_max` (Mpc/h) in a box of side `box`.

    These are the cubes of side `box` with corners on the grid of replicas around the observer whose nearest point
    lies within `r_max` (``lightcone_init_boxlist``); along each axis the nearest distances are 0, 0, L, L, 2L, ...,
    so the count is 8 times the number of (a, b, c) >= 0 with (a^2 + b^2 + c^2) L^2 < r_max^2.
    """
    a = np.arange(int(math.ceil(r_max / box)) + 1)
    d2 = (a[:, None, None] ** 2 + a[None, :, None] ** 2 + a[None, None, :] ** 2) * box**2
    return 8 * int(np.count_nonzero(d2 < r_max**2))


def lightcone_zmax(box, omega_m, thickness, z_max, max_box_replicas=MAX_BOX_REPLICAS):
    """Return the largest redshift of the mass shells of a box, a multiple of 0.01 that GADGET-4 accepts.

    GADGET-4 refuses a run whose shells overlap more than `max_box_replicas` replicas of the box
    (:func:`box_replicas` of :func:`shell_boundary`) and then exits with status 0, so the configuration must never
    ask for it.  With m t the largest boundary it accepts, a redshift z gives a boundary within m t if and only if
    z < z(m t); the result is the largest multiple of 0.01 below that, `z_max` at most and 0 at least (one shell).
    """
    if box_replicas(thickness, box) > max_box_replicas:
        raise ValueError(f"a box of {box} Mpc/h overlaps more than {max_box_replicas} replicas within one shell "
                         f"of {thickness} Mpc/h")
    m = 1
    while box_replicas((m + 1) * thickness, box) <= max_box_replicas:
        m += 1
    z_cap = float(cosmology.redshift_at_distance(m * thickness, omega_m))
    z = min(math.floor(z_max * 100.0 + 1e-9), math.ceil(z_cap * 100.0 - 1e-9) - 1) / 100.0
    return max(z, 0.0)


def params(*, run_id, box, n, seed, omega_m, omega_b, h, sigma8, output_dir, outputs_file, pk_file, softening,
           max_mem_mb, n_files, max_files_io, max_step, time_limit_s, lightcone=None, ic_file=None,
           force_acc=ERR_TOL_FORCE_ACC, a_begin=0.02, a_max=1.0):
    """Return the parameters of GADGET-4 as an ordered dictionary of name to value.

    Lengths are in Mpc/h, masses in 10^10 Msun/h, velocities in km/s (the units of the parameter file).

    Parameters
    ----------
    run_id : str
        Run identifier, written in the header comment by :func:`format_params`.
    box : float
        Box side, in Mpc/h.
    n : int
        Particles per dimension.
    seed : int
        Seed of the N-GenIC phases, shared by every run of the suite.
    omega_m, omega_b, h, sigma8 : float
        Cosmology; flat, so Omega_Lambda = 1 - omega_m.  N-GenIC renormalises the table to sigma8.
    output_dir, outputs_file, pk_file : str
        ``OutputDir``, ``OutputListFilename`` and ``PowerSpectrumFile``.
    softening : float
        Plummer-equivalent comoving softening, in Mpc/h; also the maximum physical softening.
    max_mem_mb : int
        ``MaxMemSize`` per rank, in MB.
    n_files : int
        ``NumFilesPerSnapshot``.
    max_files_io : int
        ``MaxFilesWithConcurrentIO``.
    max_step : float
        ``MaxSizeTimestep``, in ln a.
    time_limit_s : int
        ``TimeLimitCPU``, in seconds; the runner resets it for each job.
    lightcone : dict, optional
        ``nside``, ``thickness`` (Mpc/h) and ``z_max`` of the mass shells; None without light-cone.
    ic_file : str, optional
        Initial conditions to read instead of N-GenIC.
    force_acc : float
        ``ErrTolForceAcc``.
    a_begin, a_max : float
        Starting and final scale factors.
    """
    p = {
        "InitCondFile": ic_file or f"{output_dir}/dummy",
        "OutputDir": output_dir,
        "SnapshotFileBase": "snapshot",
        "OutputListFilename": outputs_file,
        "ICFormat": 3,
        "SnapFormat": 3,
        "TimeLimitCPU": int(time_limit_s),
        "CpuTimeBetRestartFile": 7200,
        "MaxMemSize": int(max_mem_mb),
        "TimeBegin": a_begin,
        "TimeMax": a_max,
        "ComovingIntegrationOn": 1,
        "Omega0": omega_m,
        "OmegaLambda": round(1.0 - omega_m, 10),
        "OmegaBaryon": omega_b,
        "HubbleParam": h,
        "Hubble": 100.0,
        "BoxSize": box,
        "OutputListOn": 1,
        "TimeBetSnapshot": 0.0,
        "TimeOfFirstSnapshot": 0.0,
        "TimeBetStatistics": 0.05,
        "NumFilesPerSnapshot": int(n_files),
        "MaxFilesWithConcurrentIO": int(max_files_io),
        "ErrTolIntAccuracy": 0.02,
        "CourantFac": 0.3,
        "MaxSizeTimestep": max_step,
        "MinSizeTimestep": 0.0,
        "TypeOfOpeningCriterion": 1,
        "ErrTolTheta": 0.75,
        "ErrTolThetaMax": 1.0,
        "ErrTolForceAcc": force_acc,
        "TopNodeFactor": 3.0,
        "ActivePartFracForNewDomainDecomp": 0.01,
        "DesNumNgb": 64,
        "MaxNumNgbDeviation": 1,
        "UnitLength_in_cm": UNIT_LENGTH_CM,
        "UnitMass_in_g": UNIT_MASS_G,
        "UnitVelocity_in_cm_per_s": 1e5,
        "GravityConstantInternal": 0,
        "SofteningComovingClass0": f"{softening:.6g}",
        "SofteningMaxPhysClass0": f"{softening:.6g}",
        "SofteningClassOfPartType0": 0,
        "SofteningClassOfPartType1": 0,
        "ArtBulkViscConst": 1.0,
        "MinEgySpec": 0,
        "InitGasTemp": 0,
    }
    if ic_file is None:
        p.update({
            "NSample": n, "GridSize": n, "Seed": seed, "SphereMode": 1, "PowerSpectrumType": 2,
            "ReNormalizeInputSpectrum": 1, "PrimordialIndex": 1.0, "ShapeGamma": 0.21, "Sigma8": sigma8,
            "PowerSpectrumFile": pk_file, "InputSpectrum_UnitLength_in_cm": UNIT_LENGTH_CM,
        })
    if lightcone is not None:
        p.update({"LightConeMassMapsNside": int(lightcone["nside"]),
                  "LightConeMassMapThickness": float(lightcone["thickness"]),
                  "LightConeMassMapMaxRedshift": float(lightcone["z_max"])})
    return p


def format_params(p, header=""):
    """Return the text of a GADGET-4 parameter file from :func:`params`, one ``Name value`` per line."""
    width = max(len(k) for k in p) + 1
    lines = [f"%  {header}"] if header else []
    lines += [f"{k:<{width}}{v}" for k, v in p.items()]
    return "\n".join(lines) + "\n"


def read_params(text):
    """Return the parameters of a parameter file as a dictionary of name to string; the inverse of format_params."""
    out = {}
    for line in text.splitlines():
        line = line.split("%", 1)[0].strip()
        if line:
            k, _, v = line.partition(" ")
            out[k] = v.strip()
    return out


def set_param(text, name, value):
    """Return the parameter file `text` with `name` set to `value`; raise ValueError unless it has one such line.

    GADGET-4 accepts only the parameters marked ``PARAM_CHANGEABLE`` (``src/data/allvars.cc``) changed on a
    restart, such as ``TimeLimitCPU`` and ``MaxSizeTimestep``; never change ``TimeMax`` there.
    """
    new, n = re.subn(rf"^({re.escape(name)}\s+)\S+", lambda m: f"{m.group(1)}{value}", text, flags=re.M)
    if n != 1:
        raise ValueError(f"the parameter file has {n} lines for {name}, expected 1")
    return new


def outputs_txt(a_out):
    """Return the output list: one scale factor per line, six decimals."""
    return "".join(f"{a:.6f}\n" for a in a_out)


def early_outputs(a_out, max_step):
    """Return outputs 0 and 1, then each output at least 1.001 `max_step` in ln a after the last one kept.

    GADGET-4 refuses an output list with two outputs closer than ``MaxSizeTimestep``; the first part of a run,
    above z = 5 where nothing is analysed, runs with the larger early step and this shorter list.
    """
    keep = list(a_out[:2])
    for a in a_out[2:]:
        if math.log(a / keep[-1]) >= 1.001 * max_step:
            keep.append(a)
    return np.asarray(keep)
