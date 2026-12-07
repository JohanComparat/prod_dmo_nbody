"""PKDGRAV3 run files: the parameter file of a run, its transfer function and its output steps.

Ported from the feasibility study (``scripts/05_make_gpu_runs.py`` for the transfer-function route and
``scripts/58_make_nu_runs.py`` for the CLASS route of the neutrino pairs, Part C7).
PKDGRAV3 makes its own 2LPT initial conditions on the GPU node, as in Part C7: from the suite's seed, with fixed
amplitudes when the suite's policy says so, at the suite's first output (z = 49).
It writes them as its step 0 (``bWriteIC``), which is the run's output 0.
N-GenIC is not used for PKDGRAV3 (D36): the GADGET-4 twin of a run at 0 eV starts instead from this output 0
(``ics_from``, :func:`prod_dmo_nbody.config.run.twin_ics`), so that the two codes share their phases.

Two routes give the linear input, chosen by the suite's policy ``pkdgrav_linear`` (:data:`ROUTE`):

- ``class``, every run of the suite (D34), Σmν = 0 included: a CLASS table in N-body gauge with the linear species
  (photons, massless and massive neutrinos, metric) that PKDGRAV3 adds on a grid at every step (Tram et al. 2019),
  as in Part C7, so that the runs at 0, 0.06 and 0.3 eV share a background with radiation and their ratios are
  consistent; the table is made outside this package (CONCEPT's ``class`` utility) and the setup stage refuses a run
  without it;
- ``tf``, the small test suites only (:func:`prod_dmo_nbody.suite.spec.test_suite`), Σmν = 0: a transfer function
  T(k) = sqrt(P_lin(k) / k^n_s) of the CAMB power spectrum of the setup stage, normalised by PKDGRAV3 to the frozen
  sigma_8, with no radiation (``dOmegaRad = 0``), the background of a GADGET-4 twin.

The output times are those of the GADGET-4 runs (D9): one stage of ``nSteps``/``dRedTo`` per output after the
first, each of base steps of t(z = 0)/100 in cosmic time (PKDGRAV3's ``examples/cosmology.par``), at least one per
stage.  Output k >= 1 is therefore written at step ``sum(nSteps[:k])``, the step number in its file name.

PKDGRAV3 runs with its working directory on ``$PDN_RESTART/<run>`` (the ``STOP`` file, its log), its checkpoints
there too (``achCheckpointPath``, they outlive the job), its snapshots on the node-local ``$PDN_SCRATCH/<run>/pkd``
(``achIoPath``) and its HEALPix maps of the light-cone under ``$PDN_RESTART/<run>/maps`` (``achOutPath``).
``iCheckInterval`` is set so large that a checkpoint is written only when the run stops (the ``STOP`` file, or
``iWallRunTime`` reached), which is what a part of the nbody stage needs.

The particles carry Ω_cb = Ω_m - Ω_ν at the cosmology's total Ω_m (D33, as the feasibility study did): the total
matter density stays that of the cosmology at every neutrino mass, the particles are lighter by Ω_ν / Ω_m (0.45 and
2.27 per cent at 0.06 and 0.3 eV), and :func:`particle_mass` gives the mass that the outputs, Rockstar and the
products of the run use (the suite's ``particle_mass`` is that of Ω_m).
"""

import ast
import math
import re

import numpy as np

from prod_dmo_nbody import cosmology

STEPS_TO_Z0 = 100
"""Base steps from the big bang to z = 0, uniform in cosmic time (PKDGRAV3's ``examples/cosmology.par``)."""

NU_EV = 93.14
"""Σmν / (Ω_ν h^2), in eV: the density of massive neutrinos today."""

LARGE_INTERVAL = 1_000_000
"""``iOutInterval`` and ``iCheckInterval``: outputs at the stage ends only, checkpoints on a stop only."""

PIVOT = 0.05
"""Pivot scale of A_s, in 1/Mpc."""

LINEAR_SPECIES = "g+ur+ncdm[0]+metric"
"""Linear species of a run with massive neutrinos (Part C7): photons, massless and massive neutrinos, metric."""
LINEAR_SPECIES_MASSLESS = "g+ur+metric"
"""Linear species of a run at Σmν = 0 (D34): photons, massless neutrinos, metric."""

SNAP_NAME = "snap"
"""``achOutName``: PKDGRAV3 names its files ``snap.<step:05d><type>``."""


BYTES_PER_PARTICLE = 134
"""Host memory of PKDGRAV3 per particle: 17 482 144 kB of peak RSS for 512^3 particles in the feasibility's scaling
run on the laptop GPU (``results/16_pkdgrav3_scale_L500_N512_pkd.json``, ``time_v.max_rss_kb``), 133.4 B, rounded up."""


class Raw(str):
    """A parameter value written as it is (a call of PKDGRAV3's ``accuracy`` module), not as a literal."""


HEADER_IMPORT = "from accuracy import classic_theta_switch, classic_replicas_switch"


def omega_nu(m_nu_ev, h):
    """Return Ω_ν of massive neutrinos of total mass `m_nu_ev` (eV) today: Σmν / (93.14 eV h^2)."""
    return float(m_nu_ev) / (NU_EV * float(h) ** 2)


def omega_particles(particle_mass, box, n):
    """Return the density parameter of the particles that gives `particle_mass` (Msun/h) to an n^3 run in `box`."""
    return float(particle_mass) / (cosmology.RHO_CRIT * (float(box) / int(n)) ** 3)


def omega_cb_at_fixed_omega_m(omega_m, m_nu_ev, h):
    """Return Ω_cb = Ω_m - Ω_ν: the density of the particles if Ω_m stays at its Planck value (feasibility, C7)."""
    return float(omega_m) - omega_nu(m_nu_ev, h)


ROUTE = "class"
"""The linear input of a PKDGRAV3 run when the suite's policies do not name one (D34)."""


def particle_omega(run, cosmo):
    """Return the density of the particles of a PKDGRAV3 run: Ω_cb = Ω_m - Ω_ν at the cosmology's Ω_m (D33)."""
    return omega_cb_at_fixed_omega_m(cosmo["omega_m"], run.get("m_nu_eV", 0.0), cosmo["h"])


def particle_mass(run, cosmo):
    """Return the particle mass of a PKDGRAV3 run, in Msun/h: the suite's (of Ω_m) times Ω_cb / Ω_m (D33)."""
    return float(run["particle_mass"]) * particle_omega(run, cosmo) / float(cosmo["omega_m"])


def route(suite, run):
    """Return the linear input of a PKDGRAV3 run, ``class`` or ``tf``; refuse ``tf`` at Σmν > 0."""
    name = suite.get("policies", {}).get("pkdgrav_linear", ROUTE)
    if name not in ("class", "tf"):
        raise ValueError(f"unknown pkdgrav_linear {name!r}: 'class' or 'tf'")
    if name == "tf" and float(run.get("m_nu_eV", 0.0)) > 0:
        raise ValueError(f"run {run['id']}: the tf route has no neutrinos; Σmν = {run['m_nu_eV']} eV needs class")
    return name


def stages(a_out, omega_m, h=cosmology.H, factor=1):
    """Return (nSteps, dRedTo): one stage per output after the first, base steps of t(z = 0) / (100 factor).

    Parameters
    ----------
    a_out : sequence of float
        Output scale factors; the first is the start of the run.
    omega_m, h : float
        The flat ΛCDM background that sets the cosmic times.
    factor : int
        Base steps per t(z = 0)/100 (the feasibility's ``tight`` runs took 4).
    """
    t = cosmology.cosmic_time(np.asarray(a_out, float), omega_m, h)
    dt_ref = float(cosmology.cosmic_time(1.0, omega_m, h)) / (STEPS_TO_Z0 * int(factor))
    n = [max(1, int(math.ceil((t1 - t0) / dt_ref - 1e-9))) for t0, t1 in zip(t[:-1], t[1:], strict=True)]
    z = [round(1.0 / float(a) - 1.0, 8) for a in a_out[1:]]
    return n, z


def output_steps(n_steps):
    """Return the step of each output: 0 for output 0 (the initial conditions), then the cumulative stage ends."""
    return [0, *np.cumsum(n_steps).tolist()]


def tf_table(k, pk, n_s):
    """Return the text of PKDGRAV3's ``achTfFile``: k (h/Mpc) and T(k) = sqrt(P(k) / k^n_s), one pair per line."""
    k, pk = np.asarray(k, float), np.asarray(pk, float)
    t = np.sqrt(pk / k ** float(n_s))
    return "".join(f"{a:.8e} {b:.8e}\n" for a, b in zip(k, t, strict=True))


def sigma8_cb_ratio(table, table0, h, n_s):
    """Return sigma_8 of the cb field today in the CLASS table `table` over that in `table0` (same A_s and n_s).

    Both tables (:func:`class_table_path`) hold delta_b+cdm(a, k) in the N-body gauge for one primordial
    amplitude, k in 1/Mpc; P_cb is proportional to k^(n_s - 4) delta^2, so the ratio does not need A_s, which the
    runs of one cosmology share.  `h` converts the 8 Mpc/h of the top hat.
    """
    import h5py

    from prod_dmo_nbody.linear import sigma_r

    def sigma8(path):
        with h5py.File(path, "r") as f:
            a = f["perturbations/a"][:]
            k = f["perturbations/k"][:] / float(h)  # h/Mpc
            delta = f["perturbations/delta_b+cdm"][int(np.argmin(abs(a - 1.0)))]
        return float(sigma_r(k, delta**2 * k ** (float(n_s) - 4.0), 8.0)[0])

    return sigma8(table) / sigma8(table0)


def class_table_path(linear_dir, m_nu_ev):
    """Return the CLASS table of a neutrino mass: ``<linear>/class_mnu<NNN>.hdf5``, NNN in units of 0.01 eV."""
    return linear_dir / f"class_mnu{round(100 * float(m_nu_ev)):03d}.hdf5"


def params(*, box, n, seed, omega_particles, omega_b, h, n_s, sigma8, a_out, softening, work, scratch,
           fixed_amplitudes=True, tf_file=None, class_file=None, a_s=None, m_nu=0.0, lightcone=None,
           wall_minutes=0, omega_m_background=None):
    """Return the parameters of PKDGRAV3 as an ordered dictionary of name to value.

    Parameters
    ----------
    box : float
        Box side, in Mpc/h.
    n : int
        Particles per dimension (``nGrid`` of the initial conditions).
    seed : int
        Seed of the phases, shared by the runs of the suite.
    omega_particles : float
        Density of the particles today (``dOmega0``), from the suite's particle mass (:func:`omega_particles`).
    omega_b, h, n_s, sigma8 : float
        Cosmology.
    a_out : sequence of float
        Output scale factors, the first the start of the run.
    softening : float
        Plummer-equivalent comoving softening, in Mpc/h; PKDGRAV3 takes it in units of the box.
    work, scratch : str
        The run's working directory (``$PDN_RESTART/<run>``) and its node-local snapshot directory.
    fixed_amplitudes : bool
        ``bFixedAmpIC``: every mode at the amplitude of the power spectrum, the phases random.
    tf_file : str, optional
        The transfer function of the ``tf`` route.
    class_file : str, optional
        The CLASS table of the ``class`` route (needs `a_s`).
    a_s : float, optional
        A_s at the pivot of 0.05/Mpc (``dNormalization`` of the ``class`` route).
    m_nu : float
        Σmν in eV (0, the neutral value): the ``class`` route takes the massive neutrinos as a linear species above 0.
    lightcone : dict, optional
        ``nside`` and ``z_max`` of the HEALPix maps; None without light-cone.
    wall_minutes : int
        ``iWallRunTime``; 0 runs without limit, and the nbody stage sets it for each part.
    omega_m_background : float, optional
        Ω_m of the cosmic times of the steps; `omega_particles` by default.
    """
    if (tf_file is None) == (class_file is None):
        raise ValueError("give either tf_file (the tf route) or class_file (the class route)")
    if class_file is not None and a_s is None:
        raise ValueError("the class route needs a_s")
    n_steps, z_to = stages(a_out, omega_m_background or omega_particles, h)
    p = {
        "nGrid": int(n),
        "iSeed": int(seed),
        "bFixedAmpIC": bool(fixed_amplitudes),
        "dFixedAmpPhasePI": 0.0,
        "iLPT": 2,
        "dRedFrom": round(1.0 / float(a_out[0]) - 1.0, 8),
        "bWriteIC": True,
    }
    if tf_file is not None:
        p.update({"achTfFile": str(tf_file), "dSigma8": float(sigma8), "dSpectral": float(n_s)})
    else:
        species = LINEAR_SPECIES if float(m_nu or 0.0) > 0 else LINEAR_SPECIES_MASSLESS
        p.update({"bClass": True, "achClassFilename": str(class_file), "achLinSpecies": species,
                  "achPkSpecies": species, "nGridLin": int(n), "dNormalization": float(a_s),
                  "dSpectral": float(n_s), "dPivot": PIVOT})
    p.update({
        "achOutName": SNAP_NAME,
        "achOutPath": f"{work}/maps/{{name}}.{{step:05d}}{{type}}",
        "achIoPath": f"{scratch}/pkd/{{name}}.{{step:05d}}{{type}}",
        "achCheckpointPath": f"{work}/chk/{{name}}.{{step:05d}}{{type}}",
        "dBoxSize": float(box),
        "h": float(h),
        "dOmega0": float(omega_particles),
    })
    if tf_file is not None:
        p.update({"dLambda": round(1.0 - float(omega_particles), 12), "dOmegaRad": 0.0})
    p.update({
        "dOmegab": float(omega_b),
        "bComove": True,
        "bPeriodic": True,
        "bEwald": True,
        "nSteps": n_steps,
        "dRedTo": z_to,
        "iOutInterval": LARGE_INTERVAL,
        "iCheckInterval": LARGE_INTERVAL,
        "iWallRunTime": int(wall_minutes),
        "bHDF5": True,
        "bMemParticleID": True,
        "bOverwrite": True,
        "bParaRead": True,
        "bParaWrite": False,
        "bVDetails": True,
        "dSoft": float(f"{softening / box:.8g}"),
        "bEpsAccStep": True,
        "dTheta": Raw("classic_theta_switch()"),
        "nReplicas": Raw("classic_replicas_switch()"),
        "bNewKDK": True,
    })
    if lightcone is not None:
        p.update({"bLightCone": True, "nSideHealpix": int(lightcone["nside"]),
                  "dRedshiftLCP": float(lightcone["z_max"]), "bLightConeParticles": False})
    return p


def _literal(v):
    if isinstance(v, Raw):
        return str(v)
    return repr(v)


def format_params(p, header=""):
    """Return the text of a PKDGRAV3 parameter file (a Python script) from :func:`params`."""
    width = max(len(k) for k in p) + 1
    lines = [f"# {header}"] if header else []
    lines += [HEADER_IMPORT, ""]
    lines += [f"{k:<{width}}= {_literal(v)}" for k, v in p.items()]
    return "\n".join(lines) + "\n"


def read_params(text):
    """Return the parameters of a parameter file of :func:`format_params` as a dictionary of name to value.

    Literals are read back as Python values; a call (``classic_theta_switch()``) as its text.
    """
    out = {}
    for line in text.splitlines():
        m = re.match(r"^(\w+)\s*=\s*(.+)$", line)
        if not m:
            continue
        try:
            out[m.group(1)] = ast.literal_eval(m.group(2).strip())
        except (ValueError, SyntaxError):
            out[m.group(1)] = m.group(2).strip()
    return out


def set_param(text, name, value):
    """Return the parameter file `text` with `name` set to `value`; raise ValueError unless it has one such line."""
    new, count = re.subn(rf"^({re.escape(name)}\s*=\s*).*$", lambda m: f"{m.group(1)}{_literal(value)}", text,
                         flags=re.M)
    if count != 1:
        raise ValueError(f"the parameter file has {count} lines for {name}, expected 1")
    return new


def restart_script(checkpoint, wall_minutes):
    """Return the script that resumes PKDGRAV3 from `checkpoint` (``<name>.<step>.chk``) with a new wall time.

    The checkpoint is itself such a script (``msr.restore(__file__)``); the keywords of ``restore`` replace
    parameters, here ``iWallRunTime`` for the time left in the job.
    """
    return f"import PKDGRAV as msr\nmsr.restore({str(checkpoint)!r}, iWallRunTime={int(wall_minutes)})\n"


def resources(site, run, geom):
    """Return the :class:`~prod_dmo_nbody.config.run.Resources` of a PKDGRAV3 run on one node.

    Those of a GADGET-4 run on the same node (:func:`prod_dmo_nbody.config.run.resources`: the threads, the snapshot
    files, Rockstar's writers), with the memory of PKDGRAV3, :data:`BYTES_PER_PARTICLE` per particle.
    Raise SiteError if the particles do not fit in the node.
    """
    from prod_dmo_nbody.config import run as run_config
    from prod_dmo_nbody.site import SiteError

    mem_gb = site.require("PDN_MEM_PER_NODE_GB")
    need = BYTES_PER_PARTICLE * int(geom["N"]) ** 3
    if need > mem_gb * 1e9:
        raise SiteError(f"run {run['id']} needs {need / 1e9:.1f} GB ({BYTES_PER_PARTICLE} B per particle in PKDGRAV3) "
                        f"and one node of site {site.name} has {mem_gb:.1f} GB")
    return run_config.resources(site, run, dict(geom, N=1))


def lightcone_settings(suite):
    """Return the HEALPix settings of the PKDGRAV3 runs (nside, z_max), or None if the suite has no light-cone.

    PKDGRAV3 writes one map per base step from ``dRedshiftLCP`` down, replicating the box as far as needed, so
    the GADGET-4 cap of 1 000 box replicas (D14) does not apply and the maps reach the suite's z_max in every box.
    """
    lc = suite["policies"]["lightcone"]
    if lc.get("enabled") != "all":
        return None
    return {"nside": int(lc["nside"]), "z_max": float(lc["z_max"])}


def files(suite, run_id, site, suite_sha256):
    """Return {file name: text} of the configuration of one PKDGRAV3 run.

    The files are ``run.par``, ``outputs.txt``, ``snapnames.txt``, ``rockstar.cfg`` and ``run.json``; Rockstar
    reads the outputs once the nbody stage has rewritten them in GADGET-4's layout
    (:func:`prod_dmo_nbody.io.pkdgrav.to_gadget`), so its configuration is that of a GADGET-4 run.
    """
    import json
    from dataclasses import asdict

    from prod_dmo_nbody import __version__
    from prod_dmo_nbody.config import gadget, rockstar
    from prod_dmo_nbody.config import run as run_config
    from prod_dmo_nbody.suite import spec

    run = spec.run(suite, run_id)
    if run["code"] != "pkdgrav3":
        raise ValueError(f"run {run_id} is a {run['code']} run, not a PKDGRAV3 one")
    cosmo = next(c for c in suite["cosmologies"] if c["id"] == run["cosmology"])
    g = next(x for x in suite["geometries"] if x["name"] == run["geometry"])
    lay = run_config.layout(site, run)
    res = resources(site, run, g)
    out = suite["outputs"]
    a_out = out["a"]
    soft = g["eps"] / 1000.0
    lc = lightcone_settings(suite)
    ics = suite["policies"].get("initial_conditions", {})
    m_nu = float(run.get("m_nu_eV", 0.0))
    om_p = particle_omega(run, cosmo)
    route_ = route(suite, run)
    par = params(
        box=g["box"], n=g["N"], seed=suite["seed"], omega_particles=om_p, omega_b=cosmo["omega_b"], h=cosmo["h"],
        n_s=cosmo["n_s"], sigma8=cosmo["sigma8"], a_out=a_out, softening=soft, work=str(lay.output),
        scratch=str(lay.scratch), fixed_amplitudes=bool(ics.get("fixed_amplitudes", False)),
        tf_file=str(lay.linear / "pkdgrav_tf.txt") if route_ == "tf" else None,
        class_file=str(class_table_path(lay.linear, m_nu)) if route_ == "class" else None,
        a_s=cosmo["A_s_1e9"] * 1e-9 if route_ == "class" else None, m_nu=m_nu, lightcone=lc,
        omega_m_background=cosmo["omega_m"])
    cfg = rockstar.rockstar_cfg(
        inbase=str(lay.output), outbase=str(lay.rockstar), snapnames=str(lay.config / "snapnames.txt"),
        n_snaps=len(a_out), n_files=res.n_files, softening=soft, nodes=1, per_node=res.rockstar_per_node,
        port=run_config.ROCKSTAR_PORT, server="127.0.0.1")
    meta = {
        "run": run, "cosmology": cosmo, "geometry": g, "site": site.name, "suite_sha256": suite_sha256,
        "package_version": __version__, "code": "pkdgrav3", "route": route_,
        "layout": {k: str(v) for k, v in asdict(lay).items()}, "resources": asdict(res), "lightcone": lc,
        "output_steps": output_steps(par["nSteps"]),
        "particles": {"omega": om_p, "omega_nu": omega_nu(m_nu, cosmo["h"]),
                      "omega_m_total": om_p + omega_nu(m_nu, cosmo["h"]),
                      "mass": particle_mass(run, cosmo),
                      "convention": "Omega_cb = Omega_m - Omega_nu at the cosmology's total Omega_m (D33)"},
    }
    return {
        "run.par": format_params(par, f"{run_id}: PKDGRAV3, written by prod_dmo_nbody {__version__}"),
        "outputs.txt": gadget.outputs_txt(a_out),
        "snapnames.txt": rockstar.snapnames(len(a_out)),
        "rockstar.cfg": cfg,
        "run.json": json.dumps(meta, indent=1) + "\n",
    }
