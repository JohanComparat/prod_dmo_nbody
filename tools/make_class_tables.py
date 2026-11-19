"""The CLASS tables of the PKDGRAV3 runs (D34): one per neutrino mass, from CONCEPT's class utility.

    python tools/make_class_tables.py [--linear <dir>] [--nprocs 2] [--masses 0 0.06 0.3] [--check-only]

Each table ``class_mnu<NNN>.hdf5`` (:func:`prod_dmo_nbody.config.pkdgrav.class_table_path`) holds, in N-body gauge,
the background and the linear perturbations that PKDGRAV3 reads (``bClass``): delta and theta of b+cdm for its
initial conditions, and delta of the linear species it adds on a grid at every step (photons, massless neutrinos,
the metric, and the massive neutrinos above 0 eV).
It is written by CONCEPT's class utility (Dakin et al. 2022; ``nbody/concept/install.sh`` of the feasibility study,
commit :data:`CONCEPT_COMMIT`, which ships CLASS 2.7.2), as in Part C7 of the feasibility study
(``scripts/58_make_nu_runs.py``), here at the cosmology c00 of the frozen suite:

- the CLASS inputs are ggah_mod's (:func:`ggah_mod.cosmology.power.class_input`): N_eff = 3.044, three degenerate
  massive states of Σmν/3 at T_ncdm, the massless remainder N_ur, and Omega_cdm = Omega_m - Omega_b - Omega_nu, so
  that the total Omega_m is that of the cosmology at every mass and the particles carry Omega_cb (D33);
- Y_He is the one CLASS 3 (classy) derives from its sBBN table, since CLASS 2.7.2's default differs;
- A_s and n_s are the cosmology's, at the pivot of 0.05/Mpc, the same at every mass;
- the modes are :data:`MODES` log-spaced from 0.9 times the fundamental mode of the largest box of the PKDGRAV3
  runs to 1.1 times the corner of the particle grid of the finest (k in 1/Mpc), PKDGRAV3's limit of 256 modes;
- the table starts at the first output of the suite (z = 49).

A JSON beside each table records the inputs, the k range, the species, CONCEPT's log and the sha256.
The run is cheap (12 s per table on 8 processes in the feasibility study) and runs at the lowest CPU priority.
"""

import argparse
import hashlib
import json
import math
import os
import subprocess
import sys
from pathlib import Path

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from prod_dmo_nbody import site as site_mod  # noqa: E402
from prod_dmo_nbody.config import pkdgrav as cfg  # noqa: E402
from prod_dmo_nbody.io.atomic import atomic_path, write_json, write_text  # noqa: E402
from prod_dmo_nbody.suite import spec  # noqa: E402

CONCEPT_COMMIT = "70e6947de0073477255806291a116a00bd99297a"
MODES = 256
MASSES = (0.0, 0.06, 0.3)


def k_range(suite, cosmo):
    """Return (kmin, kmax) in 1/Mpc: the fundamental mode of the largest box and the grid corner of the finest."""
    geoms = {g["name"]: g for g in suite["geometries"]}
    used = {r["geometry"] for r in suite["runs"] if r["code"] == "pkdgrav3"}
    h = cosmo["h"]
    kmin = min(2 * math.pi / (geoms[g]["box"] / h) for g in used)
    kmax = max(math.sqrt(3) * math.pi * geoms[g]["N"] / (geoms[g]["box"] / h) for g in used)
    return 0.9 * kmin, 1.1 * kmax


def ggah_cosmology(cosmo, m_nu):
    """Return ggah_mod's Cosmology of a cosmology of the suite at the total neutrino mass `m_nu` (eV)."""
    from ggah_mod.cosmology.parameters import Cosmology

    return Cosmology.create(Omega_m=cosmo["omega_m"], Omega_b=cosmo["omega_b"], h=cosmo["h"], n_s=cosmo["n_s"],
                            ln10A_s=cosmo["ln10A_s"], sum_mnu=float(m_nu),
                            nu_hierarchy="degenerate" if m_nu > 0 else "massless")


def yhe(params):
    """Return the Y_He that CLASS 3 (classy) derives from its sBBN table for these inputs."""
    import classy

    c = classy.Class()
    c.set({k: v for k, v in params.items() if k not in ("output", "P_k_max_h/Mpc", "z_max_pk")})
    c.compute()
    return float(c.get_current_derived_parameters(["YHe"])["YHe"])


def concept_param(c, p, y, a_begin, outdir):
    """Return CONCEPT's parameter file of one table."""
    cp = {"T_cmb": p["T_cmb"], "N_ur": p["N_ur"], "YHe": y}
    for k in ("N_ncdm", "deg_ncdm", "m_ncdm", "T_ncdm"):
        if k in p:
            cp[k] = int(p[k]) if k == "N_ncdm" else p[k]
    return (f"# CONCEPT class utility, written by tools/make_class_tables.py; sum m_nu = {float(c.sum_mnu)} eV\n"
            f"H0 = {float(c.h) * 100!r}*km/(s*Mpc)\n"
            f"Ωb = {float(c.Omega_b)!r}\n"
            f"Ωcdm = {float(c.Omega_cdm)!r}\n"
            f"a_begin = {a_begin!r}\n"
            f"class_params = {cp!r}\n"
            f"primordial_spectrum = {{'A_s': {float(np.exp(c.ln10A_s) * 1e-10)!r}, 'n_s': {float(c.n_s)!r}, "
            f"'pivot': {cfg.PIVOT}/Mpc}}\n"
            f"output_dirs = {{'powerspec': '{outdir}'}}\n")


def species(m_nu):
    """Return CONCEPT's species of a table: b+cdm and PKDGRAV3's linear species at this mass."""
    lin = cfg.LINEAR_SPECIES if m_nu > 0 else cfg.LINEAR_SPECIES_MASSLESS
    return "b+cdm:1, " + ", ".join(lin.split("+"))


def check(table, c, m_nu):
    """Return the densities today of a table over the critical one: b+cdm, the massive neutrinos, the total matter."""
    with h5py.File(table, "r") as f:
        bg = f["background"]
        z = bg["z"][:]
        i = int(np.argmin(np.abs(z)))
        crit = bg["rho_crit"][i]
        cb = float(bg["rho_b+cdm"][i] / crit)
        nu = float(bg["rho_ncdm[0]"][i] / crit) if "rho_ncdm[0]" in bg else 0.0
        n_k, n_a = f["perturbations/k"].shape[0], f["perturbations/a"].shape[0]
    return {"z": float(z[i]), "omega_cb": cb, "omega_nu": nu, "omega_cb_expected": float(c.Omega_m - c.Omega_nu_matter)
            if m_nu > 0 else float(c.Omega_m), "n_k": int(n_k), "n_a": int(n_a)}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--linear", type=Path, help="the directory of the tables (default $PDN_DATA/linear/c00)")
    ap.add_argument("--concept", type=Path, help="CONCEPT's directory (default $PDN_CODES/concept)")
    ap.add_argument("--nprocs", type=int, default=2, help="MPI processes of CONCEPT")
    ap.add_argument("--masses", type=float, nargs="+", default=MASSES, help="total neutrino masses, eV")
    ap.add_argument("--check-only", action="store_true", help="check the tables, do not make them")
    args = ap.parse_args(argv)
    suite = spec.load()
    cosmo = next(c for c in suite["cosmologies"] if c["id"] == "c00")
    site = site_mod.resolve()
    linear = args.linear or site.require("PDN_DATA") / "linear" / "c00"
    concept = args.concept or site.require("PDN_CODES") / "concept"
    kmin, kmax = k_range(suite, cosmo)
    a_begin = float(suite["outputs"]["a"][0])
    for m in args.masses:
        from ggah_mod.cosmology.power import class_input

        c = ggah_cosmology(cosmo, m)
        p = class_input(c)
        table = cfg.class_table_path(linear, m)
        work = table.with_suffix("")
        work.mkdir(parents=True, exist_ok=True)
        if not args.check_only:
            y = yhe(p)
            param = write_text(work / "concept.param", concept_param(c, p, y, a_begin, work))
            # a clean environment: CONCEPT's own Python, MPI and CLASS, nothing of conda
            env = {"HOME": os.environ["HOME"], "USER": os.environ.get("USER", ""), "LANG": "C.UTF-8",
                   "PATH": "/usr/local/bin:/usr/bin:/bin", "TERM": "xterm"}
            cmd = ["nice", "-n", "19", str(concept / "concept"), "-u", "class", species(m), "--kmin", f"{kmin}/Mpc",
                   "--kmax", f"{kmax}/Mpc", "--modes", str(MODES), "-p", str(param), "-n", str(args.nprocs),
                   "--local", "True"]
            with open(work / "concept.log", "w") as log:
                subprocess.run(cmd, env=env, cwd=concept, stdout=log, stderr=subprocess.STDOUT, check=True)
            with atomic_path(table) as tmp:
                os.replace(work / "class_processed.hdf5", tmp)
            meta = {"m_nu_eV": m, "cosmology": cosmo, "class_input": {k: (v if isinstance(v, str) else float(v))
                                                                    for k, v in p.items()},
                    "YHe": y, "species": species(m),
                    "pkdgrav_species": species(m)[len("b+cdm:1, "):].replace(", ", "+"),
                    "kmin_per_Mpc": kmin, "kmax_per_Mpc": kmax, "modes": MODES, "a_begin": a_begin,
                    "concept_commit": CONCEPT_COMMIT, "command": cmd}
        else:
            meta = json.loads(table.with_suffix(".json").read_text())
        meta.update(check=check(table, c, m), sha256=sha256(table))
        write_json(table.with_suffix(".json"), meta)
        ch = meta["check"]
        print(f"{table.name}: Omega_cb {ch['omega_cb']:.6f} (expected {ch['omega_cb_expected']:.6f}), Omega_nu "
              f"{ch['omega_nu']:.6f}, {ch['n_k']} modes, {ch['n_a']} times")
    return 0


if __name__ == "__main__":
    sys.exit(main())
