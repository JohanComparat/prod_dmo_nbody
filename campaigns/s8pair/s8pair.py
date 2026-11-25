"""The S8 pair: DM-only and hydrodynamical boxes at S8_Planck (1 -/+ 0.001) from one white noise.

    python s8pair.py cosmology                       # the derived cosmology, checked against config.yaml
    python s8pair.py setup <root> [--n 256]          # monofonIC configurations and every run directory
    python s8pair.py to-bigfile <ics.hdf5> <dir>     # Gadget HDF5 initial conditions to an MP-Gadget bigfile
    python s8pair.py check-ics <root>                # one white noise in every initial condition
    python s8pair.py done <root> <run>               # exit 0 once the run has its z = 0 output
    python s8pair.py analyse <root> <run>            # maps of a 5 Mpc/h slab and P(k) of each component

Lengths are comoving Mpc/h and masses Msun/h unless a name says otherwise.  The external codes are those of
config.yaml, built by nbody/{monofonic,swift,mpgadget,gadget4}/build.sh in $PDN_CODES.
"""

import argparse
import json
import math
import os
import shutil
import sys
from pathlib import Path

import numpy as np
import yaml

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
CONFIG = HERE / "config.yaml"
PAIR = ("s8m", "s8p")
RHO_CRIT = 27.7536627  # 1e10 Msun/h per (Mpc/h)^3, critical density today
MSUN_G = 1.98841e33
MPC_CM = 3.08567758149e24
PROTON_G = 1.67262192e-24
KB = 1.380649e-16
X_H = 0.752


def load_config(path=CONFIG):
    """Return config.yaml as a dictionary."""
    return yaml.safe_load(Path(path).read_text())


def derived(cfg):
    """Return the cosmology derived from the inputs of config.yaml (h, Omega_b, Omega_cdm, S8 and the pair)."""
    c = cfg["cosmology"]
    h = c["H0"] / 100.0
    ob = c["omega_b_h2"] / h**2
    out = {"h": h, "omega_b": ob, "omega_cdm": c["omega_m"] - ob, "omega_lambda": 1.0 - c["omega_m"],
           "S8_planck": c["sigma8_planck"] * math.sqrt(c["omega_m"] / 0.3)}
    for tag in PAIR:
        d = cfg["pair"][tag]["delta"]
        out[tag] = {"sigma8": c["sigma8_planck"] * (1 + d), "S8": out["S8_planck"] * (1 + d)}
    return out


def check_cosmology(cfg):
    """Raise ValueError if a derived value written in config.yaml differs from the one computed from its inputs."""
    d = derived(cfg)
    c = cfg["cosmology"]
    bad = [k for k, tol in (("h", 1e-9), ("omega_b", 1e-9), ("omega_cdm", 1e-9), ("omega_lambda", 1e-9),
                            ("S8_planck", 1e-6)) if abs(c[k] - d[k]) > tol]
    for tag in PAIR:
        for k in ("sigma8", "S8"):
            if abs(cfg["pair"][tag][k] - d[tag][k]) > 1e-6:
                bad.append(f"{tag}.{k}")
    if bad:
        raise ValueError(f"config.yaml: derived values out of date: {', '.join(bad)} ({d})")
    return d


def site_paths():
    """Return the codes, data and tables directories of this machine (PDN_CODES, S8P_DATA, S8P_TABLES)."""
    codes = Path(os.environ.get("PDN_CODES", Path.home() / "software" / "nbody_codes"))
    host = os.uname().nodename
    if "S8P_DATA" in os.environ:
        data = Path(os.environ["S8P_DATA"])
    elif host.startswith("kraken"):
        data = Path(f"/bettik/PROJECTS/{os.environ.get('PDN_PROJECT', 'pr-cosmo')}/{os.environ['USER']}"
                    "/prod_dmo_nbody_s8pair")
    else:
        data = Path.home() / "data" / "prod_dmo_nbody_s8pair"
    tables = Path(os.environ.get("S8P_TABLES", data / "tables"))
    return codes, data, tables


def particle_masses(cfg, n):
    """Return the CDM and gas particle masses of the two-fluid boxes and the DM-only mass, in Msun (no h)."""
    c = cfg["cosmology"]
    vol = cfg["ics"]["box"] ** 3
    to_msun = 1e10 / c["h"]
    return {"cdm": c["omega_cdm"] * RHO_CRIT * vol / n**3 * to_msun,
            "gas": c["omega_b"] * RHO_CRIT * vol / n**3 * to_msun,
            "dmo": c["omega_m"] * RHO_CRIT * vol / n**3 * to_msun}


# --------------------------------------------------------------------------------------------- initial conditions

IC_KINDS = {
    # name: (DoBaryons, output format, file)
    "dmo": (False, "gadget_hdf5", "ics.hdf5"),
    "hydro_swift": (True, "SWIFT", "ics.hdf5"),
    "hydro_gadget": (True, "gadget_hdf5", "ics.hdf5"),
}


def monofonic_conf(cfg, tag, kind, n, threads=16):
    """Return the monofonIC configuration of initial condition `kind` at pair member `tag` with n^3 cells."""
    c, ic = cfg["cosmology"], cfg["ics"]
    baryons, fmt, fname = IC_KINDS[kind]
    yes = lambda b: "yes" if b else "no"  # noqa: E731
    return f"""# s8pair {tag} {kind}: written by s8pair.py setup; one seed for every initial condition of the campaign
[setup]
GridRes         = {n}
BoxLength       = {ic['box']}
zstart          = {ic['z_start']}
LPTorder        = {ic['lpt_order']}
DoBaryons       = {yes(baryons)}
DoBaryonVrel    = no
DoFixing        = {yes(ic['fixed_amplitudes'])}
DoInversion     = no
DoRemoveCornerModes = no
ParticleLoad    = sc

[cosmology]
ParameterSet    = none
Omega_m         = {c['omega_m']}
Omega_b         = {c['omega_b']}
Omega_L         = {c['omega_lambda']}
H0              = {c['H0']}
n_s             = {c['n_s']}
sigma_8         = {cfg['pair'][tag]['sigma8']}
Tcmb            = {c['T_cmb']}
N_ur            = {c['N_ur']}
m_nu1           = 0.0
m_nu2           = 0.0
m_nu3           = 0.0
w_0             = -1.0
w_a             = 0.0
ZeroRadiation   = true
transfer        = CLASS
ztarget         = {ic['z_target']}

[random]
generator       = {ic['generator']}
seed            = {ic['seed']}

[execution]
NumThreads      = {threads}

[output]
format          = {fmt}
filename        = {fname}
UseLongids      = true
"""


# ------------------------------------------------------------------------------------------------ code parameters

def output_list(cfg):
    """Return the output scale factors, increasing."""
    return sorted(1.0 / (1.0 + z) for z in cfg["outputs_z"])


def gadget4_files(cfg, n, ic_file, out_dir):
    """Return (Config.sh, parameter file) of the DM-only GADGET-4 run, from prod_dmo_nbody.config.gadget."""
    sys.path.insert(0, str(REPO))
    from prod_dmo_nbody.config import gadget

    c, ic = cfg["cosmology"], cfg["ics"]
    config = gadget.config_sh(n, pmgrid=2 * n, ngenic=False, lightcone=False)
    spacing = ic["box"] / n
    p = gadget.params(run_id=f"s8pair dmo n{n}", box=ic["box"], n=n, seed=ic["seed"], omega_m=c["omega_m"],
                      omega_b=0.0, h=c["h"], sigma8=0.0, output_dir=str(out_dir),
                      outputs_file=str(out_dir / "outputs.txt"), pk_file="", softening=spacing / 25.0,
                      max_mem_mb=3000, n_files=1, max_files_io=1, max_step=0.01, time_limit_s=3600,
                      ic_file=str(ic_file).removesuffix(".hdf5"), a_begin=1.0 / (1.0 + ic["z_start"]))
    # the softening of the hydrodynamical runs: 1/25 of the mean spacing comoving, at most 0.26 of it physical
    p["SofteningMaxPhysClass0"] = f"{spacing / 25.0 * 0.2593:.6g}"
    return config, gadget.format_params(p, header=f"s8pair dmo, {n}^3, written by s8pair.py setup")


def swift_softening(cfg, n):
    """Return the comoving and maximal physical softenings of CAMELS SWIFT-EAGLE, in Mpc (no h), for n^3.

    CAMELS sets 0.005820625 and 0.00150938634 Mpc at h = 0.6711 and 256^3 in 25 Mpc/h, i.e. 1/25 of the
    mean spacing comoving and 0.2593 of that at most in physical units; the same fractions are kept here.
    """
    eps = cfg["ics"]["box"] / n / 25.0 / cfg["cosmology"]["h"]
    return eps, eps * 0.00150938634 / 0.005820625


class _SwiftDumper(yaml.SafeDumper):
    """YAML for SWIFT's parser: mappings in block style, sequences inline ([a, b]), the only lists it reads."""


_SwiftDumper.add_representer(list, lambda d, v: d.represent_sequence("tag:yaml.org,2002:seq", v, flow_style=True))


def swift_yaml(p):
    """Return the text of a SWIFT parameter file of the dictionary `p`."""
    return yaml.dump(p, Dumper=_SwiftDumper, sort_keys=False, default_flow_style=False)


def _drop(d, *keys):
    for k in keys:
        d.pop(k, None)


def swift_params(cfg, model, n, ic_file, tables, base):
    """Return the SWIFT parameters of `model` (camels or flamingo) as a dictionary, from its base file `base`."""
    c = cfg["cosmology"]
    if Path(base).exists():
        text = Path(base).read_text()
    else:  # before the build: the same file from the checkout of SWIFT, at the commit built
        import subprocess
        codes = site_paths()[0]
        rel = str(base).split("/src/", 1)[1]
        text = subprocess.run(["git", "-C", str(codes / "swift"), "show",
                               f"{cfg['codes']['swift-' + model]['commit']}:{rel}"],
                              check=True, capture_output=True, text=True).stdout
    p = yaml.safe_load(text)
    m = particle_masses(cfg, n)
    eps_c, eps_p = swift_softening(cfg, n)
    p["Cosmology"].update({"Omega_cdm": c["omega_cdm"], "Omega_b": c["omega_b"], "Omega_lambda": c["omega_lambda"],
                           "h": c["h"], "a_begin": 1.0 / (1.0 + cfg["ics"]["z_start"]), "a_end": 1.0,
                           "Omega_r": 0.0, "N_ur": 0.0, "N_nu": 0})
    _drop(p["Cosmology"], "T_nu_0", "M_nu_eV", "deg_nu", "Omega_m")
    p["Gravity"].update({"comoving_DM_softening": eps_c, "comoving_baryon_softening": eps_c,
                         "max_physical_DM_softening": eps_p, "max_physical_baryon_softening": eps_p,
                         "mesh_side_length": n})
    _drop(p["Gravity"], "comoving_nu_softening", "max_physical_nu_softening")
    p["InitialConditions"].update({"file_name": str(ic_file), "periodic": 1})
    p["MetaData"] = {"run_name": f"s8pair_{model}"}
    snap = p["Snapshots"]
    snap.update({"basename": "snap", "output_list_on": 1, "output_list": "./output_list.txt",
                 "select_output_on": 0, "subdir": ".", "invoke_fof": 0, "distributed": 0})
    _drop(snap, "select_output")
    p["Restarts"].update({"enable": 1, "save": 1, "onexit": 1, "delta_hours": 2.0, "subdir": "restart",
                          "resubmit_on_exit": 0, "max_run_time": 47.0})
    _drop(p["Restarts"], "resubmit_command")
    p["PS2020Cooling"]["dir_name"] = str(tables / "UV_dust1_CR1_G1_shield1.hdf5")
    p["EAGLEFeedback"]["filename"] = str(tables / "yieldtables") + "/"
    p["Stars"]["luminosity_filename"] = str(tables / "photometry")
    # four times the initial gas particle mass, as both CAMELS (0.00756) and FLAMINGO (0.05 at m8) set it
    p["SPH"]["particle_splitting_mass_threshold"] = float(f"{4 * m['gas'] / 1e10:.6g}")
    p["SPH"]["h_max"] = 0.5
    p["Scheduler"]["max_top_level_cells"] = 16
    _drop(p["Scheduler"], "nr_queues")
    if model == "camels":
        p["InitialConditions"]["generate_gas_in_ics"] = 0  # the initial conditions carry the gas (two fluids)
    else:
        _drop(p, "Neutrino", "PowerSpectrum", "LightconeCommon", "Lightcone0", "Lightcone1")
        p["XrayEmissivity"]["xray_table_path"] = str(tables / "X_Ray_tables_flamingo.hdf5")
        # FLAMINGO nibbles down to half the initial gas mass (0.67e8 Msun of 1.34e8 at m8)
        p["EAGLEAGN"]["min_gas_mass_for_nibbling_Msun"] = float(f"{0.5 * m['gas']:.4g}")
        p["Statistics"]["scale_factor_first"] = 1.0 / (1.0 + cfg["ics"]["z_start"]) * 1.0001
    return p


ASTRID_BASE = """\
# Astrid model of CAMELS (Ni et al. 2023, ApJ 959, 136, Sec. 2; Ni et al. 2022, MNRAS 513, 670) on MP-Gadget.
# CAMELS has not published its paramfile.gadget; the values below are those the paper states, the others the
# MP-Gadget defaults of the commit built (gadget/params.c), which carry the Astrid production values.
InitCondFile = {ic}
OutputDir = output
SnapshotFileBase = PART
FOFFileBase = PIG
OutputList = {outputs}
TimeLimitCPU = {time_limit}
TimeMax = 1.0
MaxMemSizePerNode = {mem_mb}
EnableAggregatedIO = 1

Omega0 = {omega_m}
OmegaLambda = {omega_l}
OmegaBaryon = {omega_b}
HubbleParam = {h}
CMBTemperature = {tcmb}
RadiationOn = 0              # as every run of the campaign (monofonIC ZeroRadiation)
MassiveNuLinRespOn = 0

CoolingOn = 1
TreeCoolFile = {treecool}
MetalCoolFile = {metalcool}
SelfShieldingOn = 1
HydroOn = 1
DensityIndependentSphOn = 1  # pressure-entropy SPH
DensityKernelType = quintic
MinGasTemp = 5.0
GravitySoftening = 0.03333333 # 1/30 of the mean spacing (MP-Gadget default)

StarformationOn = 1
StarformationCriterion = density,h2   # H2 fraction from metallicity and column density (Krumholz & Gnedin 2011)
MetalReturnOn = 1
WindOn = 1
WindModel = ofjt10,isotropic
WindSigma0 = 353.0           # sigma_0,fid (km/s)
WindSpeedFactor = 3.7        # kappa_w; A_SN2 = 1
WindEnergyFraction = 1.0     # A_SN1 = 1
MaxWindFreeTravelTime = 60   # Myr
WindFreeTravelLength = 20    # kpc
WindFreeTravelDensFac = 0.1  # recouple when the density drops by 10

SnapshotWithFOF = 1
FOFHaloLinkingLength = 0.2
FOFHaloMinLength = 32
BlackHoleOn = 1
SeedBlackHoleMass = 5.0e-5          # 5e5 Msun/h (CAMELS; BlueTides seeding)
MaxSeedBlackHoleMass = 0            # one seed mass, no power law
MinFoFMassForNewSeed = 5            # haloes of 5e10 Msun/h
TimeBetweenSeedingSearch = 1.03
BlackHoleAccretionFactor = 100.0    # Bondi boost alpha
BlackHoleEddingtonFactor = 2.0      # accretion capped at 2 L_Edd
BlackHoleFeedbackFactor = 0.05      # thermal epsilon_f; A_AGN2 = 1
BlackHoleFeedbackMethod = spline | mass
BlackHoleNgbFactor = 2.0            # feedback sphere of twice the SPH kernel
BlackHoleKineticOn = 1
BHKE_EddingtonThrFactor = 0.05      # chi_thr,max
BHKE_EffCap = 0.05                  # epsilon_f,kin,max; A_AGN1 = 1
BHKE_InjEnergyThr = 5               # f_re
BlackHoleRepositionEnabled = 1      # CAMELS: BlueTides dynamics (repositioning), no dynamical friction
BH_DynFrictionMethod = 0
WriteBlackHoleDetails = 0
"""


def astrid_params(cfg, n, ic_dir, codes, time_limit_s=170000, mem_mb=120000):
    """Return the text of paramfile.gadget of the Astrid run."""
    c = cfg["cosmology"]
    ex = Path(codes) / Path(cfg["codes"]["mpgadget"]["build"]).parent / "src" / "examples"
    return ASTRID_BASE.format(ic=ic_dir, outputs=",".join(f"{a:.7f}" for a in output_list(cfg)),
                              time_limit=int(time_limit_s), mem_mb=int(mem_mb), omega_m=c["omega_m"],
                              omega_l=c["omega_lambda"], omega_b=c["omega_b"], h=c["h"], tcmb=c["T_cmb"],
                              treecool=ex / "TREECOOL_fg20_eff_default.dat", metalcool=ex / "cooling_metal_UVB")


def setup(root, n, cfg=None, codes=None, tables=None, ics_from=None):
    """Write the monofonIC configurations and every run directory of the campaign under `root`; return the plan.

    With `ics_from`, the runs read the initial conditions of that root (same n) and none are written here.
    """
    cfg = cfg or load_config()
    check_cosmology(cfg)
    c_codes, _, c_tables = site_paths()
    codes, tables = codes or c_codes, tables or c_tables
    root = Path(root)
    plan = {"root": str(root), "n": n, "ics": {}, "runs": {}}
    for tag in PAIR:
        for kind, (_, _, fname) in IC_KINDS.items():
            d = Path(ics_from or root) / "ics" / f"{kind}_{tag}"
            if ics_from is None:
                d.mkdir(parents=True, exist_ok=True)
                _write(d / "monofonic.conf", monofonic_conf(cfg, tag, kind, n))
            plan["ics"][f"{kind}_{tag}"] = str(d / fname)
    if ics_from is not None:
        plan["ics_from"] = str(ics_from)
    scales = output_list(cfg)
    for tag in PAIR:
        # DM-only, GADGET-4
        d = root / "runs" / f"dmo_{tag}"
        (d / "output").mkdir(parents=True, exist_ok=True)
        config, params = gadget4_files(cfg, n, plan["ics"][f"dmo_{tag}"], d / "output")
        _write(d / "Config.sh", config)
        _write(d / "param.txt", params)
        _write(d / "output" / "outputs.txt", "".join(f"{a:.7f}\n" for a in scales))
        sys.path.insert(0, str(REPO))
        from prod_dmo_nbody.config import gadget
        plan["runs"][f"dmo_{tag}"] = {"code": "gadget4", "dir": str(d),
                                      "build": str(codes / "builds" / f"gadget4-{gadget.config_hash(config)}")}
        # SWIFT, CAMELS SWIFT-EAGLE and FLAMINGO
        for model, run in (("camels", "eagle"), ("flamingo", "flamingo")):
            d = root / "runs" / f"{run}_{tag}"
            d.mkdir(parents=True, exist_ok=True)
            base = (HERE / "params" / "camels_swift_eagle_1P_p1_0.yml" if model == "camels"
                    else codes / "builds" / "swift-flamingo-v2026.04" / "src" / "examples" / "FLAMINGO" / "L1_m8"
                    / "flamingo.yml")
            p = swift_params(cfg, model, n, plan["ics"][f"hydro_swift_{tag}"], tables, base)
            _write(d / "params.yml", f"# s8pair {run} {tag}, {n}^3: written by s8pair.py setup from {base}\n"
                   + swift_yaml(p))
            _write(d / "output_list.txt", "# Redshift\n" + "".join(f"{z:.6f}\n" for z in sorted(cfg["outputs_z"],
                                                                                                reverse=True)))
            plan["runs"][f"{run}_{tag}"] = {"code": f"swift-{model}", "dir": str(d),
                                           "build": str(codes / cfg["codes"][f"swift-{model}"]["build"])}
        # Astrid, MP-Gadget
        d = root / "runs" / f"astrid_{tag}"
        d.mkdir(parents=True, exist_ok=True)
        ic_dir = Path(plan["ics"][f"hydro_gadget_{tag}"]).parent / "IC"
        _write(d / "paramfile.gadget", astrid_params(cfg, n, ic_dir, codes))
        plan["runs"][f"astrid_{tag}"] = {"code": "mpgadget", "dir": str(d),
                                         "build": str(codes / cfg["codes"]["mpgadget"]["build"])}
    _write(root / "plan.json", json.dumps(plan, indent=1) + "\n")
    _write(root / "config.yaml", CONFIG.read_text())
    return plan


def _write(path, text):
    """Write `text` to `path` atomically (temporary file and rename)."""
    path = Path(path)
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(text)
    tmp.replace(path)


# ------------------------------------------------------------------------------------------------------- bigfile

def _attr_line(name, value):
    """Return one line of a bigfile attr-v2 file for a numpy scalar or array `value`."""
    a = np.atleast_1d(np.asarray(value))
    if a.dtype.kind in "SU":
        raw = str(value).encode()
        return f"{name} |S1 {len(raw)} {raw.hex().upper()} #HUMANE [ {value} ]\n"
    a = a.astype(a.dtype.newbyteorder("<"))
    dt = a.dtype.str
    human = " ".join(f"{x:g}" if a.dtype.kind == "f" else str(x) for x in a)
    return f"{name} {dt} {a.size} {a.tobytes().hex().upper()} #HUMANE [ {human} ]\n"


def write_block(root, name, data=None, attrs=None):
    """Write one bigfile block `root/name` holding `data` (n x m or n) in one file, with attributes `attrs`."""
    d = Path(root) / name
    d.mkdir(parents=True, exist_ok=True)
    if data is None:
        header = "DTYPE: <i8\nNMEMB: 0\nNFILE: 0\n"
    else:
        a = np.ascontiguousarray(data)
        a = a.astype(a.dtype.newbyteorder("<"), copy=False)
        nmemb = 1 if a.ndim == 1 else a.shape[1]
        raw = a.tobytes()
        (d / "000000").write_bytes(raw)
        s = int(np.frombuffer(raw, dtype=np.uint8).sum(dtype=np.uint64)) & 0xFFFFFFFF
        r = (s & 0xFFFF) + (s >> 16)
        sysv = (r & 0xFFFF) + (r >> 16)
        header = f"DTYPE: {a.dtype.str}\nNMEMB: {nmemb}\nNFILE: 1\n000000: {a.shape[0]} : {s} : {sysv}\n"
    (d / "header").write_text(header)
    (d / "attr-v2").write_text("".join(_attr_line(k, v) for k, v in (attrs or {}).items()))


def read_block(root, name):
    """Return the data of bigfile block `root/name` (every file, concatenated)."""
    d = Path(root) / name
    lines = (d / "header").read_text().split("\n")
    dtype = np.dtype(lines[0].split(":", 1)[1].strip())
    nmemb = int(lines[1].split(":", 1)[1])
    nfile = int(lines[2].split(":", 1)[1])
    parts = [np.fromfile(d / f"{i:06X}", dtype=dtype) for i in range(nfile)]
    a = np.concatenate(parts) if parts else np.zeros(0, dtype)
    return a.reshape(-1, nmemb) if nmemb > 1 else a


def read_attrs(root, name):
    """Return the attributes of bigfile block `root/name` as a dictionary of numpy arrays."""
    out = {}
    f = Path(root) / name / "attr-v2"
    for line in f.read_text().splitlines() if f.exists() else []:
        k, dt, n, raw = line.split()[:4]
        if dt.endswith("S1") or dt.endswith("a1"):
            out[k] = bytes.fromhex(raw).decode()
        else:
            out[k] = np.frombuffer(bytes.fromhex(raw), dtype=np.dtype(dt))
    return out


def to_bigfile(hdf5_file, out_dir, cfg=None):
    """Convert monofonIC's Gadget HDF5 two-fluid initial conditions to the bigfile that MP-Gadget reads.

    Positions go from Mpc/h to kpc/h (MP-Gadget's default units, those of CAMELS Astrid); velocities keep
    Gadget's IC convention v_pec / sqrt(a) in km/s, flagged with UsePeculiarVelocity = 0, which MP-Gadget
    converts on reading (petaio.c); masses in 1e10 Msun/h, from MassTable or the Masses block.
    """
    import h5py

    cfg = cfg or load_config()
    c = cfg["cosmology"]
    out_dir = Path(out_dir)
    tmp = out_dir.with_name(out_dir.name + ".tmp")
    shutil.rmtree(tmp, ignore_errors=True)
    with h5py.File(hdf5_file, "r") as f:
        h = dict(f["Header"].attrs)
        ntot = np.zeros(6, np.uint64)
        mass = np.zeros(6, np.float64)
        for t in range(6):
            g = f"PartType{t}"
            if g not in f:
                continue
            ntot[t] = f[g]["Coordinates"].shape[0]
            mass[t] = float(np.asarray(h["MassTable"])[t])
            write_block(tmp, f"{t}/Position", f[g]["Coordinates"][:].astype(np.float64) * 1000.0)
            write_block(tmp, f"{t}/Velocity", f[g]["Velocities"][:].astype(np.float32))
            write_block(tmp, f"{t}/ID", f[g]["ParticleIDs"][:].astype(np.uint64))
            if mass[t] <= 0:
                write_block(tmp, f"{t}/Mass", f[g]["Masses"][:].astype(np.float32))
        a = float(h["Time"])
        box = float(h["BoxSize"]) * 1000.0
    write_block(tmp, "Header", None, {
        "TotNumPart": ntot, "TotNumPartInit": ntot, "MassTable": mass, "Time": np.float64(a),
        "TimeIC": np.float64(a), "BoxSize": np.float64(box), "Omega0": np.float64(c["omega_m"]),
        "OmegaBaryon": np.float64(c["omega_b"]), "OmegaLambda": np.float64(c["omega_lambda"]),
        "HubbleParam": np.float64(c["h"]), "UsePeculiarVelocity": np.int32(0),
        "UnitLength_in_cm": np.float64(3.085678e21), "UnitMass_in_g": np.float64(1.989e43),
        "UnitVelocity_in_cm_per_s": np.float64(1e5)})
    shutil.rmtree(out_dir, ignore_errors=True)
    tmp.replace(out_dir)
    return {"N": ntot.tolist(), "MassTable": mass.tolist(), "Time": a, "BoxSize_kpc_h": box}


# ----------------------------------------------------------------------------------------------- the phase check

def _lattice_field(pos, ids, box, n, offset_ids, shift):
    """Return the x, y, z displacement fields on the n^3 Lagrangian lattice, ordered by ID (monofonIC sc load)."""
    idx = (ids.astype(np.int64) - offset_ids)
    if idx.min() < 0 or idx.max() >= n**3 or np.unique(idx).size != n**3:
        raise ValueError("particle IDs are not one sc lattice of n^3")
    i, j, k = idx // (n * n), (idx // n) % n, idx % n
    dx = box / n
    q = (np.stack([i, j, k], axis=1) + shift) * dx
    psi = pos - q
    psi -= box * np.round(psi / box)
    out = np.zeros((3, n, n, n), np.float64)
    for ax in range(3):
        out[ax][i, j, k] = psi[:, ax]
    return out


def read_ic_species(path, n, box_mpc_h):
    """Return {species: (3, n, n, n) displacement fields in Mpc/h} of a monofonIC file (Gadget HDF5 or SWIFT).

    The CDM (PartType1) sits on the lattice (i, j, k) dx, the gas (PartType0) on the lattice shifted by dx/2 along
    each axis (monofonIC's second sc lattice); the IDs are offset + (i n + j) n + k.  SWIFT files store Mpc without
    h, which the ratio of the box sizes converts.
    """
    import h5py

    out = {}
    with h5py.File(path, "r") as f:
        to_mpch = box_mpc_h / float(np.atleast_1d(f["Header"].attrs["BoxSize"])[0])
        for t, name in ((1, "cdm"), (0, "gas")):
            g = f"PartType{t}"
            if g not in f:
                continue
            ids = f[g]["ParticleIDs"][:]
            pos = f[g]["Coordinates"][:].astype(np.float64) * to_mpch
            off = (int(ids.min()) // n**3) * n**3
            out[name] = _lattice_field(pos, ids, box_mpc_h, n, off, 0.5 if t == 0 else 0.0)
    return out


def _modes(field, n, shift):
    """Return the Fourier modes of the three components of a lattice field, the lattice shift `shift` (in cells)
    divided out so that fields on the two sc lattices compare at the same points."""
    k = 2 * np.pi * np.fft.fftfreq(n)
    kz = 2 * np.pi * np.fft.rfftfreq(n)
    phase = np.exp(-1j * shift * (k[:, None, None] + k[None, :, None] + kz[None, None, :]))
    return [np.fft.rfftn(field[ax]) * phase for ax in range(3)]


def phase_compare(fa, fb, box, n, shift_a=0.0, shift_b=0.0, kmax_frac=0.5):
    """Compare two displacement fields mode by mode: phases and the amplitude ratio in shells of k.

    Returns the largest and the power-weighted rms phase difference (radians) of the modes with
    |k| < kmax_frac k_Nyquist, the median and 1-99 per cent range of the amplitude ratio, its mean and spread in
    eight k-shells, and the correlation coefficient of the real-space fields.  Two independent white noises give
    an rms phase difference of pi/sqrt(3) = 1.8 rad.
    """
    kf = 2 * np.pi / box
    kx = np.fft.fftfreq(n, 1.0 / n)
    kz = np.fft.rfftfreq(n, 1.0 / n)
    kk = np.sqrt(kx[:, None, None] ** 2 + kx[None, :, None] ** 2 + kz[None, None, :] ** 2)
    sel = (kk > 0) & (kk < kmax_frac * n / 2)
    ma, mb = _modes(fa, n, shift_a), _modes(fb, n, shift_b)
    dphi, ratio, wts, ks = [], [], [], []
    for ax in range(3):
        a, b = ma[ax][sel], mb[ax][sel]
        good = (np.abs(a) > 0) & (np.abs(b) > 0)
        r = a[good] / b[good]
        dphi.append(np.angle(r))
        ratio.append(np.abs(r))
        wts.append(np.abs(b[good]) ** 2)
        ks.append(kk[sel][good])
    dphi, ratio, wts, ks = map(np.concatenate, (dphi, ratio, wts, ks))
    edges = np.linspace(0, kmax_frac * n / 2, 9)
    shells = []
    for lo, hi in zip(edges[:-1], edges[1:], strict=True):
        m = (ks >= lo) & (ks < hi)
        if m.any():
            shells.append({"k_h_Mpc": float(0.5 * (lo + hi) * kf), "ratio_mean": float(ratio[m].mean()),
                           "ratio_std": float(ratio[m].std()), "n_modes": int(m.sum())})
    return {"max_abs_dphi_rad": float(np.abs(dphi).max()),
            "rms_dphi_rad_power_weighted": float(np.sqrt(np.sum(wts * dphi**2) / np.sum(wts))),
            "ratio_median": float(np.median(ratio)),
            "ratio_p01_p99": [float(np.percentile(ratio, 1)), float(np.percentile(ratio, 99))],
            "shells": shells, "corrcoef": float(np.corrcoef(fa.ravel(), fb.ravel())[0, 1])}


def check_ics(root, cfg=None, tol_dphi=0.05, tol_ratio=2e-4):
    """Check that every initial condition of the campaign under `root` carries the same white noise.

    Every species of every file is compared with the DM-only box at S8- mode by mode (the gas with its half-cell
    lattice shift divided out); the members of the pair are compared with each other, species by species, where
    the amplitude ratio must be sigma8+/sigma8- in every k-shell.  Passed when every power-weighted rms phase
    difference is below `tol_dphi` and every shell ratio of the pair within `tol_ratio` of sigma8+/sigma8-.
    Writes and returns <root>/ics_check.json.
    """
    cfg = cfg or load_config()
    plan = json.loads((Path(root) / "plan.json").read_text())
    n, box = plan["n"], cfg["ics"]["box"]
    fields = {}
    for name, path in plan["ics"].items():
        for s, f in read_ic_species(path, n, box).items():
            fields[f"{name}:{s}"] = f
    shift = {k: (0.5 if k.endswith(":gas") else 0.0) for k in fields}
    s_ratio = cfg["pair"]["s8p"]["sigma8"] / cfg["pair"]["s8m"]["sigma8"]
    ref = "dmo_s8m:cdm"
    res = {"n": n, "sigma8_ratio_expected": s_ratio, "comparisons": {}, "pair_ratio_worst_dev": 0.0}
    for k in fields:
        if k != ref:
            res["comparisons"][f"{k} / {ref}"] = phase_compare(fields[k], fields[ref], box, n, shift[k], shift[ref])
    for k in fields:
        if "_s8p:" in k:
            other = k.replace("_s8p:", "_s8m:")
            c = phase_compare(fields[k], fields[other], box, n, shift[k], shift[other])
            res["comparisons"][f"{k} / {other}"] = c
            dev = max(abs(sh["ratio_mean"] - s_ratio) for sh in c["shells"])
            res["pair_ratio_worst_dev"] = max(res["pair_ratio_worst_dev"], dev)
    res["worst_rms_dphi_rad"] = max(v["rms_dphi_rad_power_weighted"] for v in res["comparisons"].values())
    res["passed"] = bool(res["worst_rms_dphi_rad"] < tol_dphi and res["pair_ratio_worst_dev"] < tol_ratio)
    _write(Path(root) / "ics_check.json", json.dumps(res, indent=1) + "\n")
    return res


# ------------------------------------------------------------------------------------------------------ analysis

def _cic3(pos, w, box, n):
    """Return the cloud-in-cell density of weights `w` at positions `pos` on an n^3 mesh (float64)."""
    g = pos / box * n
    i0 = np.floor(g).astype(np.int64)
    f = g - i0
    out = np.zeros(n**3, np.float64)
    for dx in (0, 1):
        wx = f[:, 0] if dx else 1 - f[:, 0]
        for dy in (0, 1):
            wy = f[:, 1] if dy else 1 - f[:, 1]
            for dz in (0, 1):
                wz = f[:, 2] if dz else 1 - f[:, 2]
                idx = (((i0[:, 0] + dx) % n) * n + (i0[:, 1] + dy) % n) * n + (i0[:, 2] + dz) % n
                out += np.bincount(idx, weights=w * wx * wy * wz, minlength=n**3)
    return out.reshape(n, n, n)


def power_spectrum(pos, w, box, n):
    """Return (k [h/Mpc], P(k) [(Mpc/h)^3], modes) of the weights `w` at `pos`, CIC with its window divided out."""
    rho = _cic3(pos, w, box, n)
    delta = rho / rho.mean() - 1.0
    dk = np.fft.rfftn(delta)
    kx = np.fft.fftfreq(n, 1.0 / n)
    kz = np.fft.rfftfreq(n, 1.0 / n)
    win = (np.sinc(kx / n)[:, None, None] * np.sinc(kx / n)[None, :, None] * np.sinc(kz / n)[None, None, :]) ** 2
    p = np.abs(dk / win) ** 2 * box**3 / n**6
    kk = np.sqrt(kx[:, None, None] ** 2 + kx[None, :, None] ** 2 + kz[None, None, :] ** 2)
    # the half-plane of rfftn counts the modes kz > 0 twice
    mult = np.full(kz.size, 2.0)
    mult[0] = 1.0
    if n % 2 == 0:
        mult[-1] = 1.0
    mult = np.broadcast_to(mult[None, None, :], kk.shape)
    edges = np.arange(0.5, n // 2 + 1, 1.0)
    ib = np.digitize(kk.ravel(), edges)
    nb = edges.size + 1
    cnt = np.bincount(ib, weights=mult.ravel(), minlength=nb)
    ps = np.bincount(ib, weights=(p * mult).ravel(), minlength=nb)
    ks = np.bincount(ib, weights=(kk * mult).ravel(), minlength=nb)
    m = (cnt > 0) & (np.arange(nb) > 0) & (np.arange(nb) < edges.size)
    kf = 2 * np.pi / box
    return ks[m] / cnt[m] * kf, ps[m] / cnt[m], cnt[m]


def _cic2(x, y, w, box, n):
    g = np.stack([x, y], 1) / box * n
    i0 = np.floor(g).astype(np.int64)
    f = g - i0
    out = np.zeros(n * n, np.float64)
    for dx in (0, 1):
        wx = f[:, 0] if dx else 1 - f[:, 0]
        for dy in (0, 1):
            wy = f[:, 1] if dy else 1 - f[:, 1]
            idx = ((i0[:, 0] + dx) % n) * n + (i0[:, 1] + dy) % n
            out += np.bincount(idx, weights=w * wx * wy, minlength=n * n)
    return out.reshape(n, n)


def read_snapshot(code, path, cfg):
    """Return {component: dict(pos [Mpc/h], mass [Msun/h], and for gas T [K], ne [N_e per particle], vol [(Mpc/h)^3
    physical-free comoving], P [erg/cm^3 physical])} and the scale factor of one snapshot of `code`."""
    h = cfg["cosmology"]["h"]
    comp = {}
    if code == "mpgadget":
        hd = read_attrs(path, "Header")
        a = float(hd["Time"][0])
        mt = hd["MassTable"]
        for t, name in ((1, "dm"), (0, "gas"), (4, "stars"), (5, "bh")):
            if not (Path(path) / f"{t}/Position").exists():
                continue
            pos = read_block(path, f"{t}/Position") / 1000.0
            m = (read_block(path, f"{t}/Mass").astype(np.float64) if (Path(path) / f"{t}/Mass").exists()
                 else np.full(len(pos), mt[t])) * 1e10
            d = {"pos": pos, "mass": m}
            if t == 0:
                u = read_block(path, "0/InternalEnergy").astype(np.float64)  # (km/s)^2
                xe = read_block(path, "0/ElectronAbundance").astype(np.float64)
                rho = read_block(path, "0/Density").astype(np.float64)  # 1e10 Msun/h / (kpc/h)^3 comoving
                mu = 4.0 / (1 + 3 * X_H + 4 * X_H * xe)
                d["T"] = (2.0 / 3.0) * u * 1e10 * mu * PROTON_G / KB
                rho_cgs = rho * 1e10 * MSUN_G / h / (MPC_CM / 1000.0 / h) ** 3 / a**3
                d["P"] = (2.0 / 3.0) * rho_cgs * u * 1e10
                d["vol"] = m / (rho * 1e10 * 1e9)  # comoving (Mpc/h)^3
                d["ne"] = xe * X_H * m / h * MSUN_G / PROTON_G
            comp[name] = d
        return comp, a
    import h5py

    files = sorted(Path(path).parent.glob(Path(path).name.replace(".hdf5", "*.hdf5"))) or [Path(path)]
    acc = {}
    for fn in files:
        with h5py.File(fn, "r") as f:
            hd = dict(f["Header"].attrs)
            a = float(np.atleast_1d(hd.get("Scale-factor", hd.get("Time")))[0])
            for t, name in ((1, "dm"), (0, "gas"), (4, "stars"), (5, "bh")):
                g = f"PartType{t}"
                if g not in f or f[g]["Coordinates"].shape[0] == 0:
                    continue
                dd = acc.setdefault(name, {})
                if code == "gadget4":
                    pos = f[g]["Coordinates"][:].astype(np.float64)
                    mt = float(np.atleast_1d(hd["MassTable"])[t])
                    m = (f[g]["Masses"][:].astype(np.float64) if "Masses" in f[g] else np.full(len(pos), mt)) * 1e10
                    dd.setdefault("pos", []).append(pos)
                    dd.setdefault("mass", []).append(m)
                    continue

                def phys(ds, g=g):  # SWIFT: value in physical CGS through the dataset's own conversion factor
                    x = f[g][ds][:].astype(np.float64)
                    return x * float(f[g][ds].attrs["Conversion factor to physical CGS (including cosmological "
                                                    "corrections)"][0])

                pos = f[g]["Coordinates"][:].astype(np.float64) * h  # comoving Mpc -> Mpc/h
                mass_cgs = phys("Masses")
                dd.setdefault("pos", []).append(pos)
                dd.setdefault("mass", []).append(mass_cgs / MSUN_G * h)
                if t == 0:
                    rho = phys("Densities")
                    dd.setdefault("T", []).append(f[g]["Temperatures"][:].astype(np.float64))
                    dd.setdefault("P", []).append(phys("Pressures"))
                    dd.setdefault("vol", []).append(mass_cgs / rho / (MPC_CM / h) ** 3 / a**3)
                    dd.setdefault("ne", []).append(phys("ElectronNumberDensities") * mass_cgs / rho)
    for name, dd in acc.items():
        comp[name] = {k: np.concatenate(v) for k, v in dd.items()}
    return comp, a


def snapshot_path(code, run_dir, a_target):
    """Return the output of a run of `code` whose scale factor is nearest `a_target` (within 1e-3).

    GADGET-4 and SWIFT number their outputs from the output list; MP-Gadget also numbers the snapshots it writes
    at the end of each job, so its outputs are found from their headers.
    """
    import h5py

    run_dir = Path(run_dir)
    if code == "gadget4":
        cands = sorted((run_dir / "output").glob("snapshot_*.hdf5"))
    elif code == "mpgadget":
        cands = sorted((run_dir / "output").glob("PART_[0-9][0-9][0-9]"))
    else:
        cands = sorted(run_dir.glob("snap_[0-9][0-9][0-9][0-9].hdf5"))
    best, err = None, 1e-3
    for c in cands:
        if code == "mpgadget":
            a = float(read_attrs(c, "Header")["Time"][0])
        else:
            with h5py.File(c, "r") as f:
                hd = f["Header"].attrs
                a = float(np.atleast_1d(hd["Scale-factor"] if "Scale-factor" in hd else hd["Time"])[0])
        if abs(a - a_target) < err:
            best, err = c, abs(a - a_target)
    if best is None:
        raise FileNotFoundError(f"{run_dir}: no output at a = {a_target}")
    return best


def analyse(root, run, cfg=None):
    """Write the maps and power spectra of `run` (plan.json of `root`) into <run>/analysis/."""
    cfg = cfg or load_config()
    plan = json.loads((Path(root) / "plan.json").read_text())
    r = plan["runs"][run]
    code = r["code"] if r["code"] in ("gadget4", "mpgadget") else "swift"
    box = cfg["ics"]["box"]
    an = cfg["analysis"]
    npix, slab, nmesh = an["map_pixels"], an["slab_thickness"], an["pk_mesh"]
    out = Path(r["dir"]) / "analysis"
    out.mkdir(exist_ok=True)
    summary = {}
    for a_out in output_list(cfg):
        comp, a = read_snapshot(code, snapshot_path(code, r["dir"], a_out), cfg)
        z = 1.0 / a - 1.0
        stem = f"z{z:.2f}"
        # power spectra: total matter and each component
        allpos = np.concatenate([c["pos"] for c in comp.values()]) % box
        allm = np.concatenate([c["mass"] for c in comp.values()])
        cols, names = [], []
        k, ptot, nm = power_spectrum(allpos, allm, box, nmesh)
        cols += [k, nm, ptot]
        names += ["k_h_Mpc", "n_modes", "P_total"]
        for name, c in comp.items():
            if len(c["mass"]) > 1000:
                cols.append(power_spectrum(c["pos"] % box, c["mass"], box, nmesh)[1])
                names.append(f"P_{name}")
        np.savetxt(out / f"pk_{stem}.txt", np.column_stack(cols),
                   header=f"{run} z={z:.4f} a={a:.6f}; CIC {nmesh}^3, window divided out, no shot noise removed; "
                          "P in (Mpc/h)^3\n" + " ".join(names))
        # maps of the slab |z - L/2| < slab/2, 512^2 pixels; surface densities in Msun/h per (Mpc/h)^2
        maps = {}
        apix = (box / npix) ** 2
        for name, c in comp.items():
            p = c["pos"] % box
            s = np.abs(p[:, 2] - 0.5 * box) < 0.5 * slab
            maps[f"Sigma_{name}"] = _cic2(p[s, 0], p[s, 1], c["mass"][s], box, npix) / apix
            if name == "gas":
                g = c
                mw = _cic2(p[s, 0], p[s, 1], g["mass"][s], box, npix)
                maps["T_massweighted_K"] = (_cic2(p[s, 0], p[s, 1], g["mass"][s] * g["T"][s], box, npix)
                                            / np.maximum(mw, 1e-300))
                # line integrals through the slab: int P dl [erg/cm^3 Mpc/h comoving] and N_e per (Mpc/h)^2
                maps["P_integrated_erg_cm3_Mpc_h"] = _cic2(p[s, 0], p[s, 1], g["P"][s] * g["vol"][s], box, npix) / apix
                maps["ne_column_per_Mpc_h2"] = _cic2(p[s, 0], p[s, 1], g["ne"][s], box, npix) / apix
        np.savez_compressed(out / f"maps_{stem}.npz", z=z, a=a, box=box, slab=slab, **maps)
        summary[stem] = {"a": a, "n": {k: int(len(c["mass"])) for k, c in comp.items()},
                         "mass_fraction": {k: float(c["mass"].sum() / allm.sum()) for k, c in comp.items()}}
    _write(out / "summary.json", json.dumps(summary, indent=1) + "\n")
    return summary


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("cosmology")
    s = sub.add_parser("setup")
    s.add_argument("root")
    s.add_argument("--n", type=int, default=256)
    s.add_argument("--ics-from", default=None, help="read the initial conditions of this root")
    s = sub.add_parser("to-bigfile")
    s.add_argument("hdf5")
    s.add_argument("out")
    s = sub.add_parser("check-ics")
    s.add_argument("root")
    s = sub.add_parser("done", help="exit 0 if the run has its z = 0 output")
    s.add_argument("root")
    s.add_argument("run")
    s = sub.add_parser("analyse")
    s.add_argument("root")
    s.add_argument("run")
    a = ap.parse_args(argv)
    cfg = load_config()
    if a.cmd == "cosmology":
        print(json.dumps(check_cosmology(cfg), indent=1))
        print(json.dumps({k: v for k, v in particle_masses(cfg, cfg["ics"]["n"]).items()}, indent=1))
    elif a.cmd == "setup":
        print(json.dumps(setup(a.root, a.n, cfg, ics_from=a.ics_from), indent=1))
    elif a.cmd == "to-bigfile":
        print(json.dumps(to_bigfile(a.hdf5, a.out, cfg)))
    elif a.cmd == "check-ics":
        r = check_ics(a.root, cfg)
        print(json.dumps({k: v for k, v in r.items() if k != "comparisons"}, indent=1))
        for k, v in r["comparisons"].items():
            print(f"{k:45s} rms dphi {v['rms_dphi_rad_power_weighted']:.2e} max {v['max_abs_dphi_rad']:.2e} "
                  f"ratio {v['ratio_median']:.6f} corr {v['corrcoef']:.6f}")
    elif a.cmd == "done":
        r = json.loads((Path(a.root) / "plan.json").read_text())["runs"][a.run]
        code = r["code"] if r["code"] in ("gadget4", "mpgadget") else "swift"
        try:
            print(snapshot_path(code, r["dir"], 1.0))
        except (FileNotFoundError, OSError, KeyError):
            sys.exit(1)
    elif a.cmd == "analyse":
        print(json.dumps(analyse(a.root, a.run, cfg), indent=1))


if __name__ == "__main__":
    main()
