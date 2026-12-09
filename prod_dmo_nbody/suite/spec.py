"""The frozen specification of the suite, ``suite/suite.yaml``: cosmologies, geometries, output times, runs.

:func:`build` assembles the specification from :mod:`~prod_dmo_nbody.suite.design`,
:mod:`~prod_dmo_nbody.suite.geometry` and :mod:`~prod_dmo_nbody.suite.outputs`.
``prod-dmo-nbody suite generate`` writes it once and it is committed; ``prod-dmo-nbody suite check``
verifies that the committed file still equals what the code builds.
Every run records the sha256 of the file it was set up from.

The suite has 272 runs: the ten ratio geometries of D44 at each of 23 cosmologies (230), ``L1334_N0315`` at the
four cosmologies of :data:`DROPPED` (4), the eight reference geometries at Planck (8), and the ten ratio
geometries at Planck rerun with PKDGRAV3 at each neutrino mass (30).
A geometry of D44 takes the predicted cost of :func:`~prod_dmo_nbody.suite.geometry.law_core_hours`.
Every run starts from fixed amplitudes (policy ``initial_conditions``).
Runs are ordered by stage (planck, axial, corners, neutrinos) and, within a stage, by predicted cost, so
that the cheapest run of a stage goes first.
"""

import hashlib
from pathlib import Path

import yaml

from prod_dmo_nbody import cosmology as cosmology_mod
from prod_dmo_nbody.io import atomic
from prod_dmo_nbody.suite import design, geometry, outputs, runid

FORMAT = "prod_dmo_nbody.suite/1"
STAGES = ("planck", "axial", "corners", "neutrinos")
DEFAULT_PATH = Path(__file__).resolve().parents[2] / "suite" / "suite.yaml"

LIGHTCONE = {"enabled": "all", "kind": "healpix_mass_shells", "nside": 1024, "thickness": 50.0, "z_max": 2.0}
"""In-run light-cone output: HEALPix mass-shell maps in every run (task viii of WP1).

Shells of ``thickness`` comoving Mpc/h on HEALPix maps of ``nside`` (single precision, 50 MB per shell), out
to ``z_max`` or to the largest redshift GADGET-4 accepts for the box
(:func:`~prod_dmo_nbody.config.gadget.lightcone_zmax`).  Provisional until the pilot measures their disk (R6).
"""

CATALOGUES_FULL = ("c00",)
"""Cosmologies whose GADGET-4 runs keep the full Rockstar catalogues (gzipped) besides the products."""


DROPPED = ("c03", "c04", "c07", "c08")
"""Cosmologies left out of the ratio boxes (D39): the axial points in Omega_b and n_s.

A model of the effective slope of the linear power spectrum and of the growth rate, fitted on the axial
points in Omega_m, h and A_s, predicts their concentration to 0.47 per cent and their multiplicity function
to 0.20 per cent (``docs/validation/campaign.json``).
They stay in the list of cosmologies and keep their runs of :data:`DROPPED_KEEP`.
"""

DROPPED_KEEP = ("L1334_N0315",)
"""Ratio geometries that the cosmologies of :data:`DROPPED` keep: those run before D39 (D38)."""


def _stage(cosmo, code):
    if code == "pkdgrav3":
        return "neutrinos"
    return {"fiducial": "planck", "axial": "axial", "corners": "corners"}[cosmo["stage"]]


def build():
    """Return the specification as a dictionary, ready to be written as YAML."""
    feas = geometry.feasibility()
    cosmos = design.design()
    for c in cosmos:
        c["sigma8"] = feas["sigma8"][c["id"]]
    geoms = geometry.geometries()
    a_out = outputs.output_times()

    runs = []

    replaced = {f"L{round(box):04d}_N{n:04d}": old for old, (box, n) in geometry.D44.items()}
    d30 = {g.name: g for g in geometry.geometries(d30=True)}

    def add(c, g, code="gadget4", mnu=0.0):
        rid = runid.make(c["id"], g.name, code, mnu)
        if code == "gadget4":
            core = feas["core_hours"].get(rid) or geometry.law_core_hours(g.box, g.n, c["omega_m"])
            pred = {"core_hours": core, "h100_hours": 0.0}
        elif g.name in feas["neutrinos"]["per_geometry"]:
            per = feas["neutrinos"]["per_geometry"][g.name]
            pred = {"core_hours": per["core_hours"], "h100_hours": per["h100_hours"]}
        else:  # a geometry of D44: the PKDGRAV3 runs of the one it replaces, scaled by the cost law and by N^3
            old = d30[replaced[g.name]]
            per = feas["neutrinos"]["per_geometry"][old.name]
            f = geometry.law_core_hours(g.box, g.n) / geometry.law_core_hours(old.box, old.n)
            pred = {"core_hours": per["core_hours"] * f, "h100_hours": per["h100_hours"] * (g.n / old.n) ** 3}
        runs.append({
            "id": rid, "cosmology": c["id"], "geometry": g.name, "code": code, "m_nu_eV": mnu,
            "stage": _stage(c, code), "nodes": g.nodes if code == "gadget4" else 1,
            "particle_mass": float(g.particle_mass(c["omega_m"])),
            "catalogues": "full" if code == "gadget4" and c["id"] in CATALOGUES_FULL else "none",
            "lightcone": True, "predicted": pred,
        })

    for c in cosmos:
        for g in geoms:
            if c["id"] in DROPPED and g.name not in DROPPED_KEEP:
                continue
            if g.set == "ratio" or c["id"] == "c00":
                add(c, g)
    for mnu in feas["neutrinos"]["masses_eV"]:
        for g in geoms:
            if g.set == "ratio":
                add(cosmos[0], g, "pkdgrav3", float(mnu))
    runs.sort(key=lambda r: (STAGES.index(r["stage"]), r["predicted"]["core_hours"], r["id"]))
    for i, r in enumerate(runs):
        r["priority"] = i

    return {
        "format": FORMAT,
        "sources": feas["sources"],
        "seed": feas["seed"],
        "conventions": {"mass": "Msun/h", "length": "comoving Mpc/h", "wavenumber": "h/Mpc",
                        "softening": "kpc/h, Plummer-equivalent", "mass_definitions": ["vir", "200m", "200c", "500c"]},
        "outputs": {
            "a_begin": outputs.A_BEGIN, "n": len(a_out), "dt_myr": outputs.DT_OUTPUT_MYR, "z_max": 5.0,
            "keep_z": list(outputs.KEEP_Z), "max_size_timestep": outputs.max_timestep(a_out),
            "max_size_timestep_early": outputs.MAX_SIZE_TIMESTEP_EARLY,
            "a": [float(a) for a in a_out],
        },
        "policies": {"lightcone": LIGHTCONE, "catalogues": {"full": list(CATALOGUES_FULL), "full_codes": ["gadget4"],
                                                              "others": "none"},
                     "initial_conditions": dict(feas["initial_conditions"]),
                     "cosmologies": {"dropped": list(DROPPED), "dropped_keep": list(DROPPED_KEEP)}},
        "cosmologies": cosmos,
        "geometries": [{"name": g.name, "set": g.set, "box": g.box, "N": g.n, "eps": g.eps, "pmgrid": g.pmgrid,
                        "min_particles": g.min_particles, "masses": list(g.masses), "nodes": g.nodes}
                       for g in geoms],
        "runs": runs,
        "totals": totals(runs),
    }


def totals(runs):
    """Return the number of runs and the predicted core-hours and H100 hours, per stage and in all."""
    out = {}
    for s in (*STAGES, "all"):
        rs = [r for r in runs if s in ("all", r["stage"])]
        out[s] = {"runs": len(rs), "core_hours": sum(r["predicted"]["core_hours"] for r in rs),
                  "h100_hours": sum(r["predicted"]["h100_hours"] for r in rs)}
    return out


def dumps(spec):
    """Return the YAML text of a specification (key order kept)."""
    head = ("# The frozen specification of the WP1 suite.  Generated by `prod-dmo-nbody suite generate`;\n"
            "# do not edit by hand.  `prod-dmo-nbody suite check` compares it with what the code builds.\n")
    return head + yaml.safe_dump(spec, sort_keys=False, width=110)


def write(path=DEFAULT_PATH):
    """Write the specification built by :func:`build` to `path`, atomically, and return its sha256."""
    path = Path(path)
    text = dumps(build())
    atomic.write_text(path, text)
    return hashlib.sha256(text.encode()).hexdigest()


def load(path=DEFAULT_PATH):
    """Return the specification read from `path`; raise ValueError if its format is unknown."""
    spec = yaml.safe_load(Path(path).read_text())
    if not isinstance(spec, dict) or spec.get("format") != FORMAT:
        raise ValueError(f"{path} is not a suite specification of format {FORMAT}")
    return spec


def sha256(path=DEFAULT_PATH):
    """Return the sha256 of the specification file."""
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def check(path=DEFAULT_PATH):
    """Return the list of differences between the file at `path` and :func:`build`; empty if they agree."""
    frozen, built = load(path), yaml.safe_load(dumps(build()))
    diffs = []
    for key in sorted(set(frozen) | set(built)):
        if frozen.get(key) != built.get(key):
            diffs.append(key)
    return diffs


TEST_BOXES = ((100.0, 16), (100.0, 32), (100.0, 64))
"""Box side (Mpc/h) and particles per dimension of the runs of :func:`test_suite`."""
TEST_NSIDE = 64
"""HEALPix resolution of the mass shells of the test runs: 49 152 pixels, 197 kB per shell in float32."""


def test_suite(base, boxes=TEST_BOXES, every=1, cosmology="c00", nodes=1, pkdgrav=False):
    """Return a small suite, in the format of ``suite.yaml``, for the laptop tests of the pipeline.

    Its runs take cosmology `cosmology`, the seed and the policies of `base` (the frozen suite), in the boxes
    `boxes` on `nodes` nodes each, with the catalogues kept and HEALPix shells at :data:`TEST_NSIDE`.
    The outputs are every `every`-th of `base`, the first two and the last always kept; the timestep stays
    that of `base`, which the thinned list allows.
    With `pkdgrav`, each box also has its PKDGRAV3 run at Σmν = 0 (``_pkd000``, one node, no catalogue kept), as
    the neutrino runs of the suite, and the GADGET-4 twin of that run (``_twin000``, ``ics_from`` it, no catalogue
    kept), which starts from its output 0 (D36).
    """
    c = next(x for x in base["cosmologies"] if x["id"] == cosmology)
    a = list(base["outputs"]["a"])
    keep = sorted({0, 1, len(a) - 1, *range(0, len(a), int(every))})
    geoms, runs = [], []
    for box, n in boxes:
        name = f"L{round(box):04d}_N{int(n):04d}"
        geoms.append({"name": name, "set": "test", "box": float(box), "N": int(n),
                      "eps": 1000.0 * box / n * geometry.SOFTENING_FRACTION, "pmgrid": 2 * int(n),
                      "min_particles": 20, "masses": [], "nodes": int(nodes)})
        runs.append({"id": runid.make(c["id"], name), "cosmology": c["id"], "geometry": name, "code": "gadget4",
                     "m_nu_eV": 0.0, "stage": "planck", "nodes": int(nodes),
                     "particle_mass": float(cosmology_mod.particle_mass(box, n, c["omega_m"])),
                     "catalogues": "full", "lightcone": True, "predicted": {"core_hours": 0.0, "h100_hours": 0.0},
                     "priority": len(runs)})
        if pkdgrav:
            gadget = runs[-1]
            pkd = runid.make(c["id"], name, "pkdgrav3", 0.0)
            runs.append(dict(gadget, id=pkd, code="pkdgrav3", stage="neutrinos", nodes=1, catalogues="none",
                             priority=len(runs)))
            runs.append(dict(gadget, id=runid.make(c["id"], name, twin=True), ics_from=pkd, stage="neutrinos",
                             catalogues="none", priority=len(runs)))
    out = dict(base["outputs"], n=len(keep), a=[a[i] for i in keep])
    policies = dict(base["policies"], lightcone=dict(base["policies"]["lightcone"], nside=TEST_NSIDE))
    if pkdgrav:  # no CLASS table on the laptop: the PKDGRAV3 twins take the CAMB transfer function (D34)
        policies["pkdgrav_linear"] = "tf"
    source = {"base": "suite/suite.yaml", "every": int(every), **({"nodes": int(nodes)} if nodes != 1 else {})}
    return {"format": FORMAT, "sources": {"test_suite": source},
            "seed": base["seed"], "conventions": base["conventions"], "outputs": out, "policies": policies,
            "cosmologies": [c], "geometries": geoms, "runs": runs, "totals": totals(runs)}


def run(spec, run_id):
    """Return the entry of `run_id` in `spec`; raise KeyError naming the run if it is not in the suite."""
    for r in spec["runs"]:
        if r["id"] == run_id:
            return r
    raise KeyError(f"run {run_id!r} is not in the suite")
