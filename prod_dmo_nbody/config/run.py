"""The configuration of one run: its directories, resources and every input file, from the suite and the site.

:func:`layout` places a run on the site (``$PDN_DATA``, ``$PDN_RESTART``, ``$PDN_SCRATCH``).
:func:`resources` derives the MPI ranks, memory per rank and snapshot files from the run's nodes and the
site's node size, and refuses a run whose particles do not fit.
:func:`files` returns the text of Config.sh, param.txt, outputs.txt, snapnames.txt, rockstar.cfg and
run.json; :func:`write` writes them atomically into the run's ``config/`` directory.
The N-GenIC table is the cosmology's (``$PDN_DATA/linear/<cosmology>/ngenic_pk.txt``), written by the
setup stage with :mod:`~prod_dmo_nbody.linear`.

The files of a PKDGRAV3 run come from :func:`prod_dmo_nbody.config.pkdgrav.files`, to which :func:`files` hands
them.
"""

import json
from dataclasses import asdict, dataclass
from pathlib import Path

from prod_dmo_nbody import __version__
from prod_dmo_nbody.config import gadget, rockstar
from prod_dmo_nbody.io.atomic import write_text
from prod_dmo_nbody.site import SiteError, run_nodes
from prod_dmo_nbody.suite import geometry, spec

FILES_PER_NODE = 16
"""Most snapshot files written by each node: read in parallel from its local disk by the analysis."""
SHARED_MEMORY_RANKS = 64
"""Most ranks of one shared-memory island of GADGET-4 (``MAX_NUMBER_OF_RANKS_WITH_SHARED_MEMORY``, its default)."""
ROCKSTAR_PORT = 32001
HEAD_NODE = "@HEAD_NODE@"
"""Placeholder of the Rockstar server address in a multi-node run; the job replaces it with its first node."""
TIME_LIMIT_S = 172800
"""Placeholder ``TimeLimitCPU`` (48 h); the runner sets it for each job."""


@dataclass(frozen=True)
class Layout:
    """The directories of one run on a site."""

    run: Path        # $PDN_DATA/runs/<id>: config, products, light-cone, catalogues, logs
    config: Path
    products: Path
    lightcone: Path
    catalogues: Path
    logs: Path
    output: Path     # $PDN_RESTART/<id>: GADGET-4's OutputDir (restart files, mass shells, power spectra)
    rockstar: Path   # $PDN_RESTART/<id>/rockstar: Rockstar's OUTBASE, shared by the nodes
    scratch: Path    # $PDN_SCRATCH/<id>: the snapshot files, node-local on Kraken
    linear: Path     # $PDN_DATA/linear/<cosmology>
    snapshots: Path  # $PDN_DATA/runs/<id>/snapshots: the outputs kept rather than deleted (snapdir_NNN)


def layout(site, run):
    """Return the :class:`Layout` of a run entry of the suite on a resolved site."""
    data, restart, scratch = site.require("PDN_DATA", "PDN_RESTART", "PDN_SCRATCH")
    base = data / "runs" / run["id"]
    return Layout(run=base, config=base / "config", products=base / "products", lightcone=base / "lightcone",
                  catalogues=base / "catalogues", logs=base / "logs", output=restart / run["id"],
                  rockstar=restart / run["id"] / "rockstar", scratch=scratch / run["id"],
                  linear=data / "linear" / run["cosmology"], snapshots=base / "snapshots")


def twin_ics(site, suite, run):
    """Return the initial conditions of a twin, the base name of the kept output 0 of its ``ics_from`` run
    (``InitCondFile``, without ``.<i>.hdf5``), or None for a run whose initial conditions N-GenIC makes."""
    src = run.get("ics_from")
    if src is None:
        return None
    return layout(site, spec.run(suite, src)).snapshots / "snapdir_000" / "snapshot_000"


def kept_outputs(suite, run_id):
    """Return the outputs of a run kept rather than deleted: output 0 if a twin starts from it, else none."""
    return {0} if any(r.get("ics_from") == run_id for r in suite["runs"]) else set()


@dataclass(frozen=True)
class Resources:
    """MPI ranks, memory and files of one run."""

    nodes: int
    cores_per_node: int
    ranks: int
    max_mem_mb: int
    n_files: int
    max_files_io: int
    rockstar_per_node: int
    listeners: int
    compute_per_node: int


def listeners(cores, nodes):
    """Return the ranks per node that GADGET-4 sets aside for communication: none on one node, otherwise one for
    each island of at most :data:`SHARED_MEMORY_RANKS` ranks (``main.cc``; ``02_running.md`` of its documentation).
    """
    return 0 if int(nodes) == 1 else -(-int(cores) // SHARED_MEMORY_RANKS)


def files_per_node(compute):
    """Return the snapshot files of each node: :data:`FILES_PER_NODE`, or one per compute rank on a smaller node.

    The same number on every node keeps each file on the node of its Rockstar reader
    (:func:`prod_dmo_nbody.nodes.check_locality`).
    """
    return min(FILES_PER_NODE, int(compute))


MAX_MEM_PER_RANK_MB = 32000
"""Largest ``MaxMemSize`` of a rank, in MB: GADGET-4 sizes the buffers of its tree walk from the free memory of a
rank, and at 294 585 MB free (a kraken-gpu node of 1 298 GB on 4 ranks) the count of ``Foreign_Points`` overflows
and it asks for 1.8e13 MB (``gwalk.cc``, line 732)."""


def resources(site, run, geom):
    """Return the :class:`Resources` of a run; raise SiteError if its particles do not fit in its nodes.

    `geom` is the run's geometry entry of the suite; the memory planned is
    :data:`~prod_dmo_nbody.suite.geometry.BYTES_PER_PARTICLE` per particle.

    ``MaxMemSize`` is the node memory divided by its cores, in MB of 10^6 bytes (3 500 MB on a Kraken node,
    as in the feasibility runs), at most :data:`MAX_MEM_PER_RANK_MB`.
    """
    cores, mem_gb = site.require("PDN_CORES_PER_NODE", "PDN_MEM_PER_NODE_GB")
    nodes = run_nodes(site, run)
    need = geometry.BYTES_PER_PARTICLE * int(geom["N"]) ** 3
    have = nodes * mem_gb * 1e9
    if need > have:
        raise SiteError(f"run {run['id']} needs {need / 1e9:.1f} GB ({geometry.BYTES_PER_PARTICLE} B per particle) "
                        f"and its {nodes} node(s) of site {site.name} have {have / 1e9:.1f} GB")
    lis = listeners(cores, nodes)
    compute = cores - lis
    if compute < 1:
        raise SiteError(f"run {run['id']}: {cores} cores per node leave no rank to compute beside {lis} listener(s)")
    n_files = nodes * files_per_node(compute)
    max_mem = min(int(mem_gb * 1000 / cores), MAX_MEM_PER_RANK_MB)
    return Resources(nodes=nodes, cores_per_node=cores, ranks=nodes * cores, max_mem_mb=max_mem,
                     n_files=n_files, max_files_io=n_files, rockstar_per_node=rockstar.writers_per_node(cores, nodes),
                     listeners=lis, compute_per_node=compute)


def _find(items, key, value):
    for x in items:
        if x[key] == value:
            return x
    raise KeyError(f"{value!r} is not in the suite")


def lightcone_settings(suite, cosmo, geom):
    """Return the mass-shell settings of a run (nside, thickness, z_max), or None if the suite has none."""
    lc = suite["policies"]["lightcone"]
    if lc.get("enabled") != "all":
        return None
    return {"nside": lc["nside"], "thickness": lc["thickness"],
            "z_max": gadget.lightcone_zmax(geom["box"], cosmo["omega_m"], lc["thickness"], lc["z_max"])}


def files(suite, run_id, site, suite_sha256):
    """Return {file name: text} of the configuration of one run (GADGET-4, or PKDGRAV3 through its module).

    Parameters
    ----------
    suite : dict
        The suite specification (:func:`prod_dmo_nbody.suite.spec.load`).
    run_id : str
        A run of the suite.
    site : prod_dmo_nbody.site.Site
        The resolved site the run is configured for.
    suite_sha256 : str
        sha256 of the specification file, recorded in run.json.
    """
    run = spec.run(suite, run_id)
    if run["code"] == "pkdgrav3":
        from prod_dmo_nbody.config import pkdgrav

        return pkdgrav.files(suite, run_id, site, suite_sha256)
    if run["code"] != "gadget4":
        raise NotImplementedError(f"run {run_id}: no configuration for the code {run['code']}")
    cosmo = _find(suite["cosmologies"], "id", run["cosmology"])
    g = _find(suite["geometries"], "name", run["geometry"])
    lay = layout(site, run)
    res = resources(site, run, g)
    out = suite["outputs"]
    a_out = out["a"]
    soft = g["eps"] / 1000.0  # kpc/h to Mpc/h
    lc = lightcone_settings(suite, cosmo, g)

    ics = suite["policies"].get("initial_conditions", {})
    ic_file = twin_ics(site, suite, run)
    config_sh = gadget.config_sh(g["N"], g["pmgrid"], ngenic=ic_file is None, lightcone=lc is not None,
                                 listeners=res.listeners, fixed_amplitudes=bool(ics.get("fixed_amplitudes", False)))
    par = gadget.params(
        run_id=run_id, box=g["box"], n=g["N"], seed=suite["seed"], omega_m=cosmo["omega_m"],
        omega_b=cosmo["omega_b"], h=cosmo["h"], sigma8=cosmo["sigma8"], output_dir=str(lay.output),
        outputs_file=str(lay.config / "outputs.txt"), pk_file=str(lay.linear / "ngenic_pk.txt"), softening=soft,
        max_mem_mb=res.max_mem_mb, n_files=res.n_files, max_files_io=res.max_files_io,
        max_step=out["max_size_timestep"], time_limit_s=TIME_LIMIT_S, lightcone=lc, a_begin=out["a_begin"],
        ic_file=None if ic_file is None else str(ic_file))
    cfg = rockstar.rockstar_cfg(
        inbase=str(lay.output), outbase=str(lay.rockstar), snapnames=str(lay.config / "snapnames.txt"),
        n_snaps=len(a_out), n_files=res.n_files, softening=soft, nodes=res.nodes, per_node=res.rockstar_per_node,
        port=ROCKSTAR_PORT, server="127.0.0.1" if res.nodes == 1 else HEAD_NODE)
    meta = {
        "run": run, "cosmology": cosmo, "geometry": g, "site": site.name, "suite_sha256": suite_sha256,
        "package_version": __version__, "config_hash": gadget.config_hash(config_sh), "layout": {
            k: str(v) for k, v in asdict(lay).items()}, "resources": asdict(res), "lightcone": lc,
        "max_size_timestep_early": out["max_size_timestep_early"],
        "ics_from": run.get("ics_from"), "kept_outputs": sorted(kept_outputs(suite, run_id)),
    }
    return {
        "Config.sh": config_sh,
        "param.txt": gadget.format_params(par, f"{run_id}: GADGET-4, written by prod_dmo_nbody {__version__}"),
        "outputs.txt": gadget.outputs_txt(a_out),
        "outputs_early.txt": gadget.outputs_txt(gadget.early_outputs(a_out, out["max_size_timestep_early"])),
        "snapnames.txt": rockstar.snapnames(len(a_out)),
        "rockstar.cfg": cfg,
        "run.json": json.dumps(meta, indent=1) + "\n",
    }


def write(suite, run_id, site, suite_sha256):
    """Write the configuration of a run into its ``config/`` directory, atomically, and return the directory."""
    texts = files(suite, run_id, site, suite_sha256)
    cfg_dir = layout(site, spec.run(suite, run_id)).config
    for name, text in texts.items():
        write_text(cfg_dir / name, text)
    return cfg_dir
