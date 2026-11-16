"""Compare the halo statistics of this package with those of the feasibility study on one of its boxes.

Reads, from the feasibility data directory (default ~/data/cog-prop-wp1-feasibility), the run's snapshots 000 and 001,
Rockstar's out_1.list and the products modes_000.npz, modes_001.npz and halostats_001.npz, runs
prod_dmo_nbody.analysis.halostats on output 1 with the feasibility's bins (0.25 dex of M200m from 50 particles),
and writes $PDN_DATA/validation/halostats_<run>.json with:
  * the largest relative differences of the matter, initial and halo modes from those the feasibility kept;
  * b_K, <(a . v_1)^2>, the shape and subhalo counts, b1, b2, bs2 and the secondary bias, of both;
  * b1 and the secondary bias redone from the halo modes kept in halostats_001.npz and the current mode files;
  * the dates of the feasibility files (halostats_001.npz predates the modes remade to 1 h/Mpc).

Run from the repository root:
    python tools/compare_halostats.py [run] [feasibility data directory]
"""

import os
import sys
from datetime import datetime
from pathlib import Path

import h5py
import numpy as np

from prod_dmo_nbody import cosmology, site
from prod_dmo_nbody.analysis import bias, bnl, halostats, output, spectra
from prod_dmo_nbody.analysis.mesh import Mesh
from prod_dmo_nbody.io import rockstar, snapshots
from prod_dmo_nbody.io.atomic import write_json

STEP = 0.25
"""Width of the feasibility's bins of M200m, in dex."""


def modes(path, box, n):
    m = Mesh(box, n)
    for c in snapshots.iter_chunks([path]):
        m.add(np.asarray(c["Coordinates"], np.float64))
    return m.modes(os.cpu_count())


def rel(a, b):
    return float(np.max(np.abs(a - b)) / np.mean(np.abs(b)))


def main(run, feas):
    rd = feas / "runs" / run
    prod = rd / "products"
    snap0, snap1 = rd / "output" / "snapshot_000.hdf5", rd / "output" / "snapshot_001.hdf5"
    with h5py.File(snap1) as f:
        box, n = float(f["Header"].attrs["BoxSize"]), round(f["Header"].attrs["NumPart_Total"][1] ** (1 / 3))
        pm = float(f["Header"].attrs["MassTable"][1]) * 1e10
        om = float(f["Parameters"].attrs["Omega0"])
    with h5py.File(snap0) as f:
        a0 = float(f["Header"].attrs["Time"])
    old = np.load(prod / "halostats_001.npz", allow_pickle=True)
    m0, m1 = np.load(prod / "modes_000.npz"), np.load(prod / "modes_001.npz")
    idx, dl = spectra.low_modes(modes(snap0, box, n), box, n, output.k_modes(box, n))
    d1 = modes(snap1, box, n)
    cat = rockstar.out_list(rd / "rockstar", 1)
    a = rockstar.scale_factor(cat)
    hosts, subs = output.read_catalogue(cat, box)

    m_min = halostats.MIN_PARTICLES * pm
    grid = 10 ** np.round(np.arange(9.0, 16.0001, STEP), 6)
    first = int(np.searchsorted(grid, m_min)) - 1  # the feasibility bin that holds m_min
    edges = np.concatenate([[m_min], grid[first + 1:]])
    adaptive = bias.adaptive_edges
    bias.adaptive_edges = lambda m, lo, n_per_bin=bias.N_PER_BIN, dlog=bias.DLOG: edges
    try:
        gs = halostats.groups(hosts, subs, box=box, a=a, omega_m=om, particle_mass=pm, d_m=d1,
                              initial={"a": a0, "index": idx, "delta": dl}, workers=os.cpu_count())
    finally:
        bias.adaptive_edges = adaptive
    new = {g.path: g.data for g in gs}
    nb = len(edges) - 1
    sl = slice(first, first + nb)  # the feasibility's bins of the same haloes

    ref = old["ref_q"].astype(np.int64)
    m_old, _ = bnl.lookup(m1["q"], m1["delta"].astype(complex), ref)
    i_old, _ = bnl.lookup(m0["q"], m0["delta"].astype(complex), idx)
    which = np.digitize(hosts["M200b"], edges) - 1
    full = [i for i in range(nb) if np.isfinite(old["halo_modes"][first + i, 0].real)]
    halo_rel = max(rel(halostats.halo_modes(box, halostats.mesh_size(box, halostats.K_FIT),
                                            hosts["pos"][which == i], ref), old["halo_modes"][first + i])
                   for i in full)
    # b1 and the secondary bias redone from the feasibility's own halo modes and its current mode files
    g = cosmology.growth_factor(a, om) / cosmology.growth_factor(float(m0["a"]), om)
    q0, d0 = m0["q"].astype(np.int64), m0["delta"].astype(complex) * g
    lin, _ = bnl.lookup(q0, d0, ref)
    kf = 2 * np.pi / box
    reach = kf * np.sqrt((q0.astype(float) ** 2).sum(axis=1)).max()
    k_cut = min(reach, 6.0 / halostats.R_SMOOTH[1])
    k_fit = halostats.K_FIT
    ng_op = min(halostats.NG_MAX, 2 * int(np.ceil(((k_cut + k_fit / 2) * box / np.pi + 2) / 2)))
    sel = kf * np.sqrt((q0.astype(float) ** 2).sum(axis=1)) <= k_cut
    od2, os2, _, _ = halostats.operators(q0[sel], d0[sel], box, ng_op, halostats.R_SMOOTH[1], ref)
    low = kf * np.sqrt((ref.astype(float) ** 2).sum(axis=1)) <= halostats.K_BIAS
    redo_b1, redo_sb = np.full(nb, np.nan), np.full(nb, np.nan)
    for i in full:
        h = old["halo_modes"][first + i].astype(complex)
        redo_b1[i] = halostats.regress(h, [m_old, od2, os2])[0][0]
        redo_sb[i] = bnl.bias_cross(h, lin, np.ones(len(ref)), low)[0]
    al, b2 = new["alignments"], new["halostats/bias2"]
    lg = [float(np.log10(grid[first + i])) for i in range(nb)]
    dates = {p.name: datetime.fromtimestamp(p.stat().st_mtime).isoformat(timespec="seconds")
             for p in (prod / "halostats_001.npz", prod / "modes_000.npz", prod / "modes_001.npz")}
    res = {
        "run": run, "a": a, "box_Mpc_h": box, "n": n, "particle_mass_Msun_h": pm, "feasibility_file_dates": dates,
        "log10_m200m_bins": lg,
        "max_rel_diff": {"matter_modes_at_ref": rel(halostats.at(d1, ref), m_old), "initial_modes": rel(dl, i_old),
                         "halo_modes_at_ref": halo_rel},
        "n_halos": {"new": b2["n_halos"].data.tolist(), "feasibility": old["N"][sl].tolist()},
        "n_shape": {"new": al["n_shape"].data.tolist(), "feasibility": old["N_shape"][sl].tolist()},
        "subhalo_counts_equal": bool(np.array_equal(new["subhalos"]["counts"].data, old["sub_counts"][sl])),
        "n_subhalos": {"new": int(new["subhalos"]["counts"].data.sum()), "feasibility": int(old["sub_counts"].sum())},
        "b_k_R5": {"new": al["b_k"].data[1].tolist(), "feasibility": old["bK"][1, sl].tolist()},
        "cos2_v1_R5": {"new": al["cos2"].data[1, :, 0].tolist(), "feasibility": old["cos2_eigen"][1, sl, 0].tolist()},
        **{f"{c}_R5": {"new": b2[c].data[1].tolist(), "feasibility": old["b2_fit"][1, sl, j].tolist()}
           for j, c in enumerate(("b1", "b2", "bs2"))},
        "secondary_b_all": {"new": new["halostats/secondary"]["b"].data[0, :, 0].tolist(),
                            "feasibility": old["ab_b"][0, sl, 0, 0].tolist()},
        "redone_from_feasibility_halo_modes_and_current_modes": {"b1_R5": redo_b1.tolist(),
                                                                 "secondary_b_all": redo_sb.tolist()},
    }
    out = site.resolve().require("PDN_DATA") / "validation" / f"halostats_{run}.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    write_json(out, res)
    print(out)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "bias_L500_N256_fp",
         Path(sys.argv[2]) if len(sys.argv) > 2 else Path.home() / "data" / "cog-prop-wp1-feasibility")
