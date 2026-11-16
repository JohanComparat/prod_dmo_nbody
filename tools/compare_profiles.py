"""Compare the halo profiles of this package with those of the feasibility study on one output of one of its runs.

Reads, from the feasibility data directory (default ~/data/cog-prop-wp1-feasibility), the run's snapshot, Rockstar's
out_<k>.list and products/profiles_<NNN>.npz, and writes $PDN_DATA/validation/profiles_<run>_<NNN>.json with:
  * whether the haloes this package samples from the catalogue (prod_dmo_nbody.analysis.profiles.sample, with the
    seed of the run and output) are those of the feasibility file;
  * for those haloes, the number of shells whose particle counts differ, the largest difference, and the largest
    relative differences of the velocity sums, the snapshot read in chunks of 2^20 particles;
  * the same with the centres the feasibility file keeps, rounded to float32, which move particles across the
    edges of the innermost shells;
  * the median over the haloes of the mass inside R200m over M200m, and of the 3D velocity dispersion inside
    R200m, from both files, and the time this package took.

Run from the repository root:
    python tools/compare_profiles.py [run] [output] [feasibility data directory]
"""

import sys
from pathlib import Path

import h5py
import numpy as np

from prod_dmo_nbody import site
from prod_dmo_nbody.analysis import output, profiles
from prod_dmo_nbody.io import rockstar, snapshots
from prod_dmo_nbody.io.atomic import write_json

CHUNK = 1 << 20


def inside_r200m(counts, inner, svr, svr2, svt2, m_p, mass):
    """Return the median of M(<R200m) / M200m and of the 3D velocity dispersion inside R200m (km/s)."""
    e = profiles.r_edges()
    j = int(np.searchsorted(e, 1.0)) - 1  # the shell that holds R200m: its counts are split in log r
    f = np.log(1.0 / e[j]) / np.log(e[j + 1] / e[j])
    n = inner + counts[:, :j].sum(axis=1) + f * counts[:, j]
    nv = counts[:, :j + 1].sum(axis=1)
    mean = svr[:, :j + 1].sum(axis=1) / nv
    s3 = (svr2[:, :j + 1].sum(axis=1) + svt2[:, :j + 1].sum(axis=1)) / nv - mean**2
    return float(np.median(m_p * n / mass)), float(np.median(np.sqrt(s3)))


def main(run, k, feas):
    rd = feas / "runs" / run
    old = np.load(rd / "products" / f"profiles_{k:03d}.npz", allow_pickle=True)
    snap = rd / "output" / f"snapshot_{k:03d}.hdf5"
    with h5py.File(snap) as f:
        box = float(f["Header"].attrs["BoxSize"])
        a = float(f["Header"].attrs["Time"])
        om = float(f["Parameters"].attrs["Omega0"])
    m_p = float(old["m_p"])
    cat = rockstar.out_list(rd / "rockstar", k)
    hosts, _ = output.read_catalogue(cat, box)
    mine, n_above = profiles.sample(hosts, rockstar.scale_factor(cat), om, m_p, profiles.seed(run, k))
    same_ids = bool(np.array_equal(mine["id"], old["id"]))

    def measure(haloes):
        pr = profiles.Profiles(box, a, haloes)
        for c in snapshots.iter_chunks([snap], ("Coordinates",), chunk=CHUNK, lazy=("Velocities",)):
            pr.add(np.asarray(c["Coordinates"], np.float64), c["Velocities"])
        return pr

    pr = measure(mine)
    g = pr.group(n_above, profiles.seed(run, k), m_p).data
    dc = g["counts"].data.astype(np.int64) - old["counts"]
    f32 = measure({**mine, "pos": old["pos"].astype(np.float64)})
    dc32 = f32.counts - old["counts"]

    def rel(name):
        new, ref = g[name].data.astype(np.float64), old[name].astype(np.float64)
        return float(np.max(np.abs(new - ref)) / np.max(np.abs(ref)))

    args_new = [g[x].data.astype(np.float64) for x in ("counts", "n_inner", "sum_vr", "sum_vr2", "sum_vt2")]
    args_old = [old[x].astype(np.float64) for x in ("counts", "n_inner", "sum_vr", "sum_vr2", "sum_vt2")]
    m_new, s_new = inside_r200m(*args_new, m_p, old["M200m"])
    m_old, s_old = inside_r200m(*args_old, m_p, old["M200m"])
    res = {
        "run": run, "output": k, "a": a, "box_Mpc_h": box, "particle_mass_Msun_h": m_p,
        "seed": profiles.seed(run, k),
        "n_haloes": {"new": len(mine["id"]), "feasibility": len(old["id"])}, "n_hosts_above_min": n_above,
        "same_haloes_sampled": same_ids,
        "shells_with_different_counts": int((dc != 0).sum()), "n_shells": int(dc.size),
        "largest_count_difference": int(np.abs(dc).max()),
        "n_inner_equal": bool(np.array_equal(g["n_inner"].data, old["n_inner"])),
        "max_rel_diff": {x: rel(x) for x in ("sum_vr", "sum_vr2", "sum_vt2")},
        "median_m_lt_r200m_over_m200m": {"new": m_new, "feasibility": m_old},
        "median_sigma3d_lt_r200m_km_s": {"new": s_new, "feasibility": s_old},
        "float32_centres": {"shells_with_different_counts": int((dc32 != 0).sum()),
                            "largest_count_difference": int(np.abs(dc32).max()),
                            "largest_centre_shift_Mpc_h": float(np.abs(mine["pos"] - old["pos"]).max())},
        "fraction_of_particles_near": pr.n_near / _n_particles(snap),
        "profiles_wall_s": pr.wall_s,
    }
    out = site.resolve().require("PDN_DATA") / "validation" / f"profiles_{run}_{k:03d}.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    write_json(out, res)
    print(out)


def _n_particles(snap):
    with h5py.File(snap) as f:
        return int(f["Header"].attrs["NumPart_Total"][1])


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "res_L25_N256",
         int(sys.argv[2]) if len(sys.argv) > 2 else 58,
         Path(sys.argv[3]) if len(sys.argv) > 3 else Path.home() / "data" / "cog-prop-wp1-feasibility")
