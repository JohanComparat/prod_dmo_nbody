"""Predict the analysis cost of the suite from the halo mass function and measured times, and write it as JSON.

    python tools/predict_analysis_cost.py <bench_mesh.json> <analysis_cost.json> <C8 data dir> <suite.yaml> \
        <c8 suite.yaml> <out.json> [<particle_cut.json>]

* the mesh times come from ``tools/bench_mesh.py`` on a Kraken node;
* the parts that do not scale with the halo meshes (reading and painting the snapshot, the matter transforms,
  Rockstar, and the halo products other than the meshes) come from the run records of the C8 runs
  (``tools/analysis_cost.py``): the wall time of output 0 per particle and node, Rockstar's per particle and node,
  and a remainder per distinct halo, fitted so that the serial layout reproduces the measured outputs of the
  752^3 runs;
* the meshes of every output are :func:`prod_dmo_nbody.costmodel.meshes`, on a grid of redshifts interpolated to
  the outputs of the suite;
* the result holds, for every layout of :data:`prod_dmo_nbody.costmodel.LAYOUTS`, the analysis core-hours of every
  run and of the suite, against GADGET-4's predicted core-hours, and, with the particle-cut JSON, the same at the
  cuts it considers (N of the ratio boxes scaled at fixed box).
"""

import json
import math
import sys
from pathlib import Path

import numpy as np

from prod_dmo_nbody import costmodel, linear
from prod_dmo_nbody.io.atomic import write_json
from prod_dmo_nbody.suite import geometry, spec

Z_GRID = (0.0, 0.25, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 49.0)
CORES = 192


def calibrate(cost, times, cosmos, plins, procs):
    """Return the fixed parts per particle-node and per halo, and the check against the C8 outputs."""
    fine = [r for r in cost["runs"] if r["run"].endswith("N0752")]
    o0 = [o for r in fine for o in r["outputs"] if o["output"] == 0]
    n3 = 752**3
    read_s = float(np.mean([o["wall_s"] for o in o0])) / n3  # output 0: read, paint, matter transforms
    rs = [o for r in fine for o in r["outputs"] if o["output"] > 0]
    rock_s = float(np.mean([o["rockstar_wall_s"] for o in rs])) / n3
    resid, nh, rows = [], [], []
    for r in fine:
        c = r["run"][:3]
        for o in r["outputs"]:
            if o["output"] == 0:
                continue
            z = 1 / o["a"] - 1
            m = costmodel.meshes(480.0, 752, z, cosmos[c], plins[c])
            mesh_s = costmodel.output_wall(m, times, 1, "serial")
            resid.append(o["products_wall_s"] - read_s * n3 - mesh_s)
            nh.append(o["n_distinct_haloes"])
            rows.append({"run": r["run"], "z": z, "measured_s": o["wall_s"], "mesh_s": mesh_s,
                         "meshes": {k: v[0] for k, v in m.items()}})
    per_halo = max(0.0, float(np.sum(np.array(resid) * nh) / np.sum(np.square(nh))))  # a remainder, never negative
    for row, h in zip(rows, nh, strict=True):
        row["predicted_s"] = read_s * n3 + rock_s * n3 + row["mesh_s"] + per_halo * h
    return {"read_s_per_particle_node": read_s, "rockstar_s_per_particle_node": rock_s, "serial_s_per_halo": per_halo,
            "check": rows}


def run_cost(box, n, nodes, cosmo, plin, a_out, times, cal, layout, procs):
    """Return the analysis wall hours and core-hours of one run of 131 analysed outputs."""
    zs = 1 / np.asarray(a_out) - 1
    grid = [(z, meshes(box, n, z, cosmo, plin)) for z in Z_GRID]
    wall = 0.0
    for z in zs:
        m = {}
        for kind in ("spectra", "bnl"):
            cnt = np.interp(z, [g[0] for g in grid], [g[1][kind][0] for g in grid])
            m[kind] = (int(round(cnt)), grid[0][1][kind][1])
        nh = expected_haloes(box, n, z, cosmo)
        serial = cal["serial_s_per_halo"] * nh
        if layout == "distributed":
            serial /= nodes  # the per-halo work of the halo products spreads with the meshes
        fixed = (cal["read_s_per_particle_node"] + cal["rockstar_s_per_particle_node"]) * n**3 / nodes + serial
        wall += costmodel.output_wall(m, times, nodes, layout, procs=procs, fixed_s=fixed)
    return wall / 3600, wall / 3600 * nodes * CORES


_NH, _M = {}, {}


def meshes(box, n, z, cosmo, plin):
    key = (box, n, z, cosmo["id"])
    if key not in _M:
        _M[key] = costmodel.meshes(box, n, z, cosmo, plin)
    return _M[key]


def expected_haloes(box, n, z, cosmo):
    """Return the expected distinct haloes above 20 particles (Tinker08, 200m)."""
    from prod_dmo_nbody import cosmology

    key = (box, n, round(z, 2), cosmo["id"])
    if key not in _NH:
        mp = cosmology.particle_mass(box, n, cosmo["omega_m"])
        _NH[key] = float(costmodel.expected_counts(np.array([20 * mp, 1e17]), z, cosmo, box**3)[0])
    return _NH[key]


def main(argv):
    bench_p, cost_p, data, suite_p, c8_p, out = argv[1:7]
    cut_p = argv[7] if len(argv) > 7 else None
    times = costmodel.MeshTimes(json.loads(Path(bench_p).read_text()))
    bench = json.loads(Path(bench_p).read_text())
    procs = min(bench["concurrent"], key=lambda r: r["s_per_mesh"] if r["ng"] == 752 else 1e9)["procs"]
    cost = json.loads(Path(cost_p).read_text())
    c8 = spec.load(c8_p)
    cos8 = {c["id"]: c for c in c8["cosmologies"]}
    plin8 = {c: linear.camb_power(cos8[c]) for c in cos8}
    cal = calibrate(cost, times, cos8, plin8, procs)
    suite = spec.load(suite_p)
    cosmos = {c["id"]: c for c in suite["cosmologies"]}
    plins = {c: linear.camb_power(cosmos[c]) for c in cosmos}
    geoms = {g.name: g for g in geometry.geometries()}
    a_out = suite["outputs"]["a"][1:]
    gadget = suite["totals"]["all"]["core_hours"]
    cuts = [20]
    if cut_p:
        cj = json.loads(Path(cut_p).read_text())
        cuts = [c["cut"] for c in cj["costs"] if c["cut"] in (20, 50, 100)]
    res = {"bench": bench_p, "calibration": cal, "procs": procs, "layouts": list(costmodel.LAYOUTS),
           "gadget_core_hours": gadget, "suite": [], "runs": []}
    for cut in cuts:
        for layout in costmodel.LAYOUTS:
            tot = 0.0
            for r in suite["runs"]:
                g = geoms[r["geometry"]]
                n = g.n
                if cut != 20 and g.set == "ratio" and g.min_particles == 20:
                    n = geometry.smooth7(g.n * (cut / 20.0) ** (1 / 3))
                nodes = max(1, math.ceil(n**3 * geometry.BYTES_PER_PARTICLE / 672e9))
                wh, ch = run_cost(g.box, n, nodes, cosmos[r["cosmology"]], plins[r["cosmology"]], a_out, times, cal,
                                  layout, procs)
                tot += ch
                if cut == 20:
                    res["runs"].append({"run": r["id"], "layout": layout, "nodes": nodes, "analysis_wall_h": wh,
                                        "analysis_core_hours": ch, "gadget_core_hours": r["predicted"]["core_hours"]})
            res["suite"].append({"cut": cut, "layout": layout if cut == 20 else f"{layout}, cut {cut}",
                                 "analysis_core_hours": tot})
            print(f"cut {cut} {layout}: analysis {tot:.3g} core-h (GADGET-4 {gadget:.3g} at cut 20)", flush=True)
    write_json(out, res)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
