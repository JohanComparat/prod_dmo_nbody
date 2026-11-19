"""Measure D_c of the cancellation test C8 (prod_dmo_nbody.cancellation) and write it as JSON.

    python tools/c8_cancellation.py <data dir> <suite.yaml> <out.json> [jack, default 3]
"""

import json
import sys

import numpy as np

from prod_dmo_nbody import cancellation
from prod_dmo_nbody.io.atomic import write_json
from prod_dmo_nbody.suite import spec


def main(argv):
    data, suite_path, out = argv[1:4]
    jack = int(argv[4]) if len(argv) > 4 else 3
    res = cancellation.measure(data, spec.load(suite_path), jack=jack)
    res["suite"] = suite_path
    write_json(out, res)
    for r in res["rows"]:
        print(f"z = {r['z']:5.2f} {r['cosmology']}: D = {r['D']:.4f} +- {r['D_err']:.4f} "
              f"(N {r['N_coarse']} / {r['N_fine']}, deficit {r['deficit_coarse']:.3f})")
    for c, js in res["joint"].items():
        for j in js:
            print(f"{c} z <= {j['zmax']}: mean {j['mean']:.4f} +- {j['mean_err']:.4f}, "
                  f"GLS {j['gls']:.4f} +- {j['gls_err']:.4f}, chi2(D = 1) {j['chi2']:.2f} for {j['dof']} outputs, "
                  f"{j['n_cells']} cells; corr {np.round(j['corr'], 2).tolist() if j['corr'] else None}")
    print(json.dumps({"rows": len(res["rows"])}))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
