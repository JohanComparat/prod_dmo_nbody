"""Write the suite of the cancellation test C8 (prod_dmo_nbody.cancellation).

    python tools/make_c8_suite.py <out.yaml> [box Mpc/h, default 480] [n_coarse, default 188] \
        [cosmologies, default c00,c02,c10]

The first cosmology is the reference (c00).
"""

import sys

from prod_dmo_nbody import cancellation
from prod_dmo_nbody.io.atomic import write_text
from prod_dmo_nbody.suite import spec


def main(argv):
    out = argv[1]
    box = float(argv[2]) if len(argv) > 2 else 480.0
    n = int(argv[3]) if len(argv) > 3 else 188
    cosmologies = tuple(argv[4].split(",")) if len(argv) > 4 else cancellation.COSMOLOGIES
    s = cancellation.suite(spec.load(spec.DEFAULT_PATH), box, n, cosmologies)
    write_text(out, spec.dumps(s))
    print(f"wrote {out}: {', '.join(r['id'] for r in s['runs'])}; outputs {s['outputs']['a']}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
