# prod_dmo_nbody

[![Documentation](https://readthedocs.org/projects/prod-dmo-nbody/badge/?version=latest)](https://prod-dmo-nbody.readthedocs.io/en/latest/)

`prod_dmo_nbody` runs the dark-matter-only N-body suite of WP1 (the halo layer) of the UNCUT project on GRICAD Kraken, and turns each output into the halo and matter statistics that the emulators of the halo layer are trained on.
The suite is 246 runs, every box from fixed amplitudes:

- the nine ratio geometries at each of 23 flat ΛCDM cosmologies, and the cheapest of them at four more;
- eight reference geometries at Planck 2015;
- the nine ratio geometries at Planck, run again with PKDGRAV3 at Σmν = 0, 0.06 and 0.3 eV.

Each run writes 132 outputs from z = 49 to 0.
Each output is analysed as it is written, its particles are deleted and its products are kept.

Version 0.1.0 provides:

- the suite specification (`suite/suite.yaml`) and the site profiles;
- the stages of a run (setup, N-body with each output analysed and deleted, finalise), with GADGET-4 on one or several nodes and with PKDGRAV3 on a GPU node;
- the per-output products, the ledger and `status`;
- the OAR scheduler, the deployment and the certification on Kraken;
- the releases for emulator training.

The documentation is at <https://prod-dmo-nbody.readthedocs.io>.
It covers the installation, a first run on a laptop, the commands on Kraken, the recovery of a run, the product files, and the explorations made before production.
`PLAN.md` holds the decisions and the Tracker, and `docs/status.md` the state of the runs.

<!-- install-start -->
## Installation

`prod_dmo_nbody` needs Python ≥ 3.11, NumPy, SciPy, h5py, numba and PyYAML.
The extras `cosmo` (CAMB) and `mpi` (mpi4py) serve the stages of a run.

```bash
git clone git@github.com:JohanComparat/prod_dmo_nbody.git
cd prod_dmo_nbody
pip install -e ".[dev,cosmo,mpi]"
```

On the maintainer's laptop the package is installed editable in the shared `dev` environment.
On Kraken, the jobs use the env `dev-full`, built from `~/software/dev_env` on each frontend (`kraken-cpu` and `kraken-gpu` have separate homes).
They run this package from the copy that `jobs/deploy.sh` sends, through `PYTHONPATH`.
The external codes (GADGET-4, Rockstar, consistent-trees, PKDGRAV3) are built from source in `$PDN_CODES` by the scripts of `nbody/`.

Every path and account setting is a `PDN_*` environment variable (docs: *Sites and environment variables*, *Installation*).
On a new machine, copy the template of the account settings and fill it in:

```bash
cp sites/site.local.sh.example sites/site.local.sh
```
<!-- install-end -->

<!-- quickstart-start -->
## Quick start

```bash
prod-dmo-nbody site                 # the resolved site profile; required variables that are unset are flagged
prod-dmo-nbody suite check          # suite/suite.yaml against what the code builds
prod-dmo-nbody suite show --stage planck
prod-dmo-nbody next                 # the runs ready for a job, in the suite's order
prod-dmo-nbody setup c00_L1334_N0315                 # P_lin, config/ and the GADGET-4 build
prod-dmo-nbody run c00_L1334_N0315 --stage all --walltime-h 48
prod-dmo-nbody status               # what is done and what remains, from the ledger
prod-dmo-nbody release build v0.1   # the tables for emulator training, from the finished runs
```

A run of the laptop test suite exercises the same stages (docs: *A first run on a laptop*):

```bash
prod-dmo-nbody suite tests --path $PDN_DATA/tests.yaml --every 11
prod-dmo-nbody setup c00_L0100_N0032 --suite $PDN_DATA/tests.yaml
prod-dmo-nbody run c00_L0100_N0032 --suite $PDN_DATA/tests.yaml --stage all --mpi-extra="--bind-to none"
```

On Kraken, `jobs/deploy.sh` sends the committed tree from the laptop, `prod-dmo-nbody certify --submit` certifies it in a job, and `prod-dmo-nbody submit <run>` queues the run (docs: *Running on Kraken*, *Recovery of a run*).
<!-- quickstart-end -->

## Documentation

The documentation is built with Sphinx from `docs/` (`make docs`, warnings as errors) and published on Read the Docs from the branch `production-software`.

## References

A publication that uses the products of the suite cites the codes they come from.
The documentation gives the full list, with the Python packages and the papers of the methods (*References*).

| Code | Use | Reference |
|---|---|---|
| GADGET-4 | gravity, initial conditions, light-cone shells | Springel V., Pakmor R., Zier O., Reinecke M., 2021, MNRAS, 506, 2871 |
| PKDGRAV3 | gravity of the runs with massive neutrinos | Potter D., Stadel J., Teyssier R., 2017, Comput. Astrophys. Cosmol., 4, 2 |
| Rockstar | haloes | Behroozi P. S., Wechsler R. H., Wu H.-Y., 2013, ApJ, 762, 109 |
| consistent-trees | merger trees | Behroozi P. S., et al., 2013, ApJ, 763, 18 |
| CAMB | linear power spectrum | Lewis A., Challinor A., Lasenby A., 2000, ApJ, 538, 473 |
| CLASS | linear species of the PKDGRAV3 runs | Blas D., Lesgourgues J., Tram T., 2011, JCAP, 07, 034 |
| HEALPix | pixels of the light-cone shells | Górski K. M., et al., 2005, ApJ, 622, 759 |

## Licence

MIT; see `LICENSE`.
