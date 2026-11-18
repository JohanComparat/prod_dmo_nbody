# prod_dmo_nbody

`prod_dmo_nbody` runs the dark-matter-only N-body suite of WP1 (the halo layer) of the UNCUT project on GRICAD Kraken, and turns each output into the halo and matter statistics that the emulators of the halo layer are trained on.
The suite is 278 runs: the nine ratio geometries at each of 27 flat ΛCDM cosmologies, eight reference geometries at Planck 2015, and the nine ratio geometries at Planck rerun with PKDGRAV3 at Σmν = 0, 0.06 and 0.3 eV, every box from fixed amplitudes.
Each run writes 132 outputs from z = 49 to 0; each output is analysed as it is written and then deleted, and its products are kept.

Version 0.1.0 provides the suite specification (`suite/suite.yaml`), the site profiles, the stages of a run (setup, N-body with each output analysed and deleted, finalise), the per-output products, the ledger and `status`, and the OAR scheduler, deployment and certification on Kraken.
The multi-node runs, the PKDGRAV3 stage and the releases for emulator training follow the phases of `PLAN.md`.
The set of runs was revised on 16 November 2026 (`PLAN.md`, D30); the revised code is deployed and certified again before the first run.

<!-- install-start -->
## Installation

`prod_dmo_nbody` needs Python ≥ 3.11, NumPy and PyYAML.

```bash
git clone git@github.com:JohanComparat/prod_dmo_nbody.git
cd prod_dmo_nbody
pip install -e ".[dev]"
```

On the maintainer's laptop the package is installed editable in the shared `dev` environment, and no other environment is created.
On Kraken, the jobs use the env `dev-full`, built from `~/software/dev_env` on each frontend (`kraken-cpu` and `kraken-gpu` have separate homes), and run this package from the copy that `jobs/deploy.sh` sends, through `PYTHONPATH`.
The external codes (GADGET-4, Rockstar, consistent-trees, PKDGRAV3) are built from source in `$PDN_CODES` by the scripts of `nbody/`.

Every path and account setting is a `PDN_*` environment variable (docs: *Sites and environment variables*).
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

A run of the laptop test suite exercises the same stages in a few minutes:

```bash
prod-dmo-nbody suite tests --path $PDN_DATA/tests.yaml --every 11
prod-dmo-nbody setup c00_L0100_N0032 --suite $PDN_DATA/tests.yaml
prod-dmo-nbody run c00_L0100_N0032 --suite $PDN_DATA/tests.yaml --stage all --mpi-extra="--bind-to none"
```

On Kraken, `jobs/deploy.sh` sends the committed tree from the laptop, `prod-dmo-nbody certify --submit` certifies it in a job, and `prod-dmo-nbody submit <run>` queues the run (docs: *Running on Kraken*).
<!-- quickstart-end -->

## Documentation

The documentation is built with Sphinx from `docs/` (`make docs`) and published on Read the Docs.

## Licence

MIT; see `LICENSE`.
