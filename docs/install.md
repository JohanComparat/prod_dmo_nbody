# Installation

`prod_dmo_nbody` needs Python ≥ 3.11 with NumPy, SciPy, h5py, numba and PyYAML.
This page gives the installation on a laptop, the settings of an account, and what Kraken or another cluster needs.

## On a laptop

```bash
git clone git@github.com:JohanComparat/prod_dmo_nbody.git
cd prod_dmo_nbody
pip install -e ".[dev,cosmo,mpi]"
```

| Extra | Packages | Needed for |
|---|---|---|
| `cosmo` | CAMB | the setup stage, which solves the linear power spectrum |
| `mpi` | mpi4py | the analysis on several ranks and the runs on several nodes |
| `dev` | pytest, pytest-cov, pytest-xdist, ruff | `make check` |
| `docs` | Sphinx ≥ 7, furo, myst-parser ≥ 2, sphinx-copybutton | `make docs` |

mpi4py must be built against the Open MPI that runs GADGET-4.
The stages also need the external codes, built once in `$PDN_CODES` ([External codes](codes.md)).
Their builds take a C and C++ compiler, Open MPI, FFTW, GSL, HDF5, CHEALPix and cfitsio from the environment.
We use one conda environment for the package and the codes, named by `PDN_CONDA` and `PDN_ENV`.

`make check` then runs the tests that need no external code, in a few minutes:

```bash
make check
```

## Settings of an account

Every path and account setting is a `PDN_*` environment variable with a default per site ([Sites and environment variables](sites.md)).
The settings of an account go into a git-ignored file:

```bash
cp sites/site.local.sh.example sites/site.local.sh
```

| Variable | Set it when |
|---|---|
| `PDN_PROJECT` | on Kraken: the OAR project charged for the jobs |
| `PDN_SSH_HOST` | on the laptop: the ssh alias of the frontend, for `jobs/deploy.sh` and `jobs/fetch.sh` |
| `PDN_DATA` | the outputs go elsewhere than `~/data/prod_dmo_nbody` |
| `PDN_CONDA`, `PDN_ENV` | the conda installation is elsewhere than `~/software/miniforge3`, or the environment has another name than `dev` |

`prod-dmo-nbody site` prints the resolved values and flags a required variable that is unset.

## On Kraken

The two frontends, `kraken-cpu` and `kraken-gpu`, have separate homes.
Each therefore needs its own environment, its own builds of the external codes and its own deployed copy.

1. An environment `dev-full` in `~/miniforge3`, with the packages above.
   Ours holds CAMB 1.6.6, mpi4py 4.1.2, gcc 15.3 and Open MPI 5.0.11.
2. The external codes in `~/software/nbody_codes`, built on a compute node of the kind the jobs run on, since the builds use `-march=native` ([External codes](codes.md)).
3. On the laptop, `PDN_SSH_HOST` and `PDN_PROJECT` in `sites/site.local.sh`.

On Kraken this package runs from a deployed copy, without installation.
`jobs/deploy.sh` sends the committed tree to `~/software/prod_dmo_nbody`, and the job scripts put that copy first on `PYTHONPATH`.
Every command on the frontend runs after:

```bash
cd ~/software/prod_dmo_nbody
source jobs/_env.sh && pdn_activate
python -m prod_dmo_nbody.cli site
```

[Running on Kraken](runbook.md) continues from there.

## On another cluster

`PDN_SITE=generic` selects the site `generic`.
It requires `PDN_DATA`, `PDN_CONDA` and `PDN_ENV`, which have no default there.
`PDN_SCHEDULER` is `local` or `oar`.
Another scheduler needs an adapter with the interface of `prod_dmo_nbody.sched.base`.
