# Sites and environment variables

Every path, account and machine setting of the pipeline is a `PDN_*` environment variable, resolved by `prod_dmo_nbody.site`.
A site is `laptop`, `kraken-cpu`, `kraken-gpu`, `dahu` or `generic`.
Each site gives the variables its defaults.
`prod-dmo-nbody site` prints the resolved values and flags the required ones that are unset.

## How a value is chosen

The site is `PDN_SITE` when set.
Otherwise it is detected from the host name: `kraken-g*` is kraken-gpu, any other `kraken*` is kraken-cpu, `dahu*` is dahu, and anything else is laptop.
A variable takes the value in the environment when set, else the default of the site.
A default may refer to `{HOME}`, `{USER}` and to variables listed before it in the table below.
The Kraken data directory, for instance, is built from `PDN_PROJECT`.
A variable required on a site with no value stops every command that resolves the site, with a message naming it.

## Account settings

The account settings (`PDN_PROJECT`, `PDN_SSH_HOST`) have no default.
They go into `sites/site.local.sh`, which is git-ignored:

```bash
cp sites/site.local.sh.example sites/site.local.sh
```

The job scripts source `jobs/_env.sh`.
It reads `sites/site.local.sh`, then the conda bootstrap of the site (`sites/<site>.sh`).
It then activates the environment and exports every variable resolved by Python.

## Kraken

On both Kraken frontends the jobs use the conda env `dev-full`, which `~/software/build_devfull.sh` builds from `~/software/dev_env`.
The external codes are in `~/software/nbody_codes`, at the same commits as on the laptop.
This package runs there from a deployed copy.
`jobs/deploy.sh`, run on the laptop, sends `git archive HEAD` to `~/software/prod_dmo_nbody`, with the hash in `DEPLOYED_FROM` and `PDN_PROJECT` in its `sites/site.local.sh`.
`jobs/_env.sh` puts that copy first on `PYTHONPATH`.
The deploy refuses uncommitted changes and refuses to replace the copy while a job of this package (`pdn_*`) waits or runs.
On the frontend, `prod-dmo-nbody submit <run>` queues the jobs of a run through OAR (`prod_dmo_nbody.sched.oar`).
`jobs/fetch.sh` brings the ledger, the logs and what the runs keep back to `$PDN_DATA/<host>/` on the laptop.

## dahu

dahu (GRICAD) runs the GADGET-4 runs of the geometries given to it, on its Gold 5318Y nodes: 48 cores, 256 GB and about 360 GB of local SSD each.
The suite sizes every run in Kraken CPU nodes of 192 cores, so `PDN_NODES_PER_SUITE_NODE` = 4 gives a run of one such node four dahu nodes, with the same 192 cores and 1 024 GB.
A run of one suite node thus runs on several dahu nodes and needs the certificate on several nodes.
The codes are built with `-march=native` on a Gold 5318Y node, and `PDN_CPU_CONSTRAINT` keeps the jobs on that model.
dahu does not see `/hoyt`: `PDN_DATA` is on `/silenus/PROJECTS/<project>/<user>/prod_dmo_nbody`, the fast scratch of dahu, with its own ledger and certificates.
`sites/dahu.sh` sets `PDN_ANALYSIS_RANKS` and `PDN_ANALYSIS_RANKS_PER_NODE` to 2, since an analysis rank holds about 70 GiB with matter meshes of 1 024³ (R27).
The conda env is `dev`, built from the lock of `~/software/dev_env` (`dev-full` needs local checkouts that dahu lacks, and this package uses none of its extras), and `jobs/deploy.sh` reaches dahu with `PDN_SSH_HOST=dahu`.

## A new machine

On a new laptop the defaults follow `$HOME`, with the products in `~/data/prod_dmo_nbody`.
Another cluster uses the `generic` site, which requires `PDN_DATA`, `PDN_CONDA` and `PDN_ENV`.
A scheduler other than `local` also needs its adapter.

## The variables

```{include} _generated/sites.md
```

## Variables outside the site profile

The job scripts, the builds and the tests read eleven more variables, which `prod-dmo-nbody site` leaves out.

| Variable | Read by | Meaning |
|---|---|---|
| `PDN_SITE` | `prod_dmo_nbody.site`, `jobs/_env.sh` | the site, in place of the detection from the host name |
| `PDN_HOSTNAME` | `jobs/_env.sh` | the host name used for that detection, in place of `hostname` |
| `PDN_REPO` | `jobs/_env.sh` | the checkout the job scripts run from; by default the one they lie in |
| `PDN_REMOTE_REPO` | `jobs/deploy.sh`, `jobs/fetch.sh` | the deployed copy on the frontend, relative to the home or absolute; `software/prod_dmo_nbody` by default |
| `PDN_ANALYSIS_RANKS` | `prod_dmo_nbody.stages.nbody` | MPI ranks of the analysis of an output on one node; 16 by default |
| `PDN_ANALYSIS_RANKS_PER_NODE` | `prod_dmo_nbody.stages.nbody` | MPI ranks of the analysis on each node of a run on several nodes; 16 by default |
| `PDN_WALLTIME_H` | `jobs/run_part.sh` | walltime of the job in hours, set by the scheduler adapter |
| `PDN_NODEFILE` | `prod_dmo_nbody.nodes` | the file listing the nodes of the job, in place of `OAR_NODEFILE` |
| `PDN_NODE` | `prod_dmo_nbody.nodes` | the position of this process's node in the job, set by the launcher |
| `PDN_CACHE` | `jobs/_env.sh` | caches of numba and matplotlib; `$PDN_DATA/cache` by default, outside the home |
| `PDN_MAKE_JOBS` | `nbody/*/build.sh` | parallel jobs of `make`; 12 for GADGET-4 and monofonIC, 8 for FFTW and PKDGRAV3 |
| `PDN_PAPER_REPO` | `tests/` | the checkout of paper I, for the tests marked `paper` |

## Storage on Kraken

On Kraken, snapshots go to the node-local disk (`/var/tmp`), which survives only the job that wrote it.
Restart files, products and the ledger go to `/hoyt/PROJECTS/<project>/<user>/prod_dmo_nbody`, which every job sees.
`/hoyt` is purged of files untouched for 60 days.
A daily job on the frontend therefore mirrors the products, the ledger and the certificates to `/bettik/PROJECTS/<project>/<user>/prod_dmo_nbody`, which is kept.
The mirror is a script in the crontab of the frontend, outside this repository.
