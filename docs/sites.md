# Sites and environment variables

Every path, account and machine setting of the pipeline is a `PDN_*` environment variable, resolved by `prod_dmo_nbody.site`.
A site is `laptop`, `kraken-cpu`, `kraken-gpu` or `generic`; each gives the variables its default.
`prod-dmo-nbody site` prints the resolved values and flags the required ones that are unset.

## How a value is chosen

The site is `PDN_SITE` when set; otherwise it is detected from the host name: `kraken-g*` is kraken-gpu, any other `kraken*` is kraken-cpu, and anything else is laptop.
A variable takes the value in the environment when set, else the default of the site.
A default may refer to `{HOME}`, `{USER}` and to variables listed before it in the table below; the Kraken data directory, for instance, is built from `PDN_PROJECT`.
A variable required on a site with no value stops every command that resolves the site, with a message naming it.

## Account settings

The account settings (`PDN_PROJECT`, `PDN_SSH_HOST`) have no default and are never committed.
They go into `sites/site.local.sh`, which is git-ignored:

```bash
cp sites/site.local.sh.example sites/site.local.sh
```

The job scripts source `jobs/_env.sh`, which reads `sites/site.local.sh`, then the conda bootstrap of the site (`sites/<site>.sh`), activates the environment and exports every variable resolved by Python.

## Kraken

On both Kraken frontends the jobs use the conda env `dev-full`, which `~/software/build_devfull.sh` builds from `~/software/dev_env`, and the external codes in `~/software/nbody_codes`, the same commits as on the laptop.
This package is not installed there: `jobs/deploy.sh`, run on the laptop, sends `git archive HEAD` to `~/software/prod_dmo_nbody` with the hash in `DEPLOYED_FROM` and `PDN_PROJECT` in its `sites/site.local.sh`, and `jobs/_env.sh` puts that copy first on `PYTHONPATH`.
The deploy refuses uncommitted changes and refuses to replace the copy while a job of this package (`pdn_*`) waits or runs.
On the frontend, `prod-dmo-nbody submit <run>` queues the jobs of a run through OAR (`prod_dmo_nbody.sched.oar`); `jobs/fetch.sh` brings the ledger, the logs and what the runs keep back to `$PDN_DATA/<host>/` on the laptop.

## A new machine

A new laptop needs nothing: the laptop defaults follow `$HOME`, with the products in `~/data/prod_dmo_nbody`.
Another cluster uses the `generic` site, which requires `PDN_DATA`, `PDN_CONDA` and `PDN_ENV`; a scheduler other than `local` also needs its adapter.

## The variables

```{include} _generated/sites.md
```

On Kraken, snapshots go to the node-local disk (`/var/tmp`), which survives only the job that wrote it, and restart files, products and the ledger go to `/hoyt/PROJECTS/<project>/<user>/prod_dmo_nbody`, which every job sees.
`/hoyt` is purged of files untouched for 60 days, so a daily job on the frontend mirrors the products, the ledger and the certificates to `/bettik/PROJECTS/<project>/<user>/prod_dmo_nbody`, which is not purged.
Until 4 December 2026 everything was on `/bettik`, which failed for minutes at a time (R22).
