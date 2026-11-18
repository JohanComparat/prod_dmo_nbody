# Running on Kraken

This page gives the order of the commands that take a commit of this package to a run on GRICAD Kraken and bring its products back.
The laptop deploys and fetches; the frontend (`kraken-cpu`, or `kraken-gpu` for PKDGRAV3) certifies, submits and monitors; the compute nodes run the jobs.
The settings of each machine are in *Sites and environment variables*, and what a job does in *Stages of a run*.

## Deploy

On the laptop, with `PDN_SSH_HOST` and `PDN_PROJECT` in `sites/site.local.sh`:

```bash
make check                 # tiers 0 and 1
make check-codes           # tier 2, before every deploy
jobs/deploy.sh             # the committed tree to ~/software/prod_dmo_nbody on the frontend
```

The deploy refuses uncommitted changes and refuses to replace the copy while a job of this package (`pdn_*`) waits or runs.
The deployed copy reports its hash with the suffix `-deployed`, read from `DEPLOYED_FROM`.
A commit that is not deployed does not change what the jobs run, so a commit of the tracking files alone keeps the certificate of the deployed code valid.

## Certify

On the frontend, every command runs after the environment is activated:

```bash
cd ~/software/prod_dmo_nbody
source jobs/_env.sh && pdn_activate
python -m prod_dmo_nbody.cli certify --submit          # 16 cores for 1 h by default
```

The certification job runs the suite check and the tests of tiers 0 to 2 on a compute node (*Testing*).
If the suite agrees and every test passes with none skipped, it writes `$PDN_DATA/certificates/<hash>.json`, with the host, the versions of the env and the checksums of Rockstar and consistent-trees.
A failed or skipped test, a tree with changes or a suite that differs from the code leaves no certificate, and the job's log in `$PDN_DATA/logs/` gives the reason.
Each deploy of a new hash needs its own certificate.

A run on several nodes also needs the certificate of a job on several nodes:

```bash
python -m prod_dmo_nbody.cli certify --submit --nodes 2 --cores 16    # 16 cores on each of two nodes for 1 h
```

It adds the tests marked `cluster` (*Testing*) and writes `$PDN_DATA/certificates/<hash>.multinode.json`.

A PKDGRAV3 run needs the certificate of a job on a GPU node.
On the GPU frontend, whose home is not that of `kraken-cpu`, PKDGRAV3 and its FFTW are built once in `$PDN_CODES` (`nbody/fftw/build.sh`, then `nbody/pkdgrav3/build.sh` with `PDN_CUDA_ARCH=90`), and the same command certifies:

```bash
ssh kraken-gpu
cd ~/software/prod_dmo_nbody && source jobs/_env.sh && pdn_activate
python -m prod_dmo_nbody.cli certify --submit
```

On `kraken-gpu` it adds the tests marked `gpu`, PKDGRAV3 at 32³ and 33³ with its GADGET-4 twin (`make check-gpu` on the laptop), and writes `$PDN_DATA/certificates/<hash>.gpu.json`.

## Submit

```bash
python -m prod_dmo_nbody.cli next                       # the runs ready for a job, in the suite's order
python -m prod_dmo_nbody.cli submit <run> --walltime-h 12 --parts 2 --print   # the oarsub commands only
python -m prod_dmo_nbody.cli submit <run> --walltime-h 12 --parts 2
```

`submit` queues one or two parts of the run, the second starting after the first (`-a`), as jobs `pdn_<run>` with their output in `$PDN_DATA/logs/pdn_<run>.<job id>.{out,err}`.
OAR 3.0.3 starts a job whose anterior is itself still waiting, so no more than two parts are queued at a time; `submit <run> --next` adds one part after the running one.
A part that finds the run finished ends at once, and a part that finds it unfinished resumes from the restart files.
`submit` refuses:

* a run of the frozen suite without the certificate of the deployed hash (and, on several nodes, without its certificate on several nodes), or from a tree with changes;
* a run that already has a job waiting or running, except with `--next`;
* a walltime beyond `PDN_MAX_WALLTIME_H`.

A run of another specification, such as the test suite of `prod-dmo-nbody suite tests`, needs no certificate and may take part of a node (`--cores 8`).

## Monitor

```bash
oarstat -u
python -m prod_dmo_nbody.cli status                     # outputs done, core-hours used and predicted, per run
python -m prod_dmo_nbody.cli ledger <run>               # the records of one run
tail -f $PDN_DATA/logs/pdn_<run>.<job id>.out
```

A stage stopped at the walltime is recorded `stopped` and continues in the next part; a stage `failed` keeps the snapshot of the failed output, which the next part retries.
A lock whose heartbeat is older than 600 s on another host is stale and is taken over.

## Fetch

On the laptop:

```bash
jobs/fetch.sh              # every run
jobs/fetch.sh <run>        # one run
```

The ledger, the logs, the certificates and what each run keeps (products, catalogues, trees, light-cone shells, configuration, provenance and manifest) come back to `$PDN_DATA/<host>/`; snapshots, restart files and scratch stay on Kraken.
`PDN_DATA=$PDN_DATA/<host> prod-dmo-nbody status` then reads the fetched ledger.

## Release

```bash
prod-dmo-nbody release build v0.1 --stage planck     # the finished Planck runs
prod-dmo-nbody release list
```

A release gathers the products of the finished runs into the tables of *Using the outputs*, in `$PDN_DATA/releases/<version>/`; it is built where the products are, on the cluster or on the laptop after a fetch.
