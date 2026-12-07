# Running on Kraken

This page gives the order of the commands that take a commit of this package to a run on GRICAD Kraken and bring its products back.
The laptop deploys and fetches.
The frontend (`kraken-cpu`, or `kraken-gpu` for PKDGRAV3) certifies, submits and monitors.
The compute nodes run the jobs.
[Sites and environment variables](sites.md) gives the settings of each machine, [Stages of a run](stages.md) what a job does, and [Recovery of a run](recovery.md) what to do after a failure.

## Deploy

On the laptop, with `PDN_SSH_HOST` and `PDN_PROJECT` in `sites/site.local.sh`:

```bash
make check                 # tiers 0 and 1
make check-codes           # tier 2, before every deploy
jobs/deploy.sh             # the committed tree to ~/software/prod_dmo_nbody on the frontend
```

The deploy refuses uncommitted changes and refuses to replace the copy while a job of this package (`pdn_*`) waits or runs.
The deployed copy reports its hash with the suffix `-deployed`, read from `DEPLOYED_FROM`.
The jobs run the deployed copy, so a commit of the tracking files alone keeps the certificate of the deployed code valid.

A new version goes beside the jobs that run the old one, in another directory of the frontend:

```bash
PDN_REMOTE_REPO=software/prod_dmo_nbody_v2 jobs/deploy.sh
```

Every command below then runs from that directory, and the jobs submitted from it run its code.
The deploy writes `PDN_PROJECT` alone into the copy's `sites/site.local.sh`.
Any other setting made there by hand, such as `PDN_ANALYSIS_RANKS`, is lost with the next deploy to the same directory.

## Certify

On the frontend, every command runs after the environment is activated:

```bash
cd ~/software/prod_dmo_nbody
source jobs/_env.sh && pdn_activate
python -m prod_dmo_nbody.cli certify --submit          # 16 cores for 1 h by default
```

The certification job runs the suite check and the tests of tiers 0 to 2 on a compute node ([Testing](testing.md)).
If the suite agrees and every test passes with none skipped, it writes `$PDN_DATA/certificates/<hash>.json`, with the host, the versions of the env and the checksums of Rockstar and consistent-trees.
A failed or skipped test, a tree with changes or a suite that differs from the code prevents the certificate.
The job's log in `$PDN_DATA/logs/` then gives the reason.
Each deploy of a new hash needs its own certificate.

A run on several nodes also needs the certificate of a job on several nodes:

```bash
python -m prod_dmo_nbody.cli certify --submit --nodes 2 --cores 16    # 16 cores on each of two nodes for 1 h
```

It adds the tests marked `cluster` and writes `$PDN_DATA/certificates/<hash>.multinode.json`.

A PKDGRAV3 run needs the certificate of a job on a GPU node.
The GPU frontend has its own home.
PKDGRAV3 and its FFTW are built there once in `$PDN_CODES` (`nbody/fftw/build.sh`, then `nbody/pkdgrav3/build.sh` with `PDN_CUDA_ARCH=90`).
The same command then certifies:

```bash
ssh kraken-gpu
cd ~/software/prod_dmo_nbody && source jobs/_env.sh && pdn_activate
python -m prod_dmo_nbody.cli certify --submit
```

On `kraken-gpu` it adds the tests marked `gpu`: PKDGRAV3 at 32³ and 33³ with its GADGET-4 twin (`make check-gpu` on the laptop).
It writes `$PDN_DATA/certificates/<hash>.gpu.json`.

## Submit

```bash
python -m prod_dmo_nbody.cli next                       # the runs ready for a job, in the suite's order
python -m prod_dmo_nbody.cli submit <run> --walltime-h 12 --parts 2 --print   # the oarsub commands only
python -m prod_dmo_nbody.cli submit <run> --walltime-h 12 --parts 2
```

`submit` queues one or two parts of the run, the second starting after the first (`-a`).
The jobs are named `pdn_<run>`, with their output in `$PDN_DATA/logs/pdn_<run>.<job id>.{out,err}`.
OAR 3.0.3 starts a job whose anterior is itself still waiting, so at most two parts are queued at a time.
`submit <run> --next` adds one part after the running one.
A part that finds the run finished ends at once, and a part that finds it unfinished resumes from the restart files.
`submit` refuses:

* a run of the frozen suite without the certificate of the deployed hash, without its certificate on several nodes for a run on several nodes, without its certificate on a GPU node for a PKDGRAV3 run, or from a tree with changes;
* a run that already has a job waiting or running, except with `--next`;
* a walltime beyond `PDN_MAX_WALLTIME_H`.

A run of another specification, such as the test suite of `prod-dmo-nbody suite tests`, runs without a certificate and may take part of a node (`--cores 8`).
`--suite <file>` names that specification.
`--run-options` passes further options to `prod-dmo-nbody run` in the job, for example `--run-options "--chunk 2"` for parts of two outputs.
The outputs of a part are analysed once the part has ended, so short parts bound what a killed job loses.

We submit the runs released for production ([The suite](suite.md), *Runs released for production*).
Any other run of the frozen suite, the reference box `c00_L2713_N1875` in particular, waits for the go of the principal investigator.

## Monitor

```bash
oarstat -u
python -m prod_dmo_nbody.cli status                     # outputs done, core-hours used and predicted, per run
python -m prod_dmo_nbody.cli ledger <run>               # the records of one run
tail -f $PDN_DATA/logs/pdn_<run>.<job id>.out
```

A stage stopped at the walltime is recorded `stopped` and continues in the next part.
A stage `failed` keeps the snapshot of the failed output, which the next part retries.
A lock whose heartbeat is older than 600 s on another host is stale and is taken over.
`status` flags a run `stale` when a stage is recorded `running` while its records and the heartbeat of its lock are all older than 600 s.
Its job has ended without a record, and the next job resumes it.

[Status of the runs on Kraken](status.md) is written on the laptop from files made on the frontend:

```bash
# on the frontend, into a directory that the laptop then copies
python -m prod_dmo_nbody.cli status --all --json suite.json
oarstat -u -J > oar_cpu.json
# on the laptop
python tools/status_page.py <dir>
```

## Fetch

On the laptop:

```bash
jobs/fetch.sh              # every run
jobs/fetch.sh <run>        # one run
jobs/fetch.sh --no-catalogues <run>   # without the halo catalogues and trees
jobs/fetch.sh --lightcone <run>       # with the light-cone shells
jobs/fetch.sh --validation            # with the validation directory of the cluster
```

The ledger, the logs, the certificates and what each run keeps (products, catalogues, trees, configuration, provenance and manifest) come back to `$PDN_DATA/<host>/`.
Snapshots, restart files and scratch stay on Kraken, and the light-cone shells come with `--lightcone`.
Each product file comes back without its Fourier modes (`spectra/modes`, `halostats/modes`), which are about 54 of the 58 MB of an output of `L1334_N0315`.
The copy without them is made on the cluster in `$PDN_DATA/fetch_stage`.
The ledger on the laptop is a mirror: a record moved to the attic on the cluster leaves the laptop too.
The catalogues and trees of a run of 752³ particles take 1 GB or more.
`PDN_REMOTE_REPO` names the deployed copy whose site settings give the cluster's `PDN_DATA`, when it is another directory than `~/software/prod_dmo_nbody`.
`PDN_DATA=$PDN_DATA/<host> prod-dmo-nbody status` then reads the fetched ledger.

## Release

```bash
prod-dmo-nbody release build v0.1 --stage planck     # the finished Planck runs
prod-dmo-nbody release list
```

A release gathers the products of the finished runs into the tables of [Using the outputs](using_outputs.md), in `$PDN_DATA/releases/<version>/`.
It is built on the cluster, where the product files are whole.
A release refuses a product file whose sha256 differs from that of its ledger record, and the files fetched to the laptop come without their Fourier modes.
