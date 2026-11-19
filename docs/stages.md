# Stages of a run

`prod-dmo-nbody run <run> --stage <stage>` runs one stage of a run, or all of them in order with `--stage all`, under the run's lock.
A run goes through three stages: setup, nbody and finalise.
Every stage records itself in the ledger and returns at once if its record says `done`, so a job can be submitted again at any time.
This page gives what each stage reads and writes, and how a job ends.

## Setup

Setup writes the linear spectrum of the cosmology, the configuration of the run and, with the external codes, its executable.

| Output | Content |
|---|---|
| `$PDN_DATA/linear/<cosmology>/ngenic_pk.txt` | the N-GenIC table of P_lin at $z=0$ from CAMB, shared by the runs of the cosmology |
| `$PDN_DATA/linear/<cosmology>/plin.json` | the same spectrum in h/Mpc and (Mpc/h)$^3$, its $\sigma_8$ and the CAMB version |
| `$PDN_DATA/runs/<run>/config/` | the files of *Configuration of a run* |
| `$PDN_CODES/builds/gadget4-<hash>/Gadget4` | the GADGET-4 build of the run's Config.sh, shared by the runs with the same Config.sh |

Setup refuses a cosmology whose CAMB $\sigma_8$ departs from the frozen value by more than $10^{-3}$, and a run whose GADGET-4 or Rockstar build is missing (`--no-build` skips the builds).

## Nbody

The nbody stage runs GADGET-4 in parts of 10 outputs (`--chunk`) and analyses every output between two parts, in order.

1. At the start, GADGET-4's `OutputDir` (`$PDN_RESTART/<run>`) receives a working copy of `param.txt` and a link `snapdir_NNN` to `$PDN_SCRATCH/<run>/snapdir_NNN` for every output not done.
2. A part ends when GADGET-4 has written its outputs: the stage writes the file `stop` in `OutputDir`, and GADGET-4 writes its restart files and ends.
3. Each output is analysed in turn.
   Rockstar finds the haloes of that snapshot alone, linked to the snapshot before, and writes `out_<k>.list` in `$PDN_RESTART/<run>/rockstar`.
   The products (*Product files*) go to `products/out_<NNN>.h5`; the store refuses a group that breaks its schema.
4. Only then are the snapshot files deleted, with the binary haloes of the output before.
   A run that keeps its catalogues gzips `out_<k-1>.list`, final once Rockstar has linked output $k$, into `catalogues/`; the other runs delete it.
5. GADGET-4 continues from its restart files.

The first part runs with the early `MaxSizeTimestep` (0.025 in $\ln a$) and `outputs_early.txt` until output 1, at $z=5$; the parts after it take the run's own step and the full output list.
GADGET-4 writes the light-cone mass shells in `OutputDir/mapsdir_NNN` as the light-cone crosses them.

An output that fails keeps its snapshot, is recorded `failed`, and ends the stage `failed`: Rockstar links each output to the one before, so the next output cannot go ahead of it.
Every output after the first also passes the physics gates (*Testing*, tier 4) before its snapshot is deleted; an output that fails one is recorded `failed-gate`, and the stage ends `failed-gate`, which no later job clears.
Before GADGET-4 runs, the stage checks that the scratch disk holds the snapshots of a part.
The next job retries it.
A snapshot that GADGET-4 writes again after a resume, its restart files being older than its last output, is deleted unread.

## PKDGRAV3 runs

The 27 neutrino runs (`_pkd000`, `_pkd006`, `_pkd030`) run PKDGRAV3 on one GPU node with the same three stages; `prod_dmo_nbody.stages.pkdgrav` replaces GADGET-4 in the nbody stage and keeps the rest.

Setup writes `config/run.par` (`prod_dmo_nbody.config.pkdgrav`), a Python script that PKDGRAV3 reads, in place of Config.sh and `param.txt`.
PKDGRAV3 makes its own 2LPT initial conditions at $z=49$ from the suite's seed and fixed amplitudes, and writes them as output 0, as in Part C7 of the feasibility study; N-GenIC is not used (D36).
Every PKDGRAV3 run of the suite, the one at $\Sigma m_\nu=0$ included, takes its background and linear species from a CLASS table with radiation (D34), `linear/<cosmology>/class_mnu<NNN>.hdf5`: photons, massless neutrinos and the metric, and the massive neutrinos above 0 eV, which PKDGRAV3 adds on a grid at every step.
`tools/make_class_tables.py` makes the tables with CONCEPT's class utility, outside the stages; setup refuses a run without its table.
The test suites (`prod-dmo-nbody suite tests --pkdgrav`) take instead the transfer function $T(k)=\sqrt{P_{\rm lin}(k)/k^{n_s}}$ of the cosmology's CAMB spectrum (`linear/<cosmology>/pkdgrav_tf.txt`), normalised to the frozen $\sigma_8$, with no radiation.
The particles carry $\Omega_{\rm cb}=\Omega_{\rm m}-\Omega_\nu$ at the cosmology's total $\Omega_{\rm m}$ (D33), so they are 0.45 and 2.27 per cent lighter at 0.06 and 0.3 eV than the suite's particle mass.

The GADGET-4 twin of a run at $\Sigma m_\nu=0$ (`_twin000`, `ics_from` that run in the suite) starts from its output 0, so that the two codes share their phases (D36).
The nbody stage of the PKDGRAV3 run keeps that output in `runs/<run>/snapshots/snapdir_000`, which the twin reads as `InitCondFile`, with no N-GenIC in its build; setup refuses the twin before the output exists.
`run --keep-outputs` keeps other outputs in the same place, for checks such as `tools/check_twin.py`.
Setup refuses a run whose particles need more than one node's memory at 134 B per particle, the peak RSS of a 512³ PKDGRAV3 run of the feasibility study.

PKDGRAV3 writes one stage of `nSteps`/`dRedTo` per output time of the suite, with base steps of $t(z=0)/100$ and at least one per output (139 base steps in all), so output $k$ is its step `sum(nSteps[:k])`.

| Path | Content |
|---|---|
| `$PDN_RESTART/<run>/run.par`, `restart.py` | the working parameter file, and the script that restores the last checkpoint with the wall time of the part |
| `$PDN_RESTART/<run>/chk/` | the last checkpoint, written when PKDGRAV3 stops |
| `$PDN_RESTART/<run>/maps/` | one HEALPix map per base step below $z=2$, a file per thread (`snap.<step>.hpb.<thread>`) |
| `$PDN_SCRATCH/<run>/pkd/snap.<step>` | the outputs, in PKDGRAV3's code units, on the node-local disk |

A part ends when PKDGRAV3 has written its outputs: the stage writes the file `STOP` in `$PDN_RESTART/<run>`, and PKDGRAV3 writes a checkpoint and an output at the step it reached, then ends.
With a deadline, `iWallRunTime` stops it the same way.
Before its inventory, each output is rewritten in GADGET-4's layout in `snapdir_NNN` (`prod_dmo_nbody.io.pkdgrav.to_gadget`: positions $(x'+1/2)L$, velocities times $100\,L\sqrt{a}/\sqrt{8\pi/3}$ km/s, IDs from 1), and Rockstar, the products and the gates read it as a GADGET-4 snapshot.
The outputs written at a stop, at a step that is no output time, and the checkpoints older than the last are deleted.
PKDGRAV3 prints nothing when it ends, so a part that exits with 0 before the last output is recorded `failed`, its log quoted.
Finalise moves the maps to `lightcone/healpix/` and PKDGRAV3's parameter files to `logs/pkdgrav3/`.

## On several nodes

A run on several nodes writes each snapshot file to the local disk of the node that writes it, so every step that touches the files runs on every node.
The job's nodes come from `OAR_NODEFILE` (or `PDN_NODEFILE`), and `prod_dmo_nbody.nodes` writes them to `$PDN_RESTART/<run>/hostfile` in the order in which Rockstar's server sorts its readers: by the text of their IP address.
GADGET-4 places its ranks on the hosts of that file in order, sets aside one listener rank per island of at most 64 ranks on each node, and writes file $i$ on the node of its first writing compute rank; Rockstar's reader $r$ reads block $r$, and each node forks as many readers as it holds files.
In that order every file is read on the node that wrote it, and the stage refuses a run in which one would not be.
Every program reaches the other nodes through `mpirun` with that hostfile, `PDN_MPI_AGENT` (`oarsh` on Kraken) and the job's environment exported.

For each output, the nbody stage then:

1. lists the files of the snapshot on every node and gives them Rockstar's header (`prod_dmo_nbody.nodeops inventory`, one rank per node), and refuses a snapshot whose files do not hold every particle once, whose number of files differs from the configuration, or with a file on another node than its Rockstar reader;
2. runs Rockstar's server on the job's first node and one client per node, each forking its readers and writers there, and stops both on a line of a client gone or of a fatal error, after which Rockstar would wait for ever;
3. computes the products with one rank per node (`prod_dmo_nbody.stages.analyse`): each rank reads the files on its own disk, the meshes and histograms are summed over the ranks, and rank 0 transforms them and writes the product file;
4. deletes the snapshot files on every node (`prod_dmo_nbody.nodeops delete`).

The products of a run on several nodes equal those of the same particles on one node to round-off (`tests/test_nodes.py`, two nodes played by two processes; `tests/test_cluster.py`, two nodes of the cluster).

## Finalise

Finalise refuses a run whose nbody stage is not done or whose outputs are not all done, and names the outputs missing.
For a run that keeps its catalogues, it also refuses to start without the consistent-trees build.

The merger trees take the catalogues of at least 20 000 bytes, as Rockstar's `gen_merger_cfg.pl` does; `prod_dmo_nbody.config.ctrees` writes the configuration from the run's cosmology, box and particle mass, with that script's rules for the box divisions, the timesteps tracked and the phantom haloes.
A failure from that point on is recorded `failed`, and the next job retries the stage.
It then:

* gzips the last catalogue of a run that keeps its catalogues, and builds its merger trees with consistent-trees into `catalogues/trees/` and `catalogues/hlists/`, gzipped;
* moves the mass shells to `lightcone/`;
* deletes the restart files, Rockstar's working directory, the `snapdir_NNN` links and the scratch directory;
* moves GADGET-4's diagnostics (`cpu.txt`, `info.txt`, `powerspecs/` and its parameter file) to `logs/gadget/` and removes `OutputDir`;
* writes `manifest.json` with the size and sha256 of every file kept.

## Jobs, deadlines and signals

A job knows its end from `--walltime-h` (or `--deadline`, in Unix time).
Before each part the stage sets GADGET-4's `TimeLimitCPU` so that GADGET-4 stops early enough for the analysis of the part's outputs.
The time kept is the larger of 2 700 s and 1.3 times the outputs of a part times the mean analysis time of the last three outputs, plus 600 s.
No part starts with less than 600 s left; the stage then ends `stopped`, and the next job continues from the restart files.
A job that leaves less than 600 s for GADGET-4 and finishes no output ends `failed`, so that a chain of jobs too short for any work stops.
GADGET-4 exits with status 0 when it refuses its settings, so a part that ends without one of GADGET-4's own stop messages fails the stage, with the last lines of the log in the error.

On SIGTERM or SIGUSR2 (OAR's walltime and checkpoint signals), the job ends every code it started, as a process group, records the running stage `stopped`, releases the lock and exits with status 143.

## The lock

The lock of a run is the directory `$PDN_DATA/runs/<run>/.lock`, created with `mkdir`, which is atomic on BeeGFS.
It holds the owner (host, process and job) and a heartbeat file that the job touches every 60 s.
A second job on the same host as a live owner is refused at once.
An owner on another host is alive while its heartbeat is younger than 600 s; the new job waits up to 720 s for it to go before it is refused.
A lock whose owner is dead or silent is taken over.

## The ledger

Each stage writes `$PDN_DATA/ledger/<run>/<stage>.json`, and each output `output_<NNN>.json`.
A record holds its state (`running`, `done`, `stopped`, `failed` or `failed-gate`), the time it started and ended, the attempts made, the git hash, host, process and job of the last attempt, and what the stage reports.
For an output, that is its scale factor, wall times, the bytes of the snapshot deleted, and the size and sha256 of its product file.
`prod-dmo-nbody status` aggregates the records against the suite, `prod-dmo-nbody next` lists the runs ready for a job and `prod-dmo-nbody ledger <run>` prints the records of one run.
