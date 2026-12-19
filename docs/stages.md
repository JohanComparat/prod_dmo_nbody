# Stages of a run

`prod-dmo-nbody run <run> --stage <stage>` runs one stage of a run, or all of them in order with `--stage all`, under the run's lock.
A run goes through three stages: setup, nbody and finalise.
Every stage records itself in the ledger and returns at once if its record says `done`, so a job can be submitted again at any time.
This page gives what each stage reads and writes, and how a job ends.
[Running on Kraken](runbook.md) gives the commands that submit the jobs.
[Recovery of a run](recovery.md) gives what the operator does after a failure.

## Setup

Setup writes the linear power spectrum of the cosmology, the configuration of the run and, with the external codes, its executable.

| Output | Content |
|---|---|
| `$PDN_DATA/linear/<cosmology>/ngenic_pk.txt` | the N-GenIC table of P_lin at $z=0$ from CAMB, shared by the runs of the cosmology |
| `$PDN_DATA/linear/<cosmology>/plin.json` | the same power spectrum in h/Mpc and (Mpc/h)$^3$, its $\sigma_8$ and the CAMB version |
| `$PDN_DATA/runs/<run>/config/` | the files of [Configuration of a run](configuration.md) |
| `$PDN_CODES/builds/gadget4-<hash>/Gadget4` | the GADGET-4 build of the run's Config.sh, shared by the runs with the same Config.sh |

Setup refuses a cosmology whose CAMB $\sigma_8$ departs from the frozen value by more than $10^{-3}$.
It also refuses a run whose GADGET-4 or Rockstar build is missing; `--no-build` skips the builds.

## Nbody

The nbody stage runs GADGET-4 in parts of ten outputs (`--chunk`) and analyses every output between two parts, in order.

1. At the start, GADGET-4's `OutputDir` (`$PDN_RESTART/<run>`) receives a working copy of `param.txt` and a link `snapdir_NNN` to `$PDN_SCRATCH/<run>/snapdir_NNN` for every output not done.
2. A part ends when GADGET-4 has written its outputs.
   The stage then writes the file `stop` in `OutputDir`, and GADGET-4 writes its restart files and ends.
3. Each output is analysed in turn.
   Rockstar finds the haloes of that snapshot alone, linked to the snapshot before, and writes `out_<k>.list` in `$PDN_RESTART/<run>/rockstar`.
   It also writes `out_<k-1>.list` again, with the descendant of every halo of output $k-1$.
   The products ([Product files](products.md)) go to `products/out_<NNN>.h5`.
   The accretion groups read the two catalogues and the state of the main branches of output $k-1$, `mainbranch_<NNN>.h5` in the same directory, and write that of output $k$.
   The store refuses a group that breaks its schema.
4. The snapshot files are then deleted, with the binary haloes and the state of the output before.
   `out_<k-1>.list` is final once Rockstar has linked output $k$.
   A run that keeps its catalogues gzips it into `catalogues/`, and the other runs delete it.
5. GADGET-4 continues from its restart files.

The first part runs with the early `MaxSizeTimestep` (0.025 in $\ln a$) and `outputs_early.txt` until output 1, at $z=5$.
The parts after it take the run's own step and the full output list.
GADGET-4 writes the light-cone mass shells in `OutputDir/mapsdir_NNN` as the light-cone crosses them.

An output that fails keeps its snapshot, is recorded `failed`, and ends the stage `failed`.
Rockstar links each output to the one before, so the outputs are analysed in order.
Every output after the first also passes the physics gates ([Testing](testing.md), tier 4) before its snapshot is deleted.
An output that fails one is recorded `failed-gate`, and the stage ends `failed-gate`.
That state stays until the operator acts.
Before GADGET-4 runs, the stage checks that the scratch disk holds the snapshots of a part.
A shortfall ends the stage `failed`, and the next job retries it.
After a resume from restart files older than its last output, GADGET-4 writes that output again, and the stage deletes the snapshot unread.

### Ranks and memory of the analysis

On one node, 16 MPI ranks (`ANALYSIS_RANKS_ONE_NODE`) compute the products of an output with haloes, and share the halo meshes.
`PDN_ANALYSIS_RANKS` sets another number, and 1 keeps the analysis in the job's own process.
When the kernel kills a rank for memory (`mpirun` exits with 137), the analysis of that output runs again at once with half the ranks, down to one, while its snapshot is still on the node.
The record of the output then holds the ranks that were killed (`ranks_killed`).
Every record holds the peak resident memory of the analysis (`peak_rss_gib`, summed over the ranks and of the largest rank).
On several nodes the analysis uses 16 ranks per node (`PDN_ANALYSIS_RANKS_PER_NODE` sets another number), each with the cores of the node divided by the ranks as threads.
Every rank holds every fold of the matter meshes: 14 GB at 752³ with two folds, 69 GB at 1024³ with four (the reference boxes), so 16 ranks would need more than the 672 GB of a node there.
An analysis killed for memory runs again at once with half the ranks per node, and the record holds `ranks_killed_per_node`.

### Faults of the shared file system

The stage waits and tries again when the shared file system fails for a few minutes.
An output whose analysis fails is tried again after 300 s, then after 900 s, while its snapshot is on the node and the job has the time.
A part of GADGET-4 that exits on a read or write error (the words of `prod_dmo_nbody.codes.IO_ERRORS` in its log) is started again from the restart files after the same waits.
A part whose log stays unchanged for 3 600 s is stopped as hung and started again once from the restart files.
A second silent part ends the stage `stopped`.

### Outputs lost and Rockstar unlinked

Rockstar links output $k$ to the binary haloes of output $k-1$.
Those files may be gone, or shorter than Rockstar's header of 256 bytes, while output $k-1$ is done.
Rockstar then runs output $k$ as the first snapshot of the run.
Its haloes have no progenitors, and the record of the output holds `rockstar_linked` false.
That output has no accretion group, and the histories of the main branches start again from it.

A job killed in the middle of a part loses the snapshots written in it, which lie on the node's disk, while the restart files may already be past them.
The stage then stops before Rockstar at the first output with a predecessor that is neither done nor on disk (`Nbody.lost_before`).
It records that output `failed`, with the outputs lost.
The run then starts again from older restart files or from its initial conditions ([Recovery of a run](recovery.md)).

## PKDGRAV3 runs

The 27 neutrino runs (`_pkd000`, `_pkd006`, `_pkd030`) run PKDGRAV3 on one GPU node with the same three stages.
`prod_dmo_nbody.stages.pkdgrav` replaces GADGET-4 in the nbody stage and keeps the rest.

Setup writes `config/run.par` (`prod_dmo_nbody.config.pkdgrav`), a Python script that PKDGRAV3 reads, in place of Config.sh and `param.txt`.
PKDGRAV3 makes its own 2LPT initial conditions at $z=49$ from the suite's seed and fixed amplitudes, in place of N-GenIC (D36).
It writes them as output 0, as in Part C7 of the feasibility study.
Every PKDGRAV3 run of the suite, the one at $\Sigma m_\nu=0$ included, takes its background and linear species from a CLASS table with radiation (D34), `linear/<cosmology>/class_mnu<NNN>.hdf5`.
The table holds the photons, the massless neutrinos and the metric, and the massive neutrinos above 0 eV.
PKDGRAV3 adds them on a grid at every step.
`tools/make_class_tables.py` makes the tables with the class utility of CONCEPT (Dakin et al. 2022), outside the stages.
Setup refuses a run without its table.
The test suites (`prod-dmo-nbody suite tests --pkdgrav`) take instead the transfer function $T(k)=\sqrt{P_{\rm lin}(k)/k^{n_s}}$ of the cosmology's CAMB power spectrum (`linear/<cosmology>/pkdgrav_tf.txt`), normalised to the frozen $\sigma_8$, without radiation.
The particles carry $\Omega_{\rm cb}=\Omega_{\rm m}-\Omega_\nu$ at the cosmology's total $\Omega_{\rm m}$ (D33).
They are therefore 0.45% and 2.27% lighter at 0.06 and 0.3 eV than the suite's particle mass.

The GADGET-4 twin of a run at $\Sigma m_\nu=0$ (`_twin000`, `ics_from` that run in the suite) starts from its output 0, so that the two codes share their phases (D36).
The nbody stage of the PKDGRAV3 run keeps that output in `runs/<run>/snapshots/snapdir_000`.
The twin reads it as `InitCondFile`, and its build leaves N-GenIC out.
Setup refuses the twin before the output exists.
`run --keep-outputs` keeps other outputs in the same place, for checks such as `tools/check_twin.py`.
Setup refuses a run whose particles need more than one node's memory at 134 B per particle, the peak RSS of a 512³ PKDGRAV3 run of the feasibility study.

PKDGRAV3 writes one stage of `nSteps`/`dRedTo` per output time of the suite, with base steps of $t(z=0)/100$ and at least one per output, 139 base steps in all.
Output $k$ is therefore its step `sum(nSteps[:k])`.

| Path | Content |
|---|---|
| `$PDN_RESTART/<run>/run.par`, `restart.py` | the working parameter file, and the script that restores the last checkpoint with the wall time of the part |
| `$PDN_RESTART/<run>/chk/` | the last checkpoint, written when PKDGRAV3 stops |
| `$PDN_RESTART/<run>/maps/` | one HEALPix map per base step below $z=2$, a file per thread (`snap.<step>.hpb.<thread>`) |
| `$PDN_SCRATCH/<run>/pkd/snap.<step>` | the outputs, in PKDGRAV3's code units, on the node-local disk |

A part ends when PKDGRAV3 has written its outputs.
The stage then writes the file `STOP` in `$PDN_RESTART/<run>`, and PKDGRAV3 writes a checkpoint and an output at the step it reached, then ends.
With a deadline, `iWallRunTime` stops it the same way.
Before its inventory, each output is rewritten in GADGET-4's layout in `snapdir_NNN` (`prod_dmo_nbody.io.pkdgrav.to_gadget`): positions $(x'+1/2)L$, velocities times $100\,L\sqrt{a}/\sqrt{8\pi/3}$ km/s, IDs from 1.
Rockstar, the products and the gates read it as a GADGET-4 snapshot.
The stage deletes the outputs written at a stop, whose step is between two output times, and the checkpoints older than the last.
PKDGRAV3 ends silently, so a part that exits with 0 before the last output is recorded `failed`, with its log quoted.
Finalise moves the maps to `lightcone/healpix/` and PKDGRAV3's parameter files to `logs/pkdgrav3/`.

## On several nodes

A run on several nodes writes each snapshot file to the local disk of the node that writes it, so every step that touches the files runs on every node.
The job's nodes come from `OAR_NODEFILE` (or `PDN_NODEFILE`).
`prod_dmo_nbody.nodes` writes them to `$PDN_RESTART/<run>/hostfile` in the order in which Rockstar's server sorts its readers, by the text of their IP address.
GADGET-4 places its ranks on the hosts of that file in order, and sets aside one listener rank per island of at most 64 ranks on each node.
It writes file $i$ on the node of its first writing compute rank.
Rockstar's reader $r$ reads block $r$, and each node forks as many readers as it holds files.
In that order every file is read on the node that wrote it, and the stage refuses a run that breaks this rule.
Every program reaches the other nodes through `mpirun` with that hostfile, `PDN_MPI_AGENT` (`oarsh` on Kraken) and the job's environment exported.

For each output, the nbody stage then:

1. lists the files of the snapshot on every node and gives them Rockstar's header (`prod_dmo_nbody.nodeops inventory`, one rank per node).
   It refuses a snapshot whose files miss or repeat a particle, whose number of files differs from the configuration, or with a file on another node than its Rockstar reader;
2. runs Rockstar's server on the job's first node and one client per node, each forking its readers and writers there.
   It stops both on a line of a client gone or of a fatal error, after which Rockstar would wait for ever;
3. computes the products with one rank per node (`prod_dmo_nbody.stages.analyse`).
   Each rank reads the files on its own disk, the meshes and histograms are summed over the ranks, and rank 0 transforms them and writes the product file;
4. deletes the snapshot files on every node (`prod_dmo_nbody.nodeops delete`).

The products of a run on several nodes equal those of the same particles on one node to round-off (`tests/test_nodes.py`, two nodes played by two processes; `tests/test_cluster.py`, two nodes of the cluster).

## Finalise

Finalise requires the nbody stage and every output to be done, and names the outputs missing.
For a run that keeps its catalogues, it also requires the consistent-trees build.

The merger trees take the catalogues of at least 20 000 bytes, as Rockstar's `gen_merger_cfg.pl` does.
They start at the last output whose Rockstar ran unlinked (`tree_first_output` in the record of the stage).
`prod_dmo_nbody.config.ctrees` writes the configuration from the run's cosmology, box and particle mass, with that script's rules for the box divisions, the timesteps tracked and the phantom haloes.
A failure from that point on is recorded `failed`, and the next job retries the stage.
Finalise then:

* gzips the last catalogue of a run that keeps its catalogues, and builds its merger trees with consistent-trees into `catalogues/trees/` and `catalogues/hlists/`, gzipped;
* moves the mass shells to `lightcone/`;
* deletes the restart files, Rockstar's working directory, the `snapdir_NNN` links and the scratch directory;
* moves GADGET-4's diagnostics (`cpu.txt`, `info.txt`, `powerspecs/` and its parameter file) to `logs/gadget/` and removes `OutputDir`;
* writes `manifest.json` with the size and sha256 of every file kept.

## Jobs, deadlines and signals

A job knows its end from `--walltime-h` (or `--deadline`, in Unix time).
Before each part the stage sets GADGET-4's `TimeLimitCPU` so that GADGET-4 stops early enough for the analysis of the part's outputs.
The time kept is the larger of 2 700 s and 1.3 times the outputs of a part times the mean analysis time of the last three outputs, plus 600 s.
A part needs at least 600 s to start.
With less, the stage ends `stopped`, and the next job continues from the restart files.
A job that leaves less than 600 s for GADGET-4 and finishes no output ends `failed`, so that a chain of jobs too short for any work stops.
GADGET-4 exits with status 0 when it refuses its settings.
A part that ends without one of GADGET-4's own stop messages therefore fails the stage, with the last lines of the log in the error.

On SIGTERM or SIGUSR2 (OAR's walltime and checkpoint signals), the job ends every code it started, as a process group, records the running stage `stopped`, releases the lock and exits with status 143.

## The lock

The lock of a run is the directory `$PDN_DATA/runs/<run>/.lock`, created with `mkdir`, which is atomic on BeeGFS.
It holds the owner (host, process and job) and a heartbeat file that the job touches every 60 s.
A second job on the same host as a live owner is refused at once.
An owner on another host is alive while its heartbeat is younger than 600 s.
The new job waits up to 720 s for it to go before it is refused.
A lock whose owner is dead or silent is taken over.

## The ledger

Each stage writes `$PDN_DATA/ledger/<run>/<stage>.json`, and each output `output_<NNN>.json`.
A record holds its state (`running`, `done`, `stopped`, `failed` or `failed-gate`), the time it started and ended, the attempts made, the git hash, host, process and job of the last attempt, and what the stage reports.
For an output, that is its scale factor, wall times, the bytes of the snapshot deleted, the size and sha256 of its product file, the value and limit of each gate, and the ranks of its analysis.
The record of the nbody stage holds the parts of the current job in `parts` and those of the jobs before it in `earlier_parts`, each with its job and git hash.

| Field of an output record | Present when |
|---|---|
| `gates` | the output is after the first: one entry per gate with `passed`, `value`, `limit` and `detail` |
| `ranks`, `peak_rss_gib` | the analysis ran under MPI |
| `steps_s` | always: the seconds of each step of the output (`inventory`, `convert` within it for PKDGRAV3, `rockstar`, `products`, `gates`, `tidy`, `keep`, `delete`, `sha256`) |
| `phases_s`, `phases_cpu_s`, `phases_rss_gib` | the output was analysed: the wall time of each phase of the analysis on its slowest rank, its CPU time summed over the ranks, and the peak memory of the largest rank at its end ([Timing of the pipeline](validation/timing.md)) |
| `rockstar_server_wall_s` | the output has a catalogue: the wall time of Rockstar's server, beside `rockstar_wall_s` of its clients |
| `ranks_killed` | the analysis was killed for memory and ran again with fewer ranks |
| `rockstar_linked` (false) | Rockstar ran without the haloes of the output before |
| `accretion_linked`, `accretion_dyn_output` | the output has accretion groups: the distinct haloes with a progenitor, and the earlier output of $\Gamma_{\rm dyn}$ |
| `accretion_state_bytes`, `accretion_wall_s` | the output has haloes: the size of the state of its main branches and the time of the accretion groups |
| `accretion_history_reset` | the state of the output before was missing or held other haloes than its catalogue, with the reason; the histories start again |
| `accretion_backfill` | `prod-dmo-nbody accretion` added the accretion groups from the kept catalogues, with the code version |
| `gap` | the output has no product and was recorded done by hand, with the reason and the date ([Recovery of a run](recovery.md)) |

The next job treats a stage or an output as new once its record is moved out of the ledger, to `$PDN_DATA/attic/<date>_<reason>/`.
`prod-dmo-nbody status` aggregates the records against the suite.
`prod-dmo-nbody next` lists the runs ready for a job, and `prod-dmo-nbody ledger <run>` prints the records of one run.
