# Recovery of a run

In most cases the next job of a run continues it where it stopped.
This page gives the states a run can be found in.
For each, it gives how the state shows, what the next job does by itself and what the operator does.
The mechanisms are described in [Stages of a run](stages.md).

## Reading the state

```bash
python -m prod_dmo_nbody.cli status                  # one line per run started
python -m prod_dmo_nbody.cli ledger <run>            # one line per stage and output, with the error
oarstat -u                                           # the jobs waiting and running
tail -50 $PDN_DATA/logs/pdn_<run>.<job id>.out       # the last job of the run
ls $PDN_DATA/runs/<run>/logs/                        # gadget.p<NNN>.log, rockstar/, nodes/
```

The record of a failed stage or output holds its `error`, and names the log to read.

## States and what follows

| State | Cause | The next job | The operator |
|---|---|---|---|
| `stopped` | the walltime, or OAR's checkpoint signal | continues from the restart files | queues a part if none waits (`submit <run>`, or `--next` behind a running job) |
| `stale` | the job died without recording it | takes over the lock after 600 s and continues | queues a part |
| `failed`, output | Rockstar, the products or the deletion of the snapshot failed | tries the output again if its snapshot is still on the node | reads the error; see the cases below |
| `failed`, stage | a code exited with an error, the disk gate, or a job too short for any part | starts the stage again | reads the error |
| `failed-gate` | an output failed a physics gate | leaves the stage `failed-gate` | reads the gate values and takes the decision to the principal investigator |

A snapshot lies on the local disk of one node and survives only the job that wrote it.
The next job therefore tries a failed output again only when it starts on the same node before the disk is cleaned.
Otherwise GADGET-4 writes the output again from restart files older than it, or the output is lost.

## An analysis killed for memory

When the kernel kills a rank of the analysis (exit 137), the analysis of that output runs again at once with half the ranks, down to one.
The record of the output then holds `ranks_killed`, and `peak_rss_gib` gives the memory the analysis needed.
A geometry whose outputs are killed repeatedly runs with fewer ranks from the start:

```bash
# in sites/site.local.sh of the deployed copy on the frontend
export PDN_ANALYSIS_RANKS=8
```

On a node of 672 GB, the analyses of $752^3$ particles in 480 Mpc/h ran out of memory at 16 ranks from 1.3 million haloes.
They ran at 8 ranks.
A deploy to the same directory replaces `sites/site.local.sh`, so the line is written again after it.

## A fault of the shared file system

The stage waits 300 s, then 900 s, before it tries a failed output or a failed part again.
These waits cover a fault of a few minutes.
A longer fault leaves the run `failed`, with a read or write error in the log (`Remote I/O error`, `my_fread`, `my_H5Fcreate`).
The operator then checks the restart files before queuing a new job.
GADGET-4 writes one `restart.<rank>` per rank in `$PDN_RESTART/<run>/restartfiles/` and keeps the set before as `bak-restart.<rank>`.

- A set with fewer files than the ranks of the run, or with files much shorter than the others, is incomplete.
  It goes to the attic, and the `bak-restart.*` files are renamed `restart.*`.
- With both sets damaged, the run starts again from its initial conditions.

## An output lost

A job killed in the middle of a part loses the snapshots written in that part, and the restart files written after them are past those outputs.
The stage then records the first output after the gap `failed`, with the error "outputs [...] were never analysed and their snapshots are gone".
There are two ways out, and the choice is the principal investigator's.

- **Start again from the initial conditions**, keeping the outputs done.
  GADGET-4 runs again from $z=49$, the snapshots of the outputs done are deleted unread, and the missing outputs are analysed.
  The first output analysed after a gap runs Rockstar unlinked when the binary haloes of the output before it are gone.
  The merger trees then start at that output.
- **Accept the gap**.
  The output has no product, and its record is written `done` by hand with a field `gap` that gives the reason and the date.
  Finalise then completes the run.
  The release builder reads the product file of every output recorded `done`, so it stops on such an output (R24 of `PLAN.md`).

Short parts bound the loss.
With `--run-options "--chunk 2"` a killed job loses at most two outputs.

## Starting again from the initial conditions

Every file is kept.
The files that would mislead the next job are moved to `$PDN_DATA/attic/<date>_<reason>/`, with the run name kept in the path.

1. Delete the waiting and running jobs of the run (`oardel`), and wait until they leave the list of `oarstat -u`.
   `submit` refuses a run that still has a job.
2. Move to the attic:
   - `$PDN_RESTART/<run>/restartfiles/`;
   - the part logs `$PDN_DATA/runs/<run>/logs/gadget.p*.log`, from which the stage reads the snapshots written;
   - the ledger records of the failed outputs, `$PDN_DATA/ledger/<run>/output_<NNN>.json`;
   - to analyse again from an output on, the records from that output on.
3. Keep the records of the outputs done, their product files and Rockstar's working directory.
4. Submit the run again.

`CONTINUE.md` records each restart with its attic directory, and the Tracker of `PLAN.md` the reason.

## Decisions of the principal investigator

Three actions wait for the go of the principal investigator: a restart from the initial conditions, an accepted gap, and anything that follows a `failed-gate`.
They cost core-hours or change what a release holds, and each is recorded in `CONTINUE.md` with its date.
