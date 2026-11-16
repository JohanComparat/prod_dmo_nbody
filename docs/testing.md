# Testing

The tests are tiered so that a mistake costs seconds on the laptop, not core-hours on Kraken.
`make check` runs ruff, the comparison of `suite/suite.yaml` with the code, and tiers 0 and 1 with coverage; `make check-codes` runs tier 2.
Every test asserts a number, an identity or a refusal message.

| Tier | Where | What | Command |
|---|---|---|---|
| 0 | laptop, CI | units, kernels, configuration, store, ledger, lock, status | `make check` |
| 1 | laptop | the stages with stand-ins for GADGET-4 and Rockstar | `make check` |
| 2 | laptop | the stages with the real codes on 100 Mpc/h boxes of $16^3$ to $64^3$ particles | `make check-codes` |
| 3 | Kraken, in a job | the suite check and tiers 0 to 2; a run on two nodes is added in phase P4 | `prod-dmo-nbody certify` |
| 4 | every production run | physics gates before, during and after the run (phases P3 and P4) | in the stages |

## Tier 0

The kernels are checked against identities and known answers.
A Poisson field recovers its shot noise at every fold; a folded mesh equals the full mesh where they overlap; a Gaussian field recovers its spectrum.
Every product is the same, to round-off, when the particles are split into 1, 2, 7 or 16 pieces, which is what the multi-node analysis relies on.
The light-cone depth reproduces GADGET-4's count of box replicas, 1 064 for shells of 50 Mpc/h to 550 Mpc/h in a 100 Mpc/h box.

## Tier 1

`tests/fakes/fake_gadget.py` steps in $\ln a$ like GADGET-4, writes multi-file HDF5 snapshots of particles at random through the `snapdir_NNN` links, prints GADGET-4's log lines and honours the stop file and the time limit.
`tests/fakes/fake_rockstar.py` checks every block of the snapshot and writes catalogues of haloes at random.
The scenarios, ported from the feasibility study's job tests, run a $16^3$ run of six outputs:

* a run to the end, then again with nothing rewritten;
* a chain of two jobs, the first stopped at its deadline;
* Rockstar failing at one output, its snapshot kept and the output redone by the next job;
* GADGET-4 crashing, an output never written, a job too short for any part;
* a second job refused by the lock, SIGTERM to the job (the codes ended, the lock released, the stage `stopped`);
* a snapshot written again after a resume, deleted unread;
* `status`, `next` and `ledger` on the result.

## Tier 2

`prod-dmo-nbody suite tests --path <file>` writes a suite of three runs at Planck in 100 Mpc/h boxes, with HEALPix shells at $N_{\rm side}=64$.
`prod-dmo-nbody setup` and `prod-dmo-nbody run --stage all` then run them with GADGET-4 and Rockstar on the laptop.

## Tier 3

`prod-dmo-nbody certify` runs the suite check and the tests of tiers 0 to 2 (marker expression `not slow and not cluster and not gpu and not paper`) from the deployed copy, in a job on a compute node.
The tests run as on a laptop whatever `PDN_*` variables the job exports, except `PDN_CODES` and `PDN_PAPER_REPO`, so tier 2 uses the external codes of the cluster and its own scratch directories.
The comparison with the tables of paper I (marker `paper`) is left out, since the paper is not on the cluster and the suite check compares `suite/suite.yaml`, which carries those tables, with the code.
A certificate, `$PDN_DATA/certificates/<hash>.json`, is written only when every test passes and none is skipped; `prod-dmo-nbody submit` refuses a run of the frozen suite without the certificate of the deployed hash.
The steps on Kraken are in *Running on Kraken*.
