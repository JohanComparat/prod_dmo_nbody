# Testing

The tests come in five tiers, from seconds on the laptop to the gates of every production run, so that a mistake is caught before it costs core-hours on Kraken.
`make check` runs ruff, the comparison of `suite/suite.yaml` with the code, and tiers 0 and 1 with coverage.
`make check-codes` runs tier 2.
`make check` precedes every commit and `make check-codes` every deploy to Kraken.
Every test asserts a number, an identity or a refusal message.

| Tier | Where | What | Command |
|---|---|---|---|
| 0 | laptop, CI | units, kernels, configuration, store, ledger, lock, status | `make check` |
| 1 | laptop | the stages with stand-ins for GADGET-4 and Rockstar | `make check` |
| 2 | laptop | the stages with the real codes on 100 Mpc/h boxes of $16^3$ to $64^3$ particles | `make check-codes` |
| 3 | Kraken, in a job | the suite check and tiers 0 to 2; on two nodes, also the tests marked `cluster`; on a GPU node, also those marked `gpu` | `prod-dmo-nbody certify [--nodes 2]` |
| 4 | every run | the disk gate before GADGET-4, the physics gates on every output | in the nbody stage |

The markers of `pyproject.toml` select the tests of each command.

| Marker | Tests | Run by |
|---|---|---|
| `slow` | a Boltzmann solve, or more than a few seconds | `make check`; left out of CI and of the certificates |
| `codes` | the built external codes in `$PDN_CODES` | `make check-codes` |
| `mpi` | several ranks under `mpirun` | `make check` |
| `cluster` | two nodes of Kraken, in a job | `certify --nodes 2` |
| `gpu` | PKDGRAV3 on a CUDA GPU | `make check-gpu`; `certify` on `kraken-gpu` |
| `c8` | the cancellation test C8 at 120 Mpc/h with the real codes, about an hour | `make check-c8` |
| `paper` | the tables of paper I, from its LaTeX source | `make check` on a machine with `PDN_PAPER_REPO` |
| `emu` | the contract with `emu_hmf` | `make check` on a machine with the emulators |

## Tier 0

The kernels are checked against identities and known answers.
A Poisson field recovers its shot noise at every fold.
A folded mesh equals the full mesh where they overlap.
A Gaussian field recovers its power spectrum.
Every product is the same, to round-off, when the particles are split into 1, 2, 7 or 16 pieces, as the multi-node analysis requires.
The light-cone depth reproduces GADGET-4's count of box replicas, 1 064 for shells of 50 Mpc/h to 550 Mpc/h in a 100 Mpc/h box.
Haloes that grow as $M \propto a^{2.05}$ over the 132 output times, with their identifiers shuffled at every output, give $\Gamma = 2.05$ in both accretion groups.
With a noise of 0.1 in $\ln M$, the mean growth in bins of the midpoint mass stays within 3σ of the truth, while the two other binnings move by ±0.009.

## Tier 1

`tests/fakes/fake_gadget.py` steps in $\ln a$ like GADGET-4 and writes multi-file HDF5 snapshots of particles at random through the `snapdir_NNN` links.
It prints GADGET-4's log lines and honours the stop file and the time limit.
`tests/fakes/fake_rockstar.py` checks every block of the snapshot and writes catalogues of haloes at random, with the descendants of the output before.
The scenarios, ported from the feasibility study's job tests, run a $16^3$ run of six outputs:

* a run to the end, then again with nothing rewritten;
* a chain of two jobs, the first stopped at its deadline;
* Rockstar failing at one output, its snapshot kept and the output redone by the next job;
* GADGET-4 crashing, an output never written, a job too short for any part;
* a second job refused by the lock, SIGTERM to the job (the codes ended, the lock released, the stage `stopped`);
* a snapshot written again after a resume, deleted unread;
* the accretion groups of the stage equal to those of the kept catalogues, absent at an output that Rockstar ran unlinked, and added again by `prod-dmo-nbody accretion` after their removal;
* `status`, `next` and `ledger` on the result.

The same run is made on two nodes, each played by a process with its own scratch directory.
It places every snapshot file on the disk of the node that writes it.
The fake Rockstar client of each node checks that the blocks its readers read are on its disk.
The products of every output equal those of the run on one node.
The release built from the run's products holds the same bytes when built twice, and its table of the mass function feeds `emu_hmf` (marker `emu`, a laptop test).

## Tier 2

`prod-dmo-nbody suite tests --path <file>` writes a suite of three runs at Planck in 100 Mpc/h boxes, with HEALPix shells at $N_{\rm side}=64$.
`prod-dmo-nbody setup` and `prod-dmo-nbody run --stage all` then run them with GADGET-4 and Rockstar on the laptop.
With `--pkdgrav`, each box also has its PKDGRAV3 twin at $\Sigma m_\nu=0$.
`make check-gpu` runs the tests marked `codes` and `gpu` (`tests/test_pkdgrav_codes.py`): the initial conditions of PKDGRAV3 at $N=33$, a 32³ run through every stage, and the same box with GADGET-4.
Tier 1 runs the PKDGRAV3 stage with `tests/fakes/fake_pkdgrav.py` (`tests/test_pkdgrav.py`).

## Tier 3

`prod-dmo-nbody certify` runs the suite check and the tests of tiers 0 to 2 (marker expression `not slow and not cluster and not gpu and not paper and not emu`) from the deployed copy, in a job on a compute node.
The tests ignore the `PDN_*` variables that the job exports, except `PDN_CODES` and `PDN_PAPER_REPO`.
Tier 2 therefore uses the external codes of the cluster and its own scratch directories.
The comparison with the tables of paper I (marker `paper`) is left out, since the paper is absent from the cluster.
The suite check covers it: it compares `suite/suite.yaml`, which carries those tables, with the code.
The contract with `emu_hmf` (marker `emu`) is left out too, since the cluster's env may lack that package.

With `--nodes 2`, the job runs on two nodes and adds the tests marked `cluster`.

- The products of a snapshot whose files lie on the disks of both nodes, computed by one rank per node, equal those of one rank reading every file.
- A $32^3$ run of the test suite goes through every stage on both nodes with GADGET-4 and Rockstar.

It writes `$PDN_DATA/certificates/<hash>.multinode.json`, which `prod-dmo-nbody submit` requires for a run on several nodes.
On `kraken-gpu` the job adds the tests marked `gpu` and writes `<hash>.gpu.json`, which `submit` requires for a PKDGRAV3 run.
A certificate, `$PDN_DATA/certificates/<hash>.json`, is written when every test passes and none is skipped.
`prod-dmo-nbody submit` refuses a run of the frozen suite without the certificate of the deployed hash.
The steps on Kraken are in [Running on Kraken](runbook.md).

## Tier 4

The nbody stage of every run applies the gates of `prod_dmo_nbody.gates`.

| Gate | When | Passes if | A failure |
|---|---|---|---|
| disk | before GADGET-4 | the scratch disk holds the snapshots of a part, 32 bytes per particle shared over the nodes | fails the stage; the next job retries |
| growth | every output after the first | the fold-1 shells with $k \le 0.03$ h/Mpc (or the first shell) grow from output 0 as $(D/D_0)^2$ within 2% plus $\Delta^2_{\rm lin}$ at the largest $k$ used | records the output and the stage `failed-gate` |
| hmf | outputs at $z \le 2$ with three bins of 100 haloes above 100 particles | the median ratio of ${\rm d}n/{\rm d}\ln M$ at 200m to the fit of Tinker et al. (2008) lies within 30% of 1 | records the output and the stage `failed-gate` |

An output that fails a physics gate keeps its snapshot for inspection.
The state `failed-gate` stays, and the run waits for a decision.

`tools/calibrate_gates.py` measures both physics gates on the runs of the feasibility study and writes `$PDN_DATA/validation/gates_calibration.json`.
We measured them on `c00_L2896_N0420`, `c00_L1310_N0882` and `c00_L2818_N0800`.
The first three shells depart from linear growth by at most 0.65% over the 132 outputs, and the ratio of the growth gate by at most 1.2%.
The medians of the mass function lie between 0.902 and 1.078 of Tinker et al. (2008) where the gate applies.
The one bin of 117 haloes at $z=3.24$ gives 1.554, outside the range of the gate.
For comparison, a run in which GADGET-4 reached `TimeMax` too early has a growth ratio of 0.24.

The fake GADGET-4 of tier 1 displaces a lattice by $D(a)$ times a fixed Gaussian field, so that its runs pass the growth gate.
`FAKE_STALL_AFTER` stops that growth to test the failure.
