# Glossary

This page defines the terms and the identifiers used in the documentation, in `PLAN.md` and in `CONTINUE.md`.

## Runs and boxes

Run identifier
: `<cosmology>_L<LLLL>_N<NNNN>`, with an optional suffix.
  `c00_L1334_N0315` is cosmology c00 in a box of 1 334 Mpc/h with $315^3$ particles, run with GADGET-4.
  `_pkd006` marks the PKDGRAV3 run at $\sum m_\nu = 0.06$ eV; the three digits are in units of 0.01 eV.
  `_twin000` marks the GADGET-4 run started from output 0 of the PKDGRAV3 run at 0 eV.

Cosmology
: one of c00 to c26.
  c00 is Planck 2015, c01 to c10 move one parameter (the axial runs), and c11 to c26 are the corners of the design ([The suite](suite.md)).

Geometry
: a box side and a particle number, `L1334_N0315`.

Reference box
: one of the eight geometries run at Planck only, which give the level of ${\rm d}n/{\rm d}M$, $b$ and $c$.

Ratio box
: one of the nine geometries run at every cosmology with the phases of Planck, which give the dependence on cosmology as a ratio to c00.

Fixed amplitudes
: initial conditions whose modes have exactly the amplitude of the linear power spectrum, with random phases (Angulo & Pontzen 2016).

Twin
: two runs from the same initial conditions: a ratio box and its box at Planck, or a GADGET-4 and a PKDGRAV3 run.

## Stages, parts and outputs

Stage of a run
: setup, nbody or finalise ([Stages of a run](stages.md)).

Stage of the suite
: planck, axial, corners or neutrinos: the group a run is submitted in.

Part
: one execution of GADGET-4 or PKDGRAV3 inside a job, which writes ten outputs by default and stops.
  The outputs are analysed between two parts.

Job
: one submission to the scheduler, limited by its walltime.
  A run takes a chain of jobs.

Output
: one of the 132 times of a run, numbered 000 to 131.
  Output 0 holds the initial conditions at $z=49$ and output 131 is $z=0$.

Snapshot
: the particles of an output, on the local disk of the node, deleted once analysed.

Product file
: `products/out_<NNN>.h5`, the statistics of one output ([Product files](products.md)).

Release
: the products of the finished runs gathered into tables for the emulators ([Using the outputs](using_outputs.md)).

## Operations

Ledger
: `$PDN_DATA/ledger/<run>/`, one JSON record per stage and per output, with its state: `running`, `done`, `stopped`, `failed` or `failed-gate`.

Lock
: the directory `runs/<run>/.lock`, which one job holds while it works on a run.

Gate
: a test that an output must pass before its snapshot is deleted.
  The two physics gates test the growth of the largest scales and the mass function ([Testing](testing.md), tier 4).

Certificate
: `$PDN_DATA/certificates/<hash>.json`, written when every test passes in a job on the cluster for the deployed commit.
  `submit` requires it for the frozen suite.

Deployed copy
: the committed tree that `jobs/deploy.sh` sends to the frontend, with its hash in `DEPLOYED_FROM`.

Attic
: `$PDN_DATA/attic/<date>_<reason>/`, where ledger records, restart files and logs are moved and kept ([Recovery of a run](recovery.md)).

Stale
: a run whose ledger says `running` while its job has ended.

## Checks

C8
: the cancellation test: a coarse box and a fine one of 64 times more particles from the same modes, at several cosmologies.

$D_c$
: the ratio of the coarse-to-fine halo counts at cosmology c to the same ratio at c00.
  The ratio boxes need it equal to 1 within 1% in the haloes of 20 to 50 particles.

Particle cut
: the lowest number of particles per halo at which a ratio box is used.

c(M) set
: $752^3$ particles in 240 Mpc/h at the 27 cosmologies, for the concentration–mass relation.

Universality
: a statistic is universal if it is the same in every cosmology at fixed peak height $\nu = \delta_c/\sigma(M, z)$.

Main progenitor
: of a halo of an output, the most massive halo of the output before whose descendant, in Rockstar's catalogue, is the halo.

Crossing time
: $t_{\rm dyn} = 2R_{\rm 200m}/V_{\rm 200m} = a^{3/2}/(5H_0\sqrt{\Omega_{\rm m}})$, the same for every halo of an output.

$\Gamma_{\rm dyn}$
: the accretion rate $\Delta\ln M_{\rm 200m}/\Delta\ln a$ of a halo along its main branch over one crossing time.

## Identifiers of the plan

`PLAN.md` numbers its entries, and the other files cite them.

| Prefix | Entry | Example |
|---|---|---|
| D | a decision, with its date and source | D30, the amended suite of 17 geometries |
| P | a software phase | P5, the PKDGRAV3 stage |
| S | a production stage of the suite | S1, the 17 runs at Planck |
| M | a milestone of the proposal | M1, June 2028 |
| CHK | a check, with where it ran and its result | CHK13, the universality of every halo statistic |
| R | an open question or a risk | R22, the faults of /bettik |
