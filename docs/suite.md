# The suite

The suite is 272 runs over 18 box geometries and 27 cosmologies, specified once in `suite/suite.yaml`.
This page gives the cosmologies, the geometries, the runs with massive neutrinos, the output times, the order in which the runs are submitted, the runs released for production and the sets of runs outside the suite.
The tables are written from `suite/suite.yaml` when the documentation is built.

## Cosmologies

The 27 cosmologies are flat ΛCDM with $w_0=-1$ and $w_a=0$.
The neutrinos are massless in all but 20 runs of the neutrino stage.

- c00 is the Planck 2015 cosmology (Planck Collaboration XIII 2016) of Uchuu (Ishiyama et al. 2021).
- c01–c10 move one parameter to a face of the box of `emu_hmf`, with the others at Planck.
- c11–c26 are the corners of the half fraction $2^{5-1}$ of the five parameters, with $E = ABCD$.

With Planck, the 27 points determine a full quadratic in $\Omega_{\rm m}$, $\Omega_{\rm b}$, $h$, $n_{\rm s}$ and $A_{\rm s}$ (21 coefficients), with six to spare.
$\sigma_8$ is derived.
Its value comes from the feasibility study (ggah_mod `CambPk`), and CAMB 1.6.6 reproduces it to $4\times10^{-4}$ (`tests/test_design.py`).

```{include} _generated/suite_cosmologies.md
```

## Box geometries

Eight reference boxes at Planck give the level of $\dd n/\dd M$, $b$ and $c$.
Ten ratio boxes give their dependence on cosmology as ratios to Planck.
They run at 23 cosmologies: the axial points in $\Omega_{\rm b}$ and $n_{\rm s}$ (c03, c04, c07, c08) keep only `L1334_N0315`, which ran before the decision (`PLAN.md`, D39).
A model of the effective slope of the linear power spectrum and of the growth rate, fitted on the axial points in $\Omega_{\rm m}$, $h$ and $A_{\rm s}$, predicts their $c$ to 0.47 per cent and their multiplicity function to 0.20 per cent ([Cosmologies the halo products need](validation/campaign.md)).
The 32 runs left out were predicted at $2.77\times10^6$ core-hours, 5.8 per cent of the suite.
A reference box resolves the lower edge of a $0.5$-dex window of $M_{200{\rm m}}$ with 500 particles for $\dd n/\dd M$, 200 for $b$ and 2 000 for $c$.
A ratio box resolves it with 200, 200 and 2 000 particles (`PLAN.md`, D41; [The particle cut of the ratio boxes](validation/r1_cut.md)).
The error of one cosmology is the statistical errors of the reference and of the ratio, added in quadrature.
The feasibility study sized the boxes so that it stays within the tolerance of the halo layer in every window with ratio boxes at 20 particles (`docs/24_suite_errors.md`).
At 200 particles we replaced seven of its nine ratio boxes so that their windows again hold 200 particles at the lower edge (`PLAN.md`, D44): the four galaxy boxes keep $N$ in a side $10^{1/3}$ times smaller, and the three cluster boxes keep their side with $10^{1/3}$ times $N$.
`L1334_N0315`, whose 30 runs were done, stays beside `L1334_N0686`, with which it forms a pair of one box at two resolutions.
The suite then meets the tolerance on $\dd n/\dd M$ and $c$ in every window, and reaches 0.46 per cent on $b$ against 0.193 per cent ([The error budget at the particle cut](validation/error_budget.md), [Ratio boxes that restore the error budget](validation/ratio_variants.md)).
In a ratio box the particle mass scales with $\Omega_{\rm m}$, while the box side and the number of particles stay fixed.
All cosmologies share the phases of Planck (seed 7272).
Every box starts from fixed amplitudes (`NGENIC_FIX_MODE_AMPLITUDES`; Angulo & Pontzen 2016), under which the halo counts of a periodic box scatter as Poisson.
The side is a whole number of Mpc/h and $N$ a 7-smooth number.
The softening is $1/40$ of the mean interparticle spacing and PMGRID is $2N$.
The geometries of D30 and their predicted core-hours are frozen from the feasibility study (`prod_dmo_nbody/suite/data/feasibility.json`, written by `tools/import_feasibility.py`); the geometries of D44 are in `prod_dmo_nbody/suite/geometry.py`, and their runs take the cost law of the feasibility study, $10^{-3.59}\,m_p^{-0.092}$ core-hours per particle.

```{include} _generated/suite_geometries.md
```

## Runs with massive neutrinos

The ten ratio geometries are run again at Planck with PKDGRAV3 (Potter et al. 2017) at $\sum m_\nu = 0$, 0.06 and 0.3 eV.
These 30 runs are named `c00_<geometry>_pkd000`, `_pkd006` and `_pkd030`.
We fix the total $\Omega_{\rm m}$ at the value of c00, so the particles carry $\Omega_{\rm cb}=\Omega_{\rm m}-\Omega_\nu$.
They are 0.45% and 2.27% lighter at 0.06 and 0.3 eV.
Every PKDGRAV3 run, the one at 0 eV included, takes its background and linear species from a CLASS table with radiation, so that the ratios between neutrino masses are consistent.
PKDGRAV3 makes its own initial conditions from the seed of the suite, with fixed amplitudes.
A run named `<cosmology>_<geometry>_twin000` is GADGET-4 started from output 0 of the PKDGRAV3 run at 0 eV, so that the two codes share their phases.
The test suites add one twin per box with `--pkdgrav`; the frozen suite holds none ([Stages of a run](stages.md), *PKDGRAV3 runs*).

## Output times

Every run starts at $z=49$ and writes 131 outputs from $z=5$ to $0$.
The outputs are uniform in cosmic time between $z = 5, 4, 3, 2, 1, 0.5$, the Uchuu-UM time ($a = 0.80122$) and $z=0$, at most 100 Myr and at least 50 Myr apart.
The times are computed at Planck and shared by every run, so that a ratio box and its Planck twin are compared at the same scale factor.
GADGET-4's `MaxSizeTimestep` is $0.006$ in $\ln a$ below $z=5$ (0.9 of the smallest output spacing) and $0.025$ above it.

## Stages and order of submission

The runs are grouped in four stages: Planck (the 18 runs at c00), axial, corners and neutrinos.
Within a stage, the cheapest run goes first.
The first run of the suite is therefore `c00_L1334_N0315`, of 529 core-hours.
`prod-dmo-nbody suite show` prints the runs in this order.

```{include} _generated/suite_stages.md
```

The 18 GADGET-4 runs at Planck keep their full Rockstar catalogues.
Every other run keeps its products only.
The products of every run hold the accretion rates of its haloes at every output, from Rockstar's links between consecutive outputs ([Product files](products.md)).
Every run writes HEALPix mass-shell maps of its light-cone.

## Changing the suite

`suite/suite.yaml` is generated by `prod-dmo-nbody suite generate` and committed.
`prod-dmo-nbody suite check` compares the committed file with what the code builds.
Every run records the sha256 of the file it was set up from.
A change to the suite is a change to the code, recorded in `PLAN.md`.
It changes the hash of the code, so the new code is deployed and certified again before a run of the new suite is submitted.

We revised the set of runs on 16 November 2026 (`PLAN.md`, D30).
In the feasibility study the ten geometries first planned miss the tolerance on $b$, and the 17 geometries of D30 meet it with ratio boxes at 20 particles.
We revised it again on 9 December 2026 (D44) for the cut of 200 particles.

## Runs released for production

A run of the frozen suite is submitted once a decision of `PLAN.md` releases it.
On 6 December 2026 these are the reference boxes at Planck, the PKDGRAV3 runs of `L1334_N0315` (D37), and `L1334_N0315` at the 27 cosmologies (D38).
On 9 December 2026 the PKDGRAV3 runs of `L1060_N1008` followed (D43); the other ratio boxes wait for the deployment of the suite of D44 ([Explorations](explorations/index.md)).
[Status of the runs on Kraken](status.md) gives the state of each run.

## Sets outside the frozen suite

Three sets of runs use the stages of this package from their own specification file, given to every command with `--suite`.
They run without a certificate, and they are outside `suite/suite.yaml`.

| Set | Specification | Runs | Purpose |
|---|---|---|---|
| laptop test suite | `prod-dmo-nbody suite tests --path <file>` | c00 in 100 Mpc/h with $16^3$, $32^3$ and $64^3$ particles, shells at $N_{\rm side}=64$ | the tests of tier 2 and [a first run](tutorial.md) |
| cancellation test C8 | `tools/make_c8_suite.py` | pairs of $188^3$ and $752^3$ particles in 480 Mpc/h, from the same modes, nine outputs, full catalogues, no light-cone | whether the deficit of haloes of 20 particles cancels between cosmologies |
| c(M) set | `tools/make_c8_suite.py` at 240 Mpc/h | $752^3$ particles in 240 Mpc/h at the 27 cosmologies, nine outputs from $z=5$ | the concentration–mass relation across the cosmology space |
