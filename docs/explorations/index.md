# Explorations

Before the production runs, we made three sets of explorations.
We tested this package on small boxes on a laptop.
We tested the ratio scheme of the suite on pairs of boxes on Kraken.
We ran the cheapest geometry of the suite at the 27 cosmologies.
This page lists the sixteen pages that report them, each with its question, its runs and its result.
A script of `tools/` writes each page with its figures and a JSON that holds every number the page quotes ([Scripts](../tools.md)).
The pages marked *live* are written again as runs finish, and the numbers below are those of 6 December 2026.

## Does the pipeline produce every product?

| Page | Runs | Result |
|---|---|---|
| [c00_L0200_N0256](../validation/c00_L0200_N0256.md) | c00, 200 Mpc/h, $256^3$ particles, 132 outputs, on a laptop | every product is written and shown; the measured error of ${\rm d}n/{\rm d}M$ is 1.01 times the formula the suite was sized with (median of five windows); $b_0$ is unmeasured, since the box holds two shells below 0.08 h/Mpc |
| [c00_L0369_N0256](../validation/c00_L0369_N0256.md) | c00, 369 Mpc/h, $256^3$ particles, on a laptop, with the two other laptop boxes | the same products in the side of a ratio box of the suite; $b_0$ is measured, with an error 3.50 times the formula (median of four windows) |

## Do the accretion rates follow the haloes?

Every output keeps the growth of its haloes since the output before and their accretion rate over one crossing time, $\Gamma_{\rm dyn}$ (D40 of `PLAN.md`).

| Page | Runs | Result |
|---|---|---|
| [Accretion rates of the haloes](../validation/accretion.md) (CHK16) | c00 on a laptop: 200 Mpc/h with $256^3$ particles, from its kept catalogues, and 100 Mpc/h with $128^3$ particles through every stage | the groups of the nbody stage equal those of the kept catalogues at 131 of 131 outputs; the main progenitors are those of consistent-trees for 99.79% of the distinct haloes or more; the median $\Gamma_{\rm dyn}$ departs from the model of Bera & Diemer (2026) by −0.9 ± 0.7% at 50–100 particles and −2.6 ± 1.1% above 300 in the larger box |

## Does the deficit of small haloes cancel between cosmologies?

The ratio boxes resolve the lower edge of a mass window with 20 particles, where the mass function is about 20% low.
They rely on that deficit being the same at every cosmology: $D_c = 1$ within 1% (R1 of `PLAN.md`).

| Page | Runs | Result |
|---|---|---|
| [C8 on the laptop](../validation/c8_L0120.md) | 120 Mpc/h, $32^3$ and $128^3$ particles, c00, c02 and c10 | the coarse and fine boxes share their modes and the cosmologies their phases; $D_c$ is consistent with 1, with errors of 11–19% at $z=0$, too large to test 1% |
| [C8 at 480 Mpc/h](../validation/c8_L0480.md) | 480 Mpc/h, $188^3$ and $752^3$ particles, c00, c02 and c10, on Kraken | at 20–50 particles and $z\le0.5$, $D_c = 0.9870 \pm 0.0070$ for c02 and $1.0214 \pm 0.0061$ for c10: the deficit departs from cancellation by more than 1% at 20 particles, and a particle cut per cosmology is designed |
| [The blind test](../validation/c8_blind.md) (CHK11) | the same pair at c01, against a prediction frozen on 30 November 2026 | fails: $D_c = 1.134 \pm 0.008$ measured against $0.988$ predicted at 20–50 particles; the linear model in $\ln\sigma_8$ and $\Omega_{\rm m}$ fails on five cosmologies ($\chi^2 = 227.3$ for two degrees of freedom) |
| [The particle cut of the ratio boxes](../validation/r1_cut.md) (R1, D41) | the C8 pairs at eight cosmologies, and two pairs of boxes of different volume, from their product files | every cosmology agrees within the tolerance plus 2σ from 100 particles (c15 and c21 fail at 50–100), but no window resolves the tolerance; the cut is set at 200 particles |
| [The error budget of the suite at the particle cut](../validation/error_budget.md) (R1, D41) | the formulas of the feasibility study on the 17 frozen geometries, the ratio boxes cut at 20, 100 and 200 particles | at 20 particles the feasibility numbers are recovered; at 200 the suite misses the lower edge of the tolerance on b (0.38 against 0.193 per cent) and on the clusters' dn/dM (1.61 against 0.615), and no ratio box serves 10^10.5–10^10.95; every resolved window stays within the upper edge |
| [Ratio boxes that restore the error budget](../validation/ratio_variants.md) (R1, D41) | the budget at 200 particles with the cluster boxes at more particles and the galaxy boxes at lighter particles, and their cost | the cluster boxes at 10^(1/3) times their N meet the clusters' tolerance for 1.12e6 core-h; lighter galaxy boxes at the same N resolve every window and meet dn/dM for 3.88e6 core-h with the clusters, but b needs the full volume, 1.37e8 core-h |

The particle cut is therefore open, and the ratio boxes other than `L1334_N0315` wait for it.

## Does the production software hold on Kraken?

| Page | Runs | Result |
|---|---|---|
| [Kraken runs at L1334_N0315](../validation/kraken_L1334.md) | the pilot `c00_L1334_N0315`, its three PKDGRAV3 runs and one C8 corner, read on 27 November 2026 | the PKDGRAV3 runs at 0 and 0.06 eV finish with every gate passed; the pilot and the corner stop on reads of restart files from /bettik |
| [L1334_N0315 at the 27 cosmologies](../validation/d38_L1334.md) (D38, *live*) | the cheapest ratio geometry at every cosmology, GADGET-4, one node each | 27 of 27 runs done; the analysis alone takes 755–1 312 core-h per run, 1.4 to 2.5 times the prediction for the whole run; five outputs are accepted gaps |

From these runs come the waits on storage faults, the stop before a lost output, the storage on /hoyt and the halving of the analysis ranks ([Recovery of a run](../recovery.md)).

## Where do the node-hours go?

| Page | Runs | Result |
|---|---|---|
| [Timing of the pipeline](../validation/timing.md) (R28) | the 83 runs fetched from Kraken on 14 December 2026, and the changes of R28 against the code they replace | in `c00_L1334_N0315` the N-body takes 16% of the node-hours, Rockstar 26%, the products 13% and the rest of each output 41%; in `c00_L2713_N1875` (48 outputs) GADGET-4 takes 57% and the products 30%; PKDGRAV3 spends 98.5% of its time at $1008^3$ writing snapshots; the changes of R28 leave the products identical and cut σ(M), the catalogue reader, `ultimate_hosts` and PKDGRAV3's writes by 79, 4.1, 6.5 and 40 times |
| [Timing on the laptop](../validation/timing_laptop.md) (R28) | c00, 256 Mpc/h, $128^3$ particles, 14 outputs, GADGET-4 and PKDGRAV3 with and without the patch of its HDF5 writer | every output split into its steps and the analysis into its phases; the launch of the 16 analysis ranks takes 7.2 s of the 17.9 s of the products of an output |

## Which statistics are universal in peak height?

For a statistic that depends on cosmology through $\nu = \delta_c/\sigma(M, z)$ alone, $\sigma(M)$ carries the whole dependence on cosmology.

| Page | Runs | Result |
|---|---|---|
| [Universality of the halo bias](../validation/universality.md) (CHK12, *live*) | every run fetched, each against c00 of the same box and output | at $752^3$ particles, $b$ at fixed $\nu$ departs from c00 by −0.6 to +0.5%, against −52.2 to +182.4% at fixed mass; $\beta^{\rm NL}$ varies with cosmology |
| [Universality of the halo statistics](../validation/universality_stats.md) (CHK13, *live*) | the same, for every product tabulated against mass | universal in $\nu$: $b$, $P_{\rm hm}/P_{\rm mm}$ at $k\le0.1$ h/Mpc, the converged scatter of $\ln c$, spin and shape; varying with cosmology: $c$, $f(\nu)$ at 5–10%, $b_2$ and $b_{s^2}$ by a few hundredths at 240 Mpc/h down to $z=0$, $P_{\rm hm}/P_{\rm mm}$ above 0.3 h/Mpc, the subhaloes, $\beta^{\rm NL}$ |
| [Cosmologies of the suite](../validation/campaign.md) (CHK15, *live*) | the offsets of CHK13 regressed on the parameters and on two variables of linear theory | a model fitted on six runs predicts the four runs in $\Omega_{\rm b}$ and $n_{\rm s}$ to 0.35% on $c$ and 0.22% on $f(\nu)$ (c(M) set to $z=0$); applied as D39 of `PLAN.md` on 7 December 2026; the eight corners left out are predicted to 1.87% on $c$ (largest 3.42%, c15) and 1.51% on $f(\nu)$ |

## Explorations in progress

The c(M) set, $752^3$ particles in 240 Mpc/h at the 27 cosmologies (CHK14), runs on Kraken: on 9 December 2026, 24 of its 27 runs had reached $z=0$, c00 among them, and c20, c21 and c22 were still running.
[Universality of the halo statistics](../validation/universality_stats.md) and [Cosmologies of the suite](../validation/campaign.md) read every output fetched; its own page is written when the last three reach $z=0$.
[Status of the runs on Kraken](../status.md) gives the state of every run.
