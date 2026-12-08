# Accretion rates of the haloes (CHK16)

This page tests the two accretion products of every output, `accretion/<mdef>` and `accretion_dyn/200m` ([Product files](../products.md)), on runs of this package on a laptop that kept their catalogues and merger trees.
`tools/accretion_page.py` writes this page and its figures, and every number quoted is in `docs/validation/accretion.json`.

| Run | Box [Mpc/h] | Particles | Particle mass [Msun/h] | Outputs with haloes | First output with $\Gamma_{\rm dyn}$ |
|---|---|---|---|---|---|
| `c00_L0200_N0256` | 200 | $256^3$ | 4.09e+10 | 131 | 5 ($z = 3.99$) |
| `c00_L0100_N0128` | 100 | $128^3$ | 4.09e+10 | 131 | 5 ($z = 3.99$) |

## Links to the output before

The main progenitor of a halo is the most massive halo of the output before whose descendant, in Rockstar's catalogue, is the halo.
The table gives, for the distinct haloes of `c00_L0200_N0256`, the share with a progenitor and the share of these progenitors that are distinct, per range of particles of $M_{\rm 200m}$.

| $z$ | Particles | Haloes | With a progenitor | Progenitor distinct |
|---|---|---|---|---|
| 0 | 20–50 | 22425 | 99.5% | 99.9% |
| 0 | 50–100 | 8591 | 99.9% | 99.8% |
| 0 | 100–300 | 6710 | 100.0% | 99.6% |
| 0 | 300–1000 | 2377 | 99.9% | 99.9% |
| 0 | ≥ 1000 | 874 | 100.0% | 100.0% |
| 0.5 | 20–50 | 21323 | 99.3% | 99.9% |
| 0.5 | 50–100 | 8137 | 99.9% | 99.8% |
| 0.5 | 100–300 | 5794 | 99.9% | 99.9% |
| 0.5 | 300–1000 | 1720 | 99.9% | 99.8% |
| 0.5 | ≥ 1000 | 474 | 100.0% | 100.0% |
| 1 | 20–50 | 19253 | 99.2% | 99.9% |
| 1 | 50–100 | 7060 | 99.8% | 99.7% |
| 1 | 100–300 | 4495 | 99.8% | 99.8% |
| 1 | 300–1000 | 1048 | 100.0% | 100.0% |
| 1 | ≥ 1000 | 207 | 100.0% | 100.0% |
| 2 | 20–50 | 12241 | 98.6% | 99.9% |
| 2 | 50–100 | 3562 | 99.8% | 100.0% |
| 2 | 100–300 | 1662 | 100.0% | 99.8% |
| 2 | 300–1000 | 220 | 100.0% | 100.0% |
| 2 | ≥ 1000 | 15 | 100.0% | 100.0% |

## Main progenitors against consistent-trees

consistent-trees builds the merger trees of the same catalogues and marks the most massive progenitor of every halo.
The table compares it with the main progenitor of the links, for the distinct haloes of each output; a phantom is a halo that consistent-trees adds where Rockstar lost one.

| Run | $z$ | Particles ($M_{\rm vir}$) | Haloes | Same progenitor | Phantom in the trees | In the trees only | In the links only |
|---|---|---|---|---|---|---|---|
| `c00_L0200_N0256` | 0 | 20–100 | 26649 | 99.96% | 0.10% | 0.06% | 0.00% |
| `c00_L0200_N0256` | 0 | 100–1000 | 7951 | 99.91% | 0.00% | 0.04% | 0.00% |
| `c00_L0200_N0256` | 0 | ≥ 1000 | 703 | 100.00% | 0.00% | 0.00% | 0.00% |
| `c00_L0200_N0256` | 0.5 | 20–100 | 25565 | 99.92% | 0.18% | 0.08% | 0.02% |
| `c00_L0200_N0256` | 0.5 | 100–1000 | 7006 | 99.91% | 0.01% | 0.04% | 0.00% |
| `c00_L0200_N0256` | 0.5 | ≥ 1000 | 424 | 100.00% | 0.00% | 0.00% | 0.00% |
| `c00_L0200_N0256` | 1 | 20–100 | 23665 | 99.86% | 0.32% | 0.11% | 0.02% |
| `c00_L0200_N0256` | 1 | 100–1000 | 5307 | 99.87% | 0.00% | 0.11% | 0.00% |
| `c00_L0200_N0256` | 1 | ≥ 1000 | 195 | 100.00% | 0.00% | 0.00% | 0.00% |
| `c00_L0200_N0256` | 2 | 20–100 | 14923 | 99.93% | 0.74% | 0.23% | 0.06% |
| `c00_L0200_N0256` | 2 | 100–1000 | 1879 | 99.79% | 0.00% | 0.00% | 0.05% |
| `c00_L0200_N0256` | 2 | ≥ 1000 | 15 | 100.00% | 0.00% | 0.00% | 0.00% |
| `c00_L0100_N0128` | 0 | 20–100 | 3425 | 99.97% | 0.09% | 0.06% | 0.00% |
| `c00_L0100_N0128` | 0 | 100–1000 | 970 | 100.00% | 0.00% | 0.21% | 0.00% |
| `c00_L0100_N0128` | 0 | ≥ 1000 | 104 | 100.00% | 0.00% | 0.00% | 0.00% |
| `c00_L0100_N0128` | 0.5 | 20–100 | 3238 | 99.94% | 0.25% | 0.03% | 0.00% |
| `c00_L0100_N0128` | 0.5 | 100–1000 | 873 | 99.89% | 0.00% | 0.00% | 0.00% |
| `c00_L0100_N0128` | 0.5 | ≥ 1000 | 54 | 100.00% | 0.00% | 0.00% | 0.00% |
| `c00_L0100_N0128` | 1 | 20–100 | 2983 | 99.93% | 0.34% | 0.07% | 0.00% |
| `c00_L0100_N0128` | 1 | 100–1000 | 662 | 99.85% | 0.15% | 0.00% | 0.00% |
| `c00_L0100_N0128` | 1 | ≥ 1000 | 20 | 100.00% | 0.00% | 0.00% | 0.00% |
| `c00_L0100_N0128` | 2 | 20–100 | 1894 | 99.95% | 0.53% | 0.26% | 0.00% |
| `c00_L0100_N0128` | 2 | 100–1000 | 229 | 100.00% | 0.00% | 0.00% | 0.00% |
| `c00_L0100_N0128` | 2 | ≥ 1000 | 1 | 100.00% | 0.00% | 0.00% | 0.00% |

## The rate over one crossing time

![gamma_dyn](accretion/gamma_dyn.png)

Median of $\Gamma_{\rm dyn} = \Delta\ln M_{\rm 200m}/\Delta\ln a$ over one crossing time, per bin of 0.1 dex with at least 60 haloes, with the error $1.25\,\sigma/\sqrt{N}$ of a median.
The line is the model of Bera & Diemer (2026) in Colossus (`bera26`) at the cosmology of the run, evaluated at the mean mass of each bin.
Filled circles are the product, with every distinct progenitor; open squares keep the haloes whose progenitor has at least 50 particles, the cut of Bera & Diemer.
The dotted line marks 100 particles.

| Run | Particles | Bins | Median / model − 1, every progenitor | rms | Median / model − 1, progenitor above 50 particles |
|---|---|---|---|---|---|
| `c00_L0200_N0256` | 50–100 | 12 | -0.9 ± 0.7% | 2.6% | -62.3% |
| `c00_L0200_N0256` | 100–300 | 20 | -2.0 ± 0.7% | 4.0% | -14.6% |
| `c00_L0200_N0256` | ≥ 300 | 25 | -2.6 ± 1.1% | 5.2% | -2.8% |
| `c00_L0100_N0128` | 50–100 | 12 | +0.6 ± 1.8% | 4.2% | -47.1% |
| `c00_L0100_N0128` | 100–300 | 16 | +0.5 ± 2.2% | 6.6% | -10.0% |
| `c00_L0100_N0128` | ≥ 300 | 3 | -2.5 ± 5.9% | 5.3% | -3.8% |

The means are weighted by the errors of the medians, over the bins of $z = 0, 0.5, 1, 2$.
At $z = 0$, 17008 distinct haloes of `c00_L0200_N0256` above 50 particles have a distinct progenitor one crossing time before (output 78, 0.999 crossing times), 860 have a main branch that ends before, and 26 have a subhalo as progenitor.

## The rate over one output interval

![interval](accretion/interval.png)

$\Gamma = \Delta\ln M_{\rm vir}/\Delta\ln a$ between consecutive outputs, per bin of 0.1 dex, averaged over the 10 outputs up to the redshift shown; bins with at least 500 haloes summed over these outputs.
Filled circles are the product, in bins of the midpoint mass, with the error of the mean.
Open triangles are the same haloes in bins of the mass at the output and of the mass before.
Squares are consistent-trees: the mean of `Acc_Rate_Inst` over the mean $M_{\rm vir}$ of the distinct haloes of its hlists, in bins of its mass.
The dotted line marks 100 particles, and the mass axis starts at 20.

| Run | $z$ | Particles | $\Gamma$, midpoint mass | $\Gamma$, mass at the output | $\Gamma$, mass before | $\Gamma$, consistent-trees |
|---|---|---|---|---|---|---|
| `c00_L0200_N0256` | 0 | 50–100 | 0.55 | 0.81 | 0.30 | 0.71 |
| `c00_L0200_N0256` | 0 | 100–300 | 0.62 | 0.76 | 0.50 | 0.75 |
| `c00_L0200_N0256` | 0 | 300–1000 | 0.69 | 0.75 | 0.64 | 0.72 |
| `c00_L0200_N0256` | 0 | ≥ 1000 | 0.91 | 0.94 | 0.88 | 0.90 |
| `c00_L0200_N0256` | 0.5 | 50–100 | 1.15 | 1.55 | 0.79 | 1.32 |
| `c00_L0200_N0256` | 0.5 | 100–300 | 1.24 | 1.45 | 1.06 | 1.35 |
| `c00_L0200_N0256` | 0.5 | 300–1000 | 1.51 | 1.58 | 1.40 | 1.53 |
| `c00_L0200_N0256` | 0.5 | ≥ 1000 | 1.75 | 1.86 | 1.70 | 1.80 |
| `c00_L0200_N0256` | 1 | 50–100 | 1.71 | 2.20 | 1.26 | 1.91 |
| `c00_L0200_N0256` | 1 | 100–300 | 1.90 | 2.19 | 1.62 | 2.03 |
| `c00_L0200_N0256` | 1 | 300–1000 | 2.25 | 2.42 | 2.12 | 2.30 |
| `c00_L0200_N0256` | 1 | ≥ 1000 | 2.37 | 2.53 | 2.26 | 2.44 |
| `c00_L0200_N0256` | 2 | 50–100 | 2.92 | 3.45 | 2.44 | 3.06 |
| `c00_L0200_N0256` | 2 | 100–300 | 3.13 | 3.53 | 2.79 | 3.22 |
| `c00_L0200_N0256` | 2 | 300–1000 | 3.30 | 3.61 | 3.11 | 3.36 |
| `c00_L0100_N0128` | 0 | 50–100 | 0.60 | 0.87 | 0.36 | 0.65 |
| `c00_L0100_N0128` | 0 | 100–300 | 0.72 | 0.84 | 0.64 | 0.82 |
| `c00_L0100_N0128` | 0 | 300–1000 | 0.61 | 0.67 | 0.55 | 0.64 |
| `c00_L0100_N0128` | 0 | ≥ 1000 | 0.77 | 0.79 | 0.75 | 0.77 |
| `c00_L0100_N0128` | 0.5 | 50–100 | 1.10 | 1.47 | 0.70 | 1.30 |
| `c00_L0100_N0128` | 0.5 | 100–300 | 1.22 | 1.45 | 1.05 | 1.37 |
| `c00_L0100_N0128` | 0.5 | 300–1000 | 1.48 | 1.53 | 1.49 | 1.47 |
| `c00_L0100_N0128` | 1 | 50–100 | 1.84 | 2.28 | 1.34 | 1.96 |
| `c00_L0100_N0128` | 1 | 100–300 | 1.96 | 2.30 | 1.67 | 2.13 |
| `c00_L0100_N0128` | 1 | 300–1000 | 2.08 | 2.27 | 2.04 | 2.12 |
| `c00_L0100_N0128` | 2 | 50–100 | 3.02 | 3.50 | 2.54 | 3.08 |
| `c00_L0100_N0128` | 2 | 100–300 | 2.74 | 3.31 | 2.44 | 2.98 |

## Scatter

The scatter of $\Gamma$ over one output interval is that of the masses; over one crossing time it is that of the accretion.

| Run | $z$ | Particles ($M_{\rm 200m}$) | Scatter of $\Gamma$, one interval | Scatter of $\Gamma_{\rm dyn}$ |
|---|---|---|---|---|
| `c00_L0200_N0256` | 0 | 50–100 | 6.23 | 0.77 |
| `c00_L0200_N0256` | 0 | 100–300 | 4.25 | 0.81 |
| `c00_L0200_N0256` | 0 | 300–1000 | 2.98 | 0.86 |
| `c00_L0200_N0256` | 0 | ≥ 1000 | 2.81 | 0.93 |
| `c00_L0200_N0256` | 1 | 50–100 | 5.37 | 1.61 |
| `c00_L0200_N0256` | 1 | 100–300 | 4.53 | 1.62 |
| `c00_L0200_N0256` | 1 | 300–1000 | 3.36 | 1.83 |
| `c00_L0200_N0256` | 1 | ≥ 1000 | 2.84 | 1.60 |
| `c00_L0100_N0128` | 0 | 50–100 | 6.96 | 0.78 |
| `c00_L0100_N0128` | 0 | 100–300 | 3.93 | 0.86 |
| `c00_L0100_N0128` | 0 | 300–1000 | 3.31 | 0.80 |
| `c00_L0100_N0128` | 0 | ≥ 1000 | 1.63 | 1.06 |
| `c00_L0100_N0128` | 1 | 50–100 | 4.44 | 1.62 |
| `c00_L0100_N0128` | 1 | 100–300 | 4.60 | 1.62 |
| `c00_L0100_N0128` | 1 | 300–1000 | 3.52 | 1.73 |
| `c00_L0100_N0128` | 1 | ≥ 1000 | 1.78 | 1.47 |

## The groups written by the nbody stage

| Run | Outputs equal to the catalogues' | Outputs that differ | Histories started again | Time per output [s], median (max) | Share of the analysis | State per halo [bytes] | Largest share of a product file |
|---|---|---|---|---|---|---|---|
| `c00_L0100_N0128` | 131 | 0 | 0 | 0.03 (0.04) | 0.13% | 305 | 4.40% |

Code of the product files: prod_dmo_nbody 0.1.0 (181c7f52b5b467c50355f369b0f86a9d2ec8b8ca-dirty).

The product files of `c00_L0200_N0256` predate the accretion groups: its numbers come from its kept catalogues, read in 31 s for 131 outputs.

## Result

The accretion groups that the nbody stage wrote for `c00_L0100_N0128` equal those of its kept catalogues at 131 of 131 outputs, and no history started again.
The main progenitors are those of consistent-trees for 99.79% of the distinct haloes or more, in every range of particles and at every redshift shown.
In `c00_L0200_N0256` the median of $\Gamma_{\rm dyn}$ departs from the model of Bera & Diemer (2026) by -0.9 ± 0.7% at 50–100 particles, -2.0 ± 0.7% at 100–300 particles, -2.6 ± 1.1% above 300.
In `c00_L0100_N0128` the median of $\Gamma_{\rm dyn}$ departs from the model of Bera & Diemer (2026) by +0.6 ± 1.8% at 50–100 particles, +0.5 ± 2.2% at 100–300 particles, -2.5 ± 5.9% above 300.
The cut of 50 particles on the progenitor lowers the median below 300 particles, so the percentiles of the product keep every distinct progenitor.
Over one output interval the mean growth depends on the binning below 300 particles, and the product stores the three binnings.
These runs are at c00, in boxes of 100 and 200 Mpc/h, and hold at most 17.5 MB of state: the other cosmologies and the memory of the state in the largest boxes are not tested here.
