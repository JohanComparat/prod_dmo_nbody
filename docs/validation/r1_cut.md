# The particle cut of the ratio boxes (R1)

This page measures, from runs already made, how many particles a halo of a ratio box needs for the ratio of its mass function to that of c00 to equal the ratio at higher resolution.
It is the test of D41 in `PLAN.md`: the cut is the lowest window of coarse particles in which every cosmology agrees within the tolerance on dn/dM over √2, and the errors resolve that tolerance.
`tools/r1_cut_page.py` writes it, and every number quoted is in `docs/validation/r1_cut.json`.

## Method

For two geometries run at the same cosmologies we take, at the same mass M_200m and output, D = (n_c / n_c00) in the coarse geometry over (n_c / n_c00) in the fine one, from the counts of distinct haloes in the product files (bins of 0.1 dex).
The windows count the particles of the coarse geometry at the bin centre, with the particle mass of each cosmology.
Each ratio keeps the phases of its geometry, which cancels part of the sample variance; we scale the Poisson error of D by the ratio of the jackknife error (64 cells) to the Poisson error measured on the C8 pairs at 480 Mpc/h (c02 and c10 against c00, z ≤ 1): 20-50 particles 0.52, 50-100 particles 0.46, 100-200 particles 0.42, 200-400 particles 0.35, 400-1000 particles 0.31.
D is the inverse-variance mean over the outputs at z ≤ 1, whose error ignores the correlation of the outputs and is a lower bound.
Below 50 particles the quantisation of the halo mass in particles differs between cosmologies, which the C8 page removes and this page does not.

## Pairs of geometries

### L0480_N0188 against L0480_N0752

Cosmologies: c01, c02, c06, c07, c10, c15, c21, c26.

| cosmology | window (particles) | M_200m (Msun/h) | N coarse | D − 1 (%) | error (%) | tolerance (%) | within |
|---|---|---|---|---|---|---|---|
| c01 | 20–50 | 3.16e+13 | 18655 | +3.9 | 0.6 | 0.43 | no |
| c01 | 50–100 | 7.08e+13 | 4722 | -2.5 | 1.0 | 0.43 | yes |
| c01 | 100–200 | 1.41e+14 | 1412 | +0.3 | 1.8 | 0.43 | yes |
| c01 | 200–400 | 2.82e+14 | 357 | -1.4 | 2.8 | 0.43 | yes |
| c02 | 20–50 | 6.31e+13 | 39329 | -1.2 | 0.6 | 0.43 | yes |
| c02 | 50–100 | 1.41e+14 | 11342 | +0.5 | 1.1 | 0.43 | yes |
| c02 | 100–200 | 2.82e+14 | 4402 | -1.5 | 1.7 | 0.43 | yes |
| c02 | 200–400 | 5.62e+14 | 1343 | +3.1 | 3.0 | 0.43 | yes |
| c02 | 400–1000 | 1.26e+15 | 342 | +1.8 | 5.8 | 0.43 | yes |
| c06 | 20–50 | 5.01e+13 | 36580 | +3.9 | 0.6 | 0.43 | no |
| c06 | 50–100 | 1.12e+14 | 11306 | +1.1 | 1.0 | 0.43 | yes |
| c06 | 100–200 | 2.24e+14 | 4507 | +1.1 | 1.5 | 0.43 | yes |
| c06 | 200–400 | 4.47e+14 | 1385 | -1.5 | 2.3 | 0.43 | yes |
| c06 | 400–1000 | 1.00e+15 | 393 | +7.6 | 4.6 | 0.43 | yes |
| c07 | 20–50 | 5.01e+13 | 24061 | -0.0 | 0.6 | 0.43 | yes |
| c07 | 50–100 | 1.12e+14 | 6476 | -1.9 | 1.1 | 0.43 | yes |
| c07 | 100–200 | 2.24e+14 | 2209 | -0.5 | 1.7 | 0.43 | yes |
| c07 | 200–400 | 4.47e+14 | 603 | +2.1 | 2.9 | 0.43 | yes |
| c07 | 400–1000 | 1.00e+15 | 133 | -2.6 | 5.1 | 0.43 | yes |
| c10 | 20–50 | 5.01e+13 | 30614 | +2.0 | 0.6 | 0.43 | no |
| c10 | 50–100 | 1.12e+14 | 8992 | +0.1 | 1.0 | 0.43 | yes |
| c10 | 100–200 | 2.24e+14 | 3296 | -1.4 | 1.5 | 0.43 | yes |
| c10 | 200–400 | 4.47e+14 | 970 | -0.0 | 2.5 | 0.43 | yes |
| c10 | 400–1000 | 1.00e+15 | 270 | +6.9 | 4.8 | 0.43 | yes |
| c15 | 20–50 | 3.16e+13 | 3714 | -9.0 | 1.1 | 0.43 | no |
| c15 | 50–100 | 7.08e+13 | 605 | -11.9 | 2.3 | 0.43 | no |
| c15 | 100–200 | 1.41e+14 | 133 | -5.2 | 4.8 | 0.43 | yes |
| c21 | 20–50 | 6.31e+13 | 50404 | +1.3 | 0.6 | 0.43 | yes |
| c21 | 50–100 | 1.41e+14 | 17170 | +3.2 | 1.1 | 0.43 | no |
| c21 | 100–200 | 2.82e+14 | 8026 | -1.3 | 1.6 | 0.43 | yes |
| c21 | 200–400 | 5.62e+14 | 3181 | +3.6 | 2.8 | 0.43 | yes |
| c21 | 400–1000 | 1.26e+15 | 1049 | -1.8 | 5.3 | 0.43 | yes |
| c26 | 20–50 | 6.31e+13 | 51073 | +1.9 | 0.6 | 0.43 | no |
| c26 | 50–100 | 1.41e+14 | 16549 | +1.9 | 1.1 | 0.43 | yes |
| c26 | 100–200 | 2.82e+14 | 7465 | -0.9 | 1.6 | 0.43 | yes |
| c26 | 200–400 | 5.62e+14 | 2774 | +3.4 | 2.8 | 0.43 | yes |
| c26 | 400–1000 | 1.26e+15 | 868 | -0.2 | 5.4 | 0.43 | yes |

### L0480_N0752 against L0240_N0752

Cosmologies: c01, c02, c04, c06, c07, c10, c15, c21, c26.

| cosmology | window (particles) | M_200m (Msun/h) | N coarse | D − 1 (%) | error (%) | tolerance (%) | within |
|---|---|---|---|---|---|---|---|
| c01 | 20–50 | 5.01e+11 | 1882397 | +10.9 | 0.2 | 0.11 | no |
| c01 | 50–100 | 1.12e+12 | 717528 | +0.2 | 0.2 | 0.11 | yes |
| c01 | 100–200 | 2.24e+12 | 368071 | +2.6 | 0.3 | 0.11 | no |
| c01 | 200–400 | 4.47e+12 | 182336 | -2.6 | 0.3 | 0.11 | no |
| c01 | 400–1000 | 1.00e+13 | 100977 | -0.4 | 0.4 | 0.43 | yes |
| c02 | 20–50 | 1.00e+12 | 2027788 | +2.9 | 0.2 | 0.11 | no |
| c02 | 50–100 | 2.24e+12 | 767430 | +1.4 | 0.2 | 0.11 | no |
| c02 | 100–200 | 4.47e+12 | 421040 | -1.0 | 0.3 | 0.11 | no |
| c02 | 200–400 | 8.91e+12 | 228226 | +2.6 | 0.4 | 0.11 | no |
| c02 | 400–1000 | 2.00e+13 | 143810 | +0.2 | 0.4 | 0.43 | yes |
| c04 | 20–50 | 6.31e+11 | 2217608 | -0.5 | 0.1 | 0.11 | no |
| c04 | 50–100 | 1.41e+12 | 823721 | -0.4 | 0.2 | 0.11 | yes |
| c04 | 100–200 | 2.82e+12 | 436489 | +0.4 | 0.3 | 0.11 | yes |
| c04 | 200–400 | 6.31e+12 | 271978 | -0.6 | 0.3 | 0.11 | yes |
| c04 | 400–1000 | 1.41e+13 | 86062 | -0.5 | 0.4 | 0.43 | yes |
| c06 | 20–50 | 6.31e+11 | 2323045 | +1.6 | 0.1 | 0.11 | no |
| c06 | 50–100 | 1.41e+12 | 888888 | +0.6 | 0.2 | 0.11 | no |
| c06 | 100–200 | 2.82e+12 | 489677 | -0.2 | 0.3 | 0.11 | yes |
| c06 | 200–400 | 6.31e+12 | 325105 | +1.0 | 0.3 | 0.11 | no |
| c06 | 400–1000 | 1.41e+13 | 113874 | +1.0 | 0.4 | 0.43 | yes |
| c07 | 20–50 | 6.31e+11 | 2136844 | -0.7 | 0.1 | 0.11 | no |
| c07 | 50–100 | 1.41e+12 | 802812 | -0.4 | 0.2 | 0.11 | yes |
| c07 | 100–200 | 2.82e+12 | 430400 | +0.2 | 0.3 | 0.11 | yes |
| c07 | 200–400 | 6.31e+12 | 272532 | -0.6 | 0.3 | 0.11 | yes |
| c07 | 400–1000 | 1.41e+13 | 88623 | +0.1 | 0.4 | 0.43 | yes |
| c10 | 20–50 | 6.31e+11 | 2260410 | +0.7 | 0.1 | 0.11 | no |
| c10 | 50–100 | 1.41e+12 | 855129 | -0.1 | 0.2 | 0.11 | yes |
| c10 | 100–200 | 2.82e+12 | 465379 | +0.5 | 0.3 | 0.11 | yes |
| c10 | 200–400 | 6.31e+12 | 302311 | +0.5 | 0.3 | 0.11 | yes |
| c10 | 400–1000 | 1.41e+13 | 102049 | +0.4 | 0.4 | 0.43 | yes |
| c15 | 20–50 | 5.01e+11 | 1134996 | +6.5 | 0.2 | 0.11 | no |
| c15 | 50–100 | 1.12e+12 | 394274 | -1.7 | 0.2 | 0.11 | no |
| c15 | 100–200 | 2.24e+12 | 178949 | -0.1 | 0.3 | 0.11 | yes |
| c15 | 200–400 | 4.47e+12 | 76520 | -3.8 | 0.4 | 0.11 | no |
| c15 | 400–1000 | 1.00e+13 | 34453 | -2.7 | 0.5 | 0.43 | no |
| c26 | 20–50 | 1.00e+12 | 2007470 | +5.1 | 0.2 | 0.11 | no |
| c26 | 50–100 | 2.24e+12 | 767940 | +2.1 | 0.2 | 0.11 | no |
| c26 | 100–200 | 4.47e+12 | 429964 | -1.9 | 0.3 | 0.11 | no |
| c26 | 200–400 | 8.91e+12 | 241019 | +3.0 | 0.4 | 0.11 | no |
| c26 | 400–1000 | 2.00e+13 | 161641 | +1.5 | 0.4 | 0.43 | no |

### L1334_N0315 against L0480_N0752

Cosmologies: c01, c02, c04, c06, c07, c10, c15, c21, c26.

| cosmology | window (particles) | M_200m (Msun/h) | N coarse | D − 1 (%) | error (%) | tolerance (%) | within |
|---|---|---|---|---|---|---|---|
| c01 | 20–50 | 1.58e+14 | 30682 | +12.8 | 1.6 | 0.43 | no |
| c01 | 50–100 | 3.55e+14 | 3853 | -13.4 | 3.1 | 0.43 | no |
| c02 | 20–50 | 2.51e+14 | 143802 | +5.9 | 1.2 | 0.43 | no |
| c02 | 50–100 | 5.62e+14 | 26797 | -1.8 | 2.7 | 0.43 | yes |
| c02 | 100–200 | 1.12e+15 | 6245 | +7.5 | 6.3 | 0.43 | yes |
| c04 | 20–50 | 2.00e+14 | 56312 | -0.7 | 1.2 | 0.43 | yes |
| c04 | 50–100 | 4.47e+14 | 8684 | -5.0 | 2.8 | 0.43 | yes |
| c06 | 20–50 | 2.00e+14 | 137021 | +4.9 | 1.1 | 0.43 | no |
| c06 | 50–100 | 4.47e+14 | 28561 | -0.4 | 2.2 | 0.43 | yes |
| c06 | 100–200 | 8.91e+14 | 7278 | +21.2 | 5.2 | 0.43 | no |
| c07 | 20–50 | 2.00e+14 | 68501 | -1.1 | 1.2 | 0.43 | yes |
| c07 | 50–100 | 4.47e+14 | 11789 | -2.1 | 2.6 | 0.43 | yes |
| c07 | 100–200 | 8.91e+14 | 2346 | +1.1 | 5.2 | 0.43 | yes |
| c10 | 20–50 | 2.00e+14 | 102239 | +2.0 | 1.1 | 0.43 | yes |
| c10 | 50–100 | 4.47e+14 | 20241 | +3.0 | 2.5 | 0.43 | yes |
| c10 | 100–200 | 8.91e+14 | 4666 | +9.8 | 5.0 | 0.43 | yes |
| c15 | 20–50 | 1.58e+14 | 2193 | -12.6 | 3.8 | 0.43 | no |
| c21 | 20–50 | 2.51e+14 | 256518 | +9.8 | 1.2 | 0.43 | no |
| c21 | 50–100 | 5.62e+14 | 63512 | -2.6 | 2.5 | 0.43 | yes |
| c21 | 100–200 | 1.12e+15 | 20505 | +23.0 | 6.7 | 0.43 | no |
| c21 | 200–400 | 2.24e+15 | 4839 | -13.8 | 13.2 | 0.43 | yes |
| c26 | 20–50 | 2.51e+14 | 240819 | +9.1 | 1.2 | 0.43 | no |
| c26 | 50–100 | 5.62e+14 | 55741 | -2.2 | 2.5 | 0.43 | yes |
| c26 | 100–200 | 1.12e+15 | 16750 | +21.1 | 6.6 | 0.43 | no |
| c26 | 200–400 | 2.24e+15 | 3454 | -8.4 | 14.3 | 0.43 | yes |

## Resolution: the same box at two resolutions

Only the pairs of one box at two resolutions isolate the particle number: the fine run has the same phases and the same volume, and the jackknife of C8 calibrates the error.
Over their cosmologies with at least 100 haloes in each geometry, at z ≤ 1:

| window (particles) | cases | within the tolerance plus 2σ | error below the tolerance | largest abs(D − 1) (%) | median error (%) | median tolerance (%) | outside |
|---|---|---|---|---|---|---|---|
| 20–50 | 8 | 3 | 0 | 9.0 | 0.6 | 0.43 | c01, c06, c10, c15, c26 |
| 50–100 | 8 | 6 | 0 | 11.9 | 1.1 | 0.43 | c15, c21 |
| 100–200 | 8 | 8 | 0 | 5.2 | 1.7 | 0.43 | – |
| 200–400 | 7 | 7 | 0 | 3.6 | 2.8 | 0.43 | – |
| 400–1000 | 6 | 6 | 0 | 7.6 | 5.2 | 0.43 | – |

## Two boxes of different volume

A pair of two boxes also compares their volumes and phases; at the highest window, where the particle number no longer matters, D departs from 1 by:

| pair | window (particles) | cosmologies | rms of D − 1 (%) | median error (%) |
|---|---|---|---|---|
| L0480_N0752 against L0240_N0752 | 400–1000 | 8 | 1.2 | 0.4 |
| L1334_N0315 against L0480_N0752 | 200–400 | 2 | 11.4 | 13.8 |

This floor is 2.8 times its error for L0480_N0752 against L0240_N0752 (8 cosmologies), 0.8 times its error for L1334_N0315 against L0480_N0752 (2 cosmologies); the result therefore rests on the pairs of one box.

## Result

Every cosmology of the pairs of one box agrees within the tolerance plus 2σ from 100 particles.
In no window do the errors resolve the tolerance, so these runs bound the cut without fixing it at the tolerance.
D41 then sets the cut at 200 particles, where the mass shift measured in the feasibility study is Δ ln M = 0.009 ± 0.009.
