# Ratio boxes that restore the error budget at 200 particles

This page gives changes of the ratio boxes that bring the error budget of the suite back within the tolerance at the particle cut of D41 (200 particles), and what they cost.
It follows [the error budget at the particle cut](error_budget.md), where the frozen boxes miss the tolerance on b and on the clusters' dn/dM and leave 10^10.5–10^10.95 Msun/h without a ratio box.
`tools/ratio_variants_page.py` writes it, and every number quoted is in `docs/validation/ratio_variants.json`.

## Method

The errors are those of the budget page, with the reference boxes unchanged and the ratio boxes cut at 200 particles for b and dn/dM.
A cluster box keeps its side and takes 10^(1/3) times its particles per dimension, so that its first window again holds 200 particles at its lower edge, as it held 20.
A galaxy box (L0369 to L0842) takes particles ten times lighter at a fraction v of its volume: v = 0.1 keeps its N in a side 2.15 times smaller, v = 1 keeps its side with 2.15 times its N.
The cost of a GADGET-4 run is the Kraken law of the feasibility study, 10^-3.59 m_p^-0.092 core-h per particle, which gives the frozen predictions of the ratio runs to 1 per cent; the PKDGRAV3 runs of a geometry scale their core-h by the same law and their H100-h by N^3.
The analysis took 1.4–2.5 times the predicted cost of a whole run on the D38 set (R19), so these costs are floors, like the 4.46e+07 core-h of the frozen suite.

## Variants

| variant | extra core-h | extra H100-h | b, galaxy hosts (%) | dn/dM, galaxy hosts (%) | dn/dM, clusters (%) | c (%) | windows above the lower edge | windows unresolved |
|---|---|---|---|---|---|---|---|---|
| frozen | 0 | 0 | 0.38 | 0.10 | 1.61 | 0.59 | 42 | 20 |
| clusters: N times 10^(1/3) | 1.12e+06 | 50.1 | 0.38 | 0.10 | 0.53 | 0.59 | 34 | 20 |
| clusters, and the galaxy boxes resized to v = 0.1 | 3.88e+06 | 50.1 | 0.46 | 0.15 | 0.53 | 0.69 | 51 | 0 |
| clusters, and the galaxy boxes resized to v = 0.2 | 1.94e+07 | 3.43e+03 | 0.33 | 0.13 | 0.53 | 0.67 | 40 | 0 |
| clusters, and the galaxy boxes resized to v = 0.3 | 3.46e+07 | 6.77e+03 | 0.28 | 0.12 | 0.53 | 0.66 | 28 | 0 |
| clusters, and the galaxy boxes resized to v = 0.5 | 6.23e+07 | 1.29e+04 | 0.23 | 0.12 | 0.53 | 0.63 | 10 | 0 |
| clusters, and the galaxy boxes resized to v = 1 | 1.37e+08 | 2.92e+04 | 0.18 | 0.11 | 0.53 | 0.59 | 0 | 0 |
| clusters, and galaxy boxes added at v = 0.1 | 1.41e+07 | 50.1 | 0.46 | 0.15 | 0.53 | 0.59 | 34 | 0 |
| clusters, and galaxy boxes added at v = 0.5 | 6.67e+07 | 50.1 | 0.23 | 0.12 | 0.53 | 0.57 | 5 | 0 |

The worst error of each quantity is over its resolved windows; the tolerance (lower and upper edge) is 0.193–0.451 per cent on b (galaxy hosts), 0.157–0.662 per cent on dn/dM (galaxy hosts), 0.615–2.83 per cent on dn/dM (clusters), 0.983–4.23 per cent on c.

## The cluster boxes

| from | to | particle mass (Msun/h) | particles at the lower edge of the first window | extra core-h | extra H100-h |
|---|---|---|---|---|---|
| L1334_N0315 | L1334_N0686 | 6.30e+11 | 224 | 1.84e+05 | 8.28 |
| L2034_N0405 | L2034_N0875 | 1.08e+12 | 208 | 3.13e+05 | 14.9 |
| L3103_N0512 | L3103_N1120 | 1.82e+12 | 218 | 6.27e+05 | 26.9 |

## Result

The three cluster boxes at 10^(1/3) times their N bring the clusters' dn/dM to 0.53 per cent, within the tolerance, for 1.12e+06 core-h and 50.1 H100-h, 2.5 per cent of the suite.
The galaxy boxes resized to v = 0.1 (their N in a side 2.15 times smaller) resolve every window and bring dn/dM of the galaxy hosts to 0.146 per cent, within the tolerance, for 3.88e+06 core-h with the clusters; b stays at 0.46 per cent.
Only one variant meets the tolerance everywhere (clusters, and the galaxy boxes resized to v = 1), for 1.37e+08 core-h: b needs the volume of the frozen galaxy boxes.
