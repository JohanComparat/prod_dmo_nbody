# The error budget of the suite at the particle cut (R1)

This page gives the statistical errors of the frozen suite on b, dn/dM and c per 0.5 dex of M_200m, against the tolerance of the halo layer, when the ratio boxes contribute b and dn/dM only above a particle cut.
It is proposal 4 of D41 in `PLAN.md`: the cut is 200 particles (`docs/validation/r1_cut.md`), in place of the 20 particles for which the boxes of D30 were sized; D44 then replaced seven ratio boxes to keep their windows at that cut.
`tools/error_budget_page.py` writes it, and every number quoted is in `docs/validation/error_budget.json`.

## Method

The formulas are those of the feasibility study (`docs/24_suite_errors.md`), in `prod_dmo_nbody.suite.errors`: Poisson for dn/dM, the large-scale modes to 0.1 h/Mpc for b, and σ_ln c over the square root of the haloes for c.
We apply them to the 17 geometries of D30 and to those of D44 in `suite/suite.yaml`, at Planck and z = 0.248, with the abundance of Tinker et al. (2008), the bias of Tinker et al. (2010) and the CAMB spectrum of c00.
A reference box enters a window at 500 particles at its lower edge for dn/dM, 200 for b and 2 000 for c.
A ratio box enters at the cut for dn/dM and b and at 2 000 for c; a same-phase ratio keeps s = 0.35 of the noise of two independent boxes.
The error of one cosmology is the reference and the ratio added in quadrature; a window that no ratio box resolves has no ratio to Planck and counts as unresolved.
The tolerance is the error per 0.5 dex that shifts S_8 by 0.3σ, constant over each mass range; its lower edge holds at every k_max and is the requirement, its upper edge holds at the most lenient k_max only.

## The check at 20 particles

At 20 particles, the cut of their design, the geometries of D30 give the worst errors 0.17 per cent on b (galaxy hosts), 0.11 per cent on dn/dM (galaxy hosts), 0.53 per cent on dn/dM (clusters), 0.59 per cent on c, against 0.17, 0.11, 0.53, 0.59 per cent in the feasibility study (its amended boxes before rounding).

## The errors at each cut

| geometries, cut (particles) | quantity | mass range (log10 M) | tolerance (%) | worst error (%) | at log10 M | windows above the lower edge | above the upper edge | windows unresolved |
|---|---|---|---|---|---|---|---|---|
| D30, 20 | b | 10.5–13.0 | 0.193–0.451 | 0.17 | 10.90 | – | – | – |
| D30, 20 | dn/dM | 10.5–12.5 | 0.157–0.662 | 0.11 | 10.85 | – | – | – |
| D30, 20 | dn/dM | 13.5–15.0 | 0.615–2.83 | 0.53 | 15.00 | – | – | – |
| D30, 20 | c | 12.0–15.0 | 0.983–4.23 | 0.59 | 14.95 | – | – | – |
| D30, 100 | b | 10.5–13.0 | 0.193–0.451 | 0.31 | 11.15 | 10.70–12.15 (19) | – | 10.50–10.65 (4) |
| D30, 100 | dn/dM | 10.5–12.5 | 0.157–0.662 | 0.12 | 10.85 | – | – | 10.50–10.65 (4) |
| D30, 100 | dn/dM | 13.5–15.0 | 0.615–2.83 | 1.61 | 15.00 | 14.65–15.00 (8) | – | – |
| D30, 100 | c | 12.0–15.0 | 0.983–4.23 | 0.59 | 14.95 | – | – | – |
| D30, 200 | b | 10.5–13.0 | 0.193–0.451 | 0.38 | 11.45 | 11.00–12.95 (34) | – | 10.50–10.95 (10) |
| D30, 200 | dn/dM | 10.5–12.5 | 0.157–0.662 | 0.10 | 11.45 | – | – | 10.50–10.95 (10) |
| D30, 200 | dn/dM | 13.5–15.0 | 0.615–2.83 | 1.61 | 15.00 | 14.65–15.00 (8) | – | – |
| D30, 200 | c | 12.0–15.0 | 0.983–4.23 | 0.59 | 14.95 | – | – | – |
| D44, 200 | b | 10.5–13.0 | 0.193–0.451 | 0.46 | 10.95 | 10.50–13.00 (51) | 10.90–10.95 (2) | – |
| D44, 200 | dn/dM | 10.5–12.5 | 0.157–0.662 | 0.15 | 10.85 | – | – | – |
| D44, 200 | dn/dM | 13.5–15.0 | 0.615–2.83 | 0.53 | 15.00 | – | – | – |
| D44, 200 | c | 12.0–15.0 | 0.983–4.23 | 0.69 | 15.00 | – | – | – |

Windows are 0.5 dex wide with centres every 0.05 dex; the brackets give their number.

## What each ratio box keeps at 200 particles

The windows are those of D30; the geometries of D44 replace seven ratio boxes of D30 (`PLAN.md`, `docs/validation/ratio_variants.md`).

| geometries | geometry | particle mass (Msun/h) | 200 particles (Msun/h) | dn/dM windows (designed) | first kept | b windows (designed) | first kept |
|---|---|---|---|---|---|---|---|
| D30 | L0252_N1701 | 2.79e+08 | 5.58e+10 | – | – | – | – |
| D30 | L0369_N1701 | 8.75e+08 | 1.75e+11 | 10.5–10.95 | none | 10.5–10.95 | none |
| D30 | L0492_N1568 | 2.65e+09 | 5.30e+11 | 11.0–11.45 | none | 11.0–11.45 | none |
| D30 | L0644_N1372 | 8.87e+09 | 1.77e+12 | 11.5–11.95 | none | 11.5–11.95 | none |
| D30 | L0842_N1225 | 2.78e+10 | 5.57e+12 | 12.0–12.5 | none | 12.0–12.5 | none |
| D30 | L1060_N1008 | 9.97e+10 | 1.99e+13 | 13.5–14.35 | 13.55 | 12.55–13.0 | none |
| D30 | L1334_N0315 | 6.51e+12 | 1.30e+15 | 14.4–14.55 | none | – | – |
| D30 | L2034_N0405 | 1.09e+13 | 2.17e+15 | 14.6–14.8 | none | – | – |
| D30 | L3103_N0512 | 1.91e+13 | 3.82e+15 | 14.85–15.0 | none | – | – |
| D44 | L0171_N1701 | 8.71e+07 | 1.74e+10 | 10.5–10.95 | 10.50 | 10.5–10.95 | 10.50 |
| D44 | L0228_N1568 | 2.64e+08 | 5.27e+10 | 11.0–11.45 | 11.00 | 11.0–11.45 | 11.00 |
| D44 | L0252_N1701 | 2.79e+08 | 5.58e+10 | – | – | – | – |
| D44 | L0298_N1372 | 8.78e+08 | 1.76e+11 | 11.5–11.95 | 11.50 | 11.5–11.95 | 11.50 |
| D44 | L0390_N1225 | 2.77e+09 | 5.53e+11 | 12.0–12.5 | 12.00 | 12.0–12.5 | 12.00 |
| D44 | L1060_N1008 | 9.97e+10 | 1.99e+13 | 13.5–14.35 | 13.55 | 12.55–13.0 | none |
| D44 | L1334_N0315 | 6.51e+12 | 1.30e+15 | 14.4–14.55 | none | – | – |
| D44 | L1334_N0686 | 6.30e+11 | 1.26e+14 | 14.4–14.55 | 14.40 | – | – |
| D44 | L2034_N0875 | 1.08e+12 | 2.15e+14 | 14.6–14.8 | 14.60 | – | – |
| D44 | L3103_N1120 | 1.82e+12 | 3.65e+14 | 14.85–15.0 | 14.85 | – | – |

## Result

With the geometries of D30 at 100 particles the suite misses the tolerance on b (galaxy hosts): 19 windows above the lower edge of the tolerance (0.193 per cent) at log10 M = 10.70–12.15, worst 0.31 per cent at 11.15; 4 windows without a ratio box at log10 M = 10.50–10.65; on dn/dM (galaxy hosts): 4 windows without a ratio box at log10 M = 10.50–10.65; on dn/dM (clusters): 8 windows above the lower edge of the tolerance (0.615 per cent) at log10 M = 14.65–15.00, worst 1.61 per cent at 15.00.
The resolved windows all stay within the upper edge of the tolerance, which holds at the most lenient k_max only.
With the geometries of D30 at 200 particles the suite misses the tolerance on b (galaxy hosts): 34 windows above the lower edge of the tolerance (0.193 per cent) at log10 M = 11.00–12.95, worst 0.38 per cent at 11.45; 10 windows without a ratio box at log10 M = 10.50–10.95; on dn/dM (galaxy hosts): 10 windows without a ratio box at log10 M = 10.50–10.95; on dn/dM (clusters): 8 windows above the lower edge of the tolerance (0.615 per cent) at log10 M = 14.65–15.00, worst 1.61 per cent at 15.00.
The resolved windows all stay within the upper edge of the tolerance, which holds at the most lenient k_max only.
With the geometries of D44 at 200 particles the suite misses the tolerance on b (galaxy hosts): 51 windows above the lower edge of the tolerance (0.193 per cent) at log10 M = 10.50–13.00, worst 0.46 per cent at 10.95.
The resolved windows stay within the upper edge of the tolerance, which holds at the most lenient k_max only, except on b.
