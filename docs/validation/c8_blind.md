# C8 across the cosmology space: the blind test (CHK11)

This page compares the cancellation test C8 at new cosmologies with what the particle-cut model predicted before their runs.
We froze the predictions of `tools/particle_cut.py`, fitted to c00, c02, c10 and c15, on 2026-11-30 (`c8_predictions_frozen_2026-11-30.json`, sha256 `72379495919d0d67…`).
`tools/c8_blind_page.py` writes this page, and every number quoted is in `docs/validation/c8_blind.json`.
A cosmology passes if, in every window of coarse particles, D_c with the quantisation removed agrees with the prediction within 2σ and within 1 per cent.

## c01: Ω_m = 0.24, σ8 = 0.665 (low Ω_m face)

The frozen model predicted Δ_20 = -0.0172 ± 0.0061 at 20 particles and a cut of 63 particles (level 100).
The coarse particle mass is 1.109e+12 Msun/h.

| window (particles) | predicted D_c | measured D_c, raw | measured D_c, corrected | difference (σ) | within 1 per cent of 1 | agrees |
|---|---|---|---|---|---|---|
| 20–50 | 0.988 ± 0.004 | 1.023 ± 0.007 | 1.134 ± 0.008 | +16.0 | no | no |
| 50–100 | 0.993 ± 0.002 | 0.966 ± 0.014 | 0.961 ± 0.014 | -2.2 | no | no |
| 100–200 | 0.996 ± 0.001 | 1.016 ± 0.031 | 1.007 ± 0.030 | +0.4 | no | no |
| 200–400 | 0.998 ± 0.001 | 0.977 ± 0.147 | 0.991 ± 0.149 | -0.0 | no | yes |

The measured values are inverse-variance means over the outputs at z ≤ 1 (4 outputs, jackknife errors of 64 cells, lower bounds).

| z | D_c at 20–50 particles (raw) | N coarse / fine |
|---|---|---|
| 2.00 | 0.8921 ± 0.1255 | 41 / 70 |
| 1.00 | 0.9564 ± 0.0200 | 1341 / 1887 |
| 0.50 | 1.0182 ± 0.0131 | 3961 / 5092 |
| 0.25 | 1.0385 ± 0.0128 | 5686 / 7308 |
| 0.00 | 1.0780 ± 0.0126 | 7667 / 9730 |

At 20–50 particles the raw D_c rises from 0.956 at z = 1.00 to 1.078 at z = 0.00; removing the quantisation raises every output by 0.096 at z = 0.

## The gradients refitted

| fit | cosmologies | g_σ8 | g_Ω_m | χ² / dof | α | particles needed (worst) | suite, tailored cut (core-h) |
|---|---|---|---|---|---|---|---|
| frozen | c00, c02, c10, c15 | 0.143 | -0.176 | 2.16 / 1 | 0.736 | 377 (c15) | 1.46e+08 |
| new | c00, c01, c02, c10, c15 | -0.105 | -0.248 | 227.26 / 2 | 0.700 | 557 (c21) | 2.27e+08 |

## Result

The blind test fails for c01: at 20–50 particles the measured D_c is 1.134 ± 0.008 against 0.988 predicted, +16.0σ.
The linear model in ln σ8 and Ω_m does not describe the five cosmologies: χ² = 227.3 for 2 degrees of freedom.
The quantisation correction (corrected over raw D_c at 20–50 particles, z ≤ 1) is c01 +10.9, c02 +2.2, c10 +0.2, c15 +12.4 per cent; c01 and c15 share one coarse particle mass (1.109e+12 Msun/h), and for them the correction is larger than the departure it is meant to isolate.
Above 50 particles the correction is small, but the errors of the 480 Mpc/h boxes for c01 are 1.4 per cent at 50–100, 3.0 per cent at 100–200, 14.9 per cent at 200–400 particles, so these boxes cannot test a cut at 1 per cent there.

