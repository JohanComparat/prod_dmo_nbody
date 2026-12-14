# Cosmologies of the suite against the measured dependences

This page asks which of the 27 cosmologies of the suite the halo products need, given the dependences measured in CHK13 ([universality_stats.md](universality_stats.md)).
`tools/campaign_page.py` writes it; every number quoted is in `docs/validation/campaign.json`, and the costs come from `docs/status.json`.

## Method

Each bin of a statistic at fixed ν, at 200m, in the runs of 300³ particles or more, gives ln(X / X_c00).
We regress these on two sets of variables, without a constant:

- the five parameters of the suite, as differences from c00 over their range, alone, with their squares, or as a full quadratic;
- two variables of the linear theory at the bin: the difference from c00 of the effective slope n_eff = −3 − 2 d ln σ / d ln R of the linear power spectrum at the Lagrangian radius of the halo, and of the growth rate Ω_m(z)^0.55 at the output, alone or each also multiplied by ln(ν / 2).

Diemer & Joyce (2019, `DiemerJoyce_2019ApJ...871..168D`) write the concentration with these two variables and ν.
A model is judged on cosmologies it has not seen: each cosmology left out in turn, and three reduced sets fitted and the others predicted (`prod_dmo_nbody.analysis.design`).
The reduced sets are the six runs that move Ω_m, h or A_s alone; the ten axial runs; and those six with eight of the sixteen corners, one of each pair that shares the faces of Ω_m, h and A_s.
The error of a prediction is the weighted mean residual of the cosmology over its bins and outputs, and we quote its rms over the cosmologies predicted.
A bin enters a test if its halo, and the halo of c00 at the same ν, hold the particles the row names.
The tolerances are the errors that shift S_8 by 0.3σ (paper I, as quoted in WP1 of the proposal): 0.23–0.88 per cent on b, 1.3–2.1 on c and 0.14 on dn/dM.

## Results

### Dependence on each parameter at fixed ν

Change across the range of a parameter, per cent, from the regression of CHK13.

| geometry | statistic | Ω_m | Ω_b | h | n_s | ln A_s | tolerance |
|---|---|---|---|---|---|---|---|
| L0480_N752 | b (fit_hm) | +0.5 ± 1.8 | -0.8 ± 1.5 | -1.7 ± 2.3 | +1.8 ± 1.5 | -2.7 ± 2.3 | 0.23–0.88 |
| L0480_N752 | P_hm/P_mm, 0.02 < k ≤ 0.1 h/Mpc | +0.8 ± 0.7 | -0.4 ± 0.6 | +0.7 ± 0.8 | +0.1 ± 0.6 | +0.9 ± 0.9 | 0.23–0.88 |
| L0480_N752 | c, ≥ 2 000 particles | +12.9 ± 0.5 | -6.1 ± 0.5 | +18.1 ± 0.6 | +5.0 ± 0.4 | +7.9 ± 0.6 | 1.30–2.10 |
| L0480_N752 | f(ν) of dn/dM | +5.0 ± 1.1 | -2.8 ± 0.9 | +3.8 ± 1.5 | +2.6 ± 0.9 | +2.0 ± 1.4 | 0.14 |
| L0240_N752 | P_hm/P_mm, 0.02 < k ≤ 0.1 h/Mpc | -1.4 ± 0.5 | +0.0 ± 0.5 | -0.8 ± 0.5 | +0.3 ± 0.5 | -0.1 ± 0.5 | 0.23–0.88 |
| L0240_N752 | c, ≥ 2 000 particles | +14.4 ± 0.9 | -7.6 ± 0.8 | +16.5 ± 0.9 | +7.5 ± 0.8 | +7.3 ± 0.8 | 1.30–2.10 |
| L0240_N752 | f(ν) of dn/dM | +6.7 ± 0.7 | -3.1 ± 0.6 | +6.6 ± 0.7 | +3.0 ± 0.6 | +3.5 ± 0.6 | 0.14 |

### Models on the cosmologies left out

Rms over the cosmologies of the mean residual, per cent: the offsets themselves, then each model with the cosmology left out of its fit.

| geometry | statistic | cosmologies | offsets | five parameters | with squares | full quadratic | n_eff, growth | each with ln ν | tolerance |
|---|---|---|---|---|---|---|---|---|---|
| L0480_N752 | c, ≥ 2 000 particles | 9 | 12.88 | 0.85 | – | – | 1.55 | 1.17 | 1.30–2.10 |
| L0480_N752 | f(ν) of dn/dM, ≥ 100 particles | 9 | 3.80 | 1.75 | – | – | 0.98 | 1.62 | 0.14 |
| L0480_N752 | b (fit_hm), ≥ 100 particles | 9 | 1.82 | 2.38 | – | – | 2.33 | 1.81 | 0.23–0.88 |
| L0480_N752 | P_hm/P_mm at k ≤ 0.1 h/Mpc, ≥ 500 particles | 9 | 2.39 | 0.49 | – | – | 1.40 | 1.42 | 0.23–0.88 |
| L0480_N752 | P_hm/P_mm at 0.3 < k ≤ 1 h/Mpc, ≥ 100 particles | 9 | 17.00 | 3.99 | – | – | 2.16 | 3.93 | – |
| L0240_N752 | c, ≥ 2 000 particles | 26 | 10.76 | 1.97 | 2.01 | 1.31 | 1.74 | 1.47 | 1.30–2.10 |
| L0240_N752 | f(ν) of dn/dM, ≥ 100 particles | 26 | 3.74 | 1.84 | 1.03 | 3.34 | 1.24 | 1.44 | 0.14 |
| L0240_N752 | P_hm/P_mm at k ≤ 0.1 h/Mpc, ≥ 500 particles | 26 | 0.63 | 0.70 | 0.84 | 2.11 | 0.67 | 0.70 | 0.23–0.88 |
| L0240_N752 | P_hm/P_mm at 0.3 < k ≤ 1 h/Mpc, ≥ 100 particles | 26 | 11.01 | 3.01 | 3.07 | 8.87 | 2.59 | 2.64 | – |
| L1334_N315 | f(ν) of dn/dM, ≥ 100 particles | 25 | 8.49 | 7.72 | 7.90 | 11.00 | 8.37 | 5.28 | 0.14 |
| L1334_N315 | b (fit_hm), ≥ 100 particles | 21 | 2.72 | 2.01 | 2.17 | 520.31 | 2.11 | 2.12 | 0.23–0.88 |
| L1334_N315 | P_hm/P_mm at 0.3 < k ≤ 1 h/Mpc, ≥ 100 particles | 21 | 7.03 | 1.67 | 1.24 | 8.98 | 2.70 | 2.64 | – |

### Reduced sets of cosmologies

The model of n_eff and growth, each also with ln ν, fitted on a reduced set; rms and largest mean residual of the cosmologies predicted, per cent.

| geometry | statistic | fitted on | cosmologies fitted | Ω_b and n_s axial: rms | largest | corners predicted | rms | median | largest | tolerance |
|---|---|---|---|---|---|---|---|---|---|---|
| L0480_N752 | c, ≥ 2 000 particles | Ω_m, h, A_s axial | 4 | 0.42 | `c04` 0.55 | 3 | 1.05 | 0.39 | `c15` 1.76 | 1.30–2.10 |
| L0480_N752 | c, ≥ 2 000 particles | axial | 6 | – | – | 3 | 1.32 | 0.76 | `c15` 2.15 | 1.30–2.10 |
| L0480_N752 | c, ≥ 2 000 particles | Ω_m, h, A_s axial and eight corners | 5 | 0.40 | `c04` 0.53 | 2 | 1.04 | 0.94 | `c15` 1.39 | 1.30–2.10 |
| L0480_N752 | f(ν) of dn/dM, ≥ 100 particles | Ω_m, h, A_s axial | 4 | 0.26 | `c04` 0.27 | 3 | 2.66 | 3.23 | `c21` 3.24 | 0.14 |
| L0480_N752 | f(ν) of dn/dM, ≥ 100 particles | axial | 6 | – | – | 3 | 2.97 | 3.61 | `c21` 3.61 | 0.14 |
| L0480_N752 | f(ν) of dn/dM, ≥ 100 particles | Ω_m, h, A_s axial and eight corners | 5 | 0.47 | `c04` 0.49 | 2 | 1.57 | 1.28 | `c26` 2.19 | 0.14 |
| L0480_N752 | b (fit_hm), ≥ 100 particles | Ω_m, h, A_s axial | 4 | 0.24 | `c04` 0.25 | 3 | 2.57 | 2.65 | `c26` 2.71 | 0.23–0.88 |
| L0480_N752 | b (fit_hm), ≥ 100 particles | axial | 6 | – | – | 3 | 2.52 | 2.68 | `c26` 2.73 | 0.23–0.88 |
| L0480_N752 | b (fit_hm), ≥ 100 particles | Ω_m, h, A_s axial and eight corners | 5 | 0.36 | `c04` 0.50 | 2 | 2.04 | 2.01 | `c15` 2.38 | 0.23–0.88 |
| L0480_N752 | P_hm/P_mm at k ≤ 0.1 h/Mpc, ≥ 500 particles | Ω_m, h, A_s axial | 4 | 0.87 | `c04` 0.88 | 3 | 1.27 | 0.79 | `c15` 1.92 | 0.23–0.88 |
| L0480_N752 | P_hm/P_mm at k ≤ 0.1 h/Mpc, ≥ 500 particles | axial | 6 | – | – | 3 | 1.54 | 1.55 | `c26` 1.55 | 0.23–0.88 |
| L0480_N752 | P_hm/P_mm at k ≤ 0.1 h/Mpc, ≥ 500 particles | Ω_m, h, A_s axial and eight corners | 5 | 0.92 | `c04` 0.94 | 2 | 2.21 | 1.84 | `c15` 3.06 | 0.23–0.88 |
| L0480_N752 | P_hm/P_mm at 0.3 < k ≤ 1 h/Mpc, ≥ 100 particles | Ω_m, h, A_s axial | 4 | 1.44 | `c07` 2.03 | 3 | 3.95 | 2.05 | `c15` 6.50 | – |
| L0480_N752 | P_hm/P_mm at 0.3 < k ≤ 1 h/Mpc, ≥ 100 particles | axial | 6 | – | – | 3 | 4.20 | 1.43 | `c15` 7.04 | – |
| L0480_N752 | P_hm/P_mm at 0.3 < k ≤ 1 h/Mpc, ≥ 100 particles | Ω_m, h, A_s axial and eight corners | 5 | 1.56 | `c07` 2.21 | 2 | 5.82 | 5.21 | `c15` 7.81 | – |
| L0240_N752 | c, ≥ 2 000 particles | Ω_m, h, A_s axial | 6 | 0.35 | `c07` 0.51 | 16 | 1.89 | 1.08 | `c15` 4.49 | 1.30–2.10 |
| L0240_N752 | c, ≥ 2 000 particles | axial | 10 | – | – | 16 | 1.89 | 1.24 | `c15` 4.76 | 1.30–2.10 |
| L0240_N752 | c, ≥ 2 000 particles | Ω_m, h, A_s axial and eight corners | 14 | 0.34 | `c07` 0.50 | 8 | 1.87 | 1.00 | `c15` 3.42 | 1.30–2.10 |
| L0240_N752 | f(ν) of dn/dM, ≥ 100 particles | Ω_m, h, A_s axial | 6 | 0.22 | `c03` 0.28 | 16 | 1.97 | 0.97 | `c22` 4.36 | 0.14 |
| L0240_N752 | f(ν) of dn/dM, ≥ 100 particles | axial | 10 | – | – | 16 | 2.01 | 0.99 | `c22` 4.43 | 0.14 |
| L0240_N752 | f(ν) of dn/dM, ≥ 100 particles | Ω_m, h, A_s axial and eight corners | 14 | 0.27 | `c07` 0.39 | 8 | 1.51 | 0.70 | `c26` 3.39 | 0.14 |
| L0240_N752 | P_hm/P_mm at k ≤ 0.1 h/Mpc, ≥ 500 particles | Ω_m, h, A_s axial | 6 | 0.34 | `c03` 0.58 | 16 | 1.03 | 0.43 | `c22` 2.41 | 0.23–0.88 |
| L0240_N752 | P_hm/P_mm at k ≤ 0.1 h/Mpc, ≥ 500 particles | axial | 10 | – | – | 16 | 1.00 | 0.38 | `c22` 2.35 | 0.23–0.88 |
| L0240_N752 | P_hm/P_mm at k ≤ 0.1 h/Mpc, ≥ 500 particles | Ω_m, h, A_s axial and eight corners | 14 | 0.34 | `c03` 0.49 | 8 | 0.70 | 0.59 | `c18` 1.09 | 0.23–0.88 |
| L0240_N752 | P_hm/P_mm at 0.3 < k ≤ 1 h/Mpc, ≥ 100 particles | Ω_m, h, A_s axial | 6 | 0.49 | `c07` 0.79 | 16 | 3.83 | 2.30 | `c21` 8.71 | – |
| L0240_N752 | P_hm/P_mm at 0.3 < k ≤ 1 h/Mpc, ≥ 100 particles | axial | 10 | – | – | 16 | 3.89 | 2.28 | `c21` 8.90 | – |
| L0240_N752 | P_hm/P_mm at 0.3 < k ≤ 1 h/Mpc, ≥ 100 particles | Ω_m, h, A_s axial and eight corners | 14 | 0.86 | `c07` 1.38 | 8 | 3.04 | 2.04 | `c15` 6.64 | – |
| L1334_N315 | f(ν) of dn/dM, ≥ 100 particles | Ω_m, h, A_s axial | 6 | 1.36 | `c07` 2.05 | 15 | 5.57 | 4.27 | `c12` 11.62 | 0.14 |
| L1334_N315 | f(ν) of dn/dM, ≥ 100 particles | axial | 10 | – | – | 15 | 5.62 | 4.21 | `c12` 12.60 | 0.14 |
| L1334_N315 | f(ν) of dn/dM, ≥ 100 particles | Ω_m, h, A_s axial and eight corners | 14 | 1.27 | `c03` 1.91 | 7 | 6.30 | 3.77 | `c16` 11.73 | 0.14 |
| L1334_N315 | b (fit_hm), ≥ 100 particles | Ω_m, h, A_s axial | 5 | 1.06 | `c08` 1.40 | 12 | 2.33 | 1.61 | `c11` 5.73 | 0.23–0.88 |
| L1334_N315 | b (fit_hm), ≥ 100 particles | axial | 9 | – | – | 12 | 2.15 | 1.50 | `c11` 5.68 | 0.23–0.88 |
| L1334_N315 | b (fit_hm), ≥ 100 particles | Ω_m, h, A_s axial and eight corners | 12 | 0.99 | `c08` 1.32 | 5 | 1.30 | 0.38 | `c24` 2.05 | 0.23–0.88 |
| L1334_N315 | P_hm/P_mm at 0.3 < k ≤ 1 h/Mpc, ≥ 100 particles | Ω_m, h, A_s axial | 5 | 1.50 | `c07` 2.25 | 12 | 3.15 | 1.34 | `c23` 5.75 | – |
| L1334_N315 | P_hm/P_mm at 0.3 < k ≤ 1 h/Mpc, ≥ 100 particles | axial | 9 | – | – | 12 | 2.90 | 0.88 | `c17` 5.45 | – |
| L1334_N315 | P_hm/P_mm at 0.3 < k ≤ 1 h/Mpc, ≥ 100 particles | Ω_m, h, A_s axial and eight corners | 12 | 1.27 | `c07` 2.00 | 5 | 3.47 | 2.59 | `c23` 5.27 | – |

### Cost

Predicted core-hours of the frozen suite and of the two reduced suites; the nine ratio boxes at one cosmology cost 8.49e+05 core-hours.

| suite | cosmologies | core-hours | saved | per cent of the suite |
|---|---|---|---|---|
| frozen (D30) | 27 | 5.2e+07 | – | – |
| without the Ω_b and n_s axial runs | 23 | 4.86e+07 | 3.39e+06 | 6.5 |
| Ω_m, h, A_s axial and eight corners | 15 | 4.18e+07 | 1.02e+07 | 19.6 |

The eight reference boxes at Planck are 2.77e+07 core-hours (53 per cent of the suite) and the neutrino runs 2.18e+06; neither depends on the number of cosmologies.

## Conclusions

- **Ω_b and n_s act through n_eff alone.** Fitted on the six runs that move Ω_m, h or A_s, the model predicts the four runs that move Ω_b or n_s to 0.35 per cent on c and 0.22 per cent on f(ν) at 752³ particles in 240 Mpc/h (z ≥ 0), and to 0.42 and 0.26 per cent for the two such runs at 752³ particles in 480 Mpc/h (z ≥ 0). Their own offsets are 5–7 per cent on c and 3–4 per cent on f(ν) across the range (first table), and the tolerance on f(ν) is 0.14 per cent. These four cosmologies add little the model lacks.
- **c from 15 cosmologies.** Fitted on the six runs and eight corners, the model predicts the removed corners to 1.87 per cent (largest 3.42), the rms inside the tolerance of 1.3–2.1 per cent, the largest error (c15) outside it. With every cosmology left out in turn it reaches 1.47 per cent, against 1.97 for the five parameters and 1.31 for their full quadratic; a quadratic in five parameters has 20 coefficients, too many for the cosmologies of the suite to test.
- **For dn/dM no set of cosmologies reaches 0.14 per cent yet.** The corners are predicted to 1.51 per cent from 14 cosmologies and to 1.44 per cent with one left out of 26; the median is 0.70 per cent and the largest errors are at the extremes of σ8. The number of cosmologies is not the limit here: the model of the residual is, and so may be the comparison at fixed ν of haloes of different particle numbers (R1).
- **b needs no cosmology beyond ν.** Its offsets (1.82 per cent rms at 752³ particles in 480 Mpc/h) are not reduced by any model.
- **Cost.** Dropping the four runs saves 3.39e+06 core-hours (6.5 per cent of the suite); the 15-cosmology suite saves 1.02e+07 (19.6 per cent). The reference boxes at Planck, 53 per cent of the suite, are outside this test.

At 752³ particles in 240 Mpc/h the 26 cosmologies are compared at z ≥ 0 (c, ≥ 2 000 particles); 26 of them have outputs below z = 1, where the growth rate differs most between them.
The Ω_b and n_s axial cosmologies leave the ratio boxes not yet run (D39 of `PLAN.md`, 7 December 2026, from the outputs at z ≥ 1); the corners were left to the same test with c00 of the c(M) set at z = 0, which this page gives.
