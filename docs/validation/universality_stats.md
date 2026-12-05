# Universality of the halo statistics in peak height (CHK13)

We ask, for every halo statistic of the products, whether its dependence on cosmology is carried entirely by σ(M): at fixed peak height ν = δc / σ(M, z), is it the same in every cosmology?
`tools/universality_stats_page.py` writes this page; every number quoted is in `docs/validation/universality_stats.json`.
It extends CHK12 ([universality.md](universality.md)), which asked the question of the large-scale bias alone.

## Method

The runs are those found on the laptop: L0480 N188 (8 cosmologies against c00), L0480 N752 (4 cosmologies against c00), L1334 N315 (23 cosmologies against c00); found without a comparison (no c00 at the same output, or no bin of 100 particles): L0100 N16, L0100 N32, L0100 N33, L0100 N64, L0100 N65, L0120 N128, L0120 N32, L0200 N256, L0240 N752, L0369 N256, L0500 N256.
Each run is compared with c00 of the same box and particle number at the same output, for every output at z ≤ 3, so the two share the initial phases and their difference is free of most cosmic variance.
We keep the mass bins whose lower edge holds at least 100 particles (`MIN_PARTICLES` of `prod_dmo_nbody/analysis/universality.py`).
σ(M) is the top-hat rms of the linear P_cb of each output (`bnl/sigma`), at the Lagrangian radius of ρ̄_cb.
The statistics are:

- P_hm / P_mm, averaged over the shells of four bands of k (0.02–0.1, 0.1–0.3, 0.3–1 and 1–3 h/Mpc), with P_mm interpolated to the shells of P_hm; its error is the Gaussian one with the shot noise of the bin, without the cancellation between the two spectra, so it is an upper bound;
- the large-scale bias b, the b0 of b(k) = b0 + b2 k² fitted to P_hm / P_mm (`bias/<mdef>/b_fit_hm`);
- the concentration exp⟨ln c⟩ of `conc/<mdef>`, whose convergence the suite sets at 2000 particles (D30), so the bins of 100–2 000 particles test universality with an unconverged c that is biased in the same way in every cosmology of the same particle mass only;
- the multiplicity f(ν) = (M / ρ̄_cb) (dn/dln M) / (d ln ν / d ln M) of `hmf/<mdef>`, which is the same function in every cosmology if the mass function is universal; its error is Poissonian.

For b, c00 is fitted as ln X quadratic in ln ν (or in ln M), weighted by X / σ_X; for the other statistics, precise enough that a quadratic leaves a residual (the exponential tail of f(ν)), ln X of c00 is interpolated linearly in ln ν between its bins; each bin of the run inside the range of c00 gives X / X_c00 − 1.
The offset of a run is the weighted mean of these over its bins and outputs; bins of the same haloes at several outputs are counted as independent, so its error is a lower bound and χ² an upper one.
The same offsets are predicted, on the same bins and with the same weights, by four fits through colossus: Tinker et al. (2010, `TinkerRobertsonKravtsov_2010ApJ...724..878T`) for b, Tinker et al. (2008, `TinkerKravtsovKlypin_2008ApJ...688..709T`) for f(ν), Diemer & Joyce (2019, `DiemerJoyce_2019ApJ...871..168D`) and Bhattacharya et al. (2013, `BhattacharyaHabibHeitmann_2013ApJ...766...32B`) for c.
The prediction at fixed ν maps each bin to the mass of the same ν in c00 with the σ(M) of colossus.

## Results

### Offsets from c00 (runs of 300³ particles or more)

| geometry | statistic | mdef | runs | at fixed ν, per cent | at fixed mass, per cent | χ² / bins at fixed ν | largest |
|---|---|---|---|---|---|---|---|
| L0480_N752 | P_hm/P_mm, 0.02 < k ≤ 0.1 h/Mpc | 200m | 4 | -1.4 to +0.0 | -29.9 to +193.5 | 681 / 521 | `c15_L0480_N0752` |
| L1334_N315 | P_hm/P_mm, 0.02 < k ≤ 0.1 h/Mpc | 200m | 16 | -7.5 to +4.1 | -59.9 to +28.0 | 407 / 262 | `c09_L1334_N0315` |
| L0480_N752 | P_hm/P_mm, 0.1 < k ≤ 0.3 h/Mpc | 200m | 4 | -11.8 to +1.7 | -35.2 to +263.5 | 13550 / 521 | `c15_L0480_N0752` |
| L1334_N315 | P_hm/P_mm, 0.1 < k ≤ 0.3 h/Mpc | 200m | 16 | -6.9 to +6.9 | -68.9 to +38.9 | 16363 / 262 | `c22_L1334_N0315` |
| L0480_N752 | P_hm/P_mm, 0.3 < k ≤ 1 h/Mpc | 200m | 4 | -27.5 to +9.0 | -47.5 to +597.3 | 1395863 / 521 | `c15_L0480_N0752` |
| L1334_N315 | P_hm/P_mm, 0.3 < k ≤ 1 h/Mpc | 200m | 16 | -14.2 to +4.8 | -73.6 to +43.3 | 47375 / 262 | `c22_L1334_N0315` |
| L0480_N752 | P_hm/P_mm, 1 < k ≤ 3 h/Mpc | 200m | 4 | -34.2 to +11.7 | -50.0 to +825.4 | 28778243 / 521 | `c15_L0480_N0752` |
| L0480_N752 | b (fit_hm) | 200m | 4 | -2.3 to +0.8 | -28.2 to +161.6 | 234 / 521 | `c02_L0480_N0752` |
| L1334_N315 | b (fit_hm) | 200m | 16 | -7.2 to +0.5 | -55.1 to +18.3 | 78 / 262 | `c21_L1334_N0315` |
| L0480_N752 | c = exp⟨ln c⟩ | 200m | 4 | -23.9 to +13.9 | -43.9 to +23.8 | 206486 / 521 | `c15_L0480_N0752` |
| L1334_N315 | c = exp⟨ln c⟩ | 200m | 16 | -4.0 to +24.1 | -3.9 to +28.6 | 2712 / 262 | `c26_L1334_N0315` |
| L0480_N752 | c, ≥ 2 000 particles | 200m | 4 | -19.6 to +7.2 | -30.4 to +17.2 | 954 / 94 | `c15_L0480_N0752` |
| L0480_N752 | f(ν) of dn/dM | 200m | 4 | -7.3 to +2.3 | -95.0 to +9.9 | 4316 / 431 | `c15_L0480_N0752` |
| L1334_N315 | f(ν) of dn/dM | 200m | 23 | -56.4 to +9.1 | -97.9 to +1762.8 | 6115 / 5102 | `c12_L1334_N0315` |
| L0480_N752 | P_hm/P_mm, 0.02 < k ≤ 0.1 h/Mpc | vir | 4 | -1.6 to +0.0 | -30.5 to +196.8 | 691 / 515 | `c15_L0480_N0752` |
| L0480_N752 | P_hm/P_mm, 0.1 < k ≤ 0.3 h/Mpc | vir | 4 | -12.4 to +1.0 | -35.8 to +269.3 | 13067 / 515 | `c15_L0480_N0752` |
| L0480_N752 | P_hm/P_mm, 0.3 < k ≤ 1 h/Mpc | vir | 4 | -27.4 to +7.7 | -48.3 to +614.2 | 1240645 / 515 | `c15_L0480_N0752` |
| L0480_N752 | P_hm/P_mm, 1 < k ≤ 3 h/Mpc | vir | 4 | -32.8 to +10.2 | -50.8 to +859.6 | 24882102 / 515 | `c15_L0480_N0752` |
| L0480_N752 | b (fit_hm) | vir | 4 | -2.4 to +0.8 | -28.4 to +164.1 | 239 / 515 | `c02_L0480_N0752` |
| L0480_N752 | c = exp⟨ln c⟩ | vir | 4 | -31.1 to +18.3 | -45.9 to +27.4 | 307841 / 515 | `c15_L0480_N0752` |
| L0480_N752 | c, ≥ 2 000 particles | vir | 3 | -10.9 to +12.4 | -17.5 to +21.7 | 1879 / 91 | `c02_L0480_N0752` |
| L0480_N752 | f(ν) of dn/dM | vir | 4 | -12.6 to +5.0 | -95.7 to +14.3 | 8993 / 430 | `c15_L0480_N0752` |
| L1334_N315 | f(ν) of dn/dM | vir | 23 | -49.4 to +5.5 | -98.1 to +2187.6 | 5744 / 4875 | `c12_L1334_N0315` |
| L0480_N752 | P_hm/P_mm, 0.02 < k ≤ 0.1 h/Mpc | 200c | 4 | -1.5 to +0.8 | -31.0 to +202.2 | 655 / 489 | `c15_L0480_N0752` |
| L0480_N752 | P_hm/P_mm, 0.1 < k ≤ 0.3 h/Mpc | 200c | 4 | -13.1 to +0.9 | -36.6 to +279.9 | 12188 / 489 | `c15_L0480_N0752` |
| L0480_N752 | P_hm/P_mm, 0.3 < k ≤ 1 h/Mpc | 200c | 4 | -28.2 to +6.6 | -49.3 to +642.2 | 1126977 / 489 | `c15_L0480_N0752` |
| L0480_N752 | P_hm/P_mm, 1 < k ≤ 3 h/Mpc | 200c | 4 | -31.9 to +8.8 | -51.9 to +910.7 | 20755773 / 489 | `c15_L0480_N0752` |
| L0480_N752 | b (fit_hm) | 200c | 4 | -3.2 to -0.1 | -29.0 to +167.7 | 227 / 489 | `c02_L0480_N0752` |
| L0480_N752 | c = exp⟨ln c⟩ | 200c | 4 | -31.3 to +20.5 | -47.2 to +30.7 | 246572 / 489 | `c15_L0480_N0752` |
| L0480_N752 | c, ≥ 2 000 particles | 200c | 3 | -13.9 to +16.6 | -20.8 to +25.2 | 2319 / 76 | `c02_L0480_N0752` |
| L0480_N752 | f(ν) of dn/dM | 200c | 4 | -18.1 to +8.4 | -96.2 to +20.9 | 15547 / 419 | `c15_L0480_N0752` |
| L1334_N315 | f(ν) of dn/dM | 200c | 23 | -37.5 to +18.4 | -98.0 to +2986.7 | 5677 / 3976 | `c18_L1334_N0315` |
| L0480_N752 | P_hm/P_mm, 0.02 < k ≤ 0.1 h/Mpc | 500c | 4 | -4.5 to +0.3 | -32.0 to +210.1 | 614 / 423 | `c15_L0480_N0752` |
| L0480_N752 | P_hm/P_mm, 0.1 < k ≤ 0.3 h/Mpc | 500c | 4 | -18.1 to +2.0 | -37.8 to +297.4 | 15172 / 423 | `c15_L0480_N0752` |
| L0480_N752 | P_hm/P_mm, 0.3 < k ≤ 1 h/Mpc | 500c | 4 | -32.4 to +8.5 | -50.7 to +696.8 | 1157922 / 423 | `c15_L0480_N0752` |
| L0480_N752 | P_hm/P_mm, 1 < k ≤ 3 h/Mpc | 500c | 4 | -31.8 to +10.4 | -53.0 to +986.7 | 17137711 / 423 | `c15_L0480_N0752` |
| L0480_N752 | b (fit_hm) | 500c | 4 | -3.4 to -0.7 | -29.9 to +167.3 | 220 / 423 | `c15_L0480_N0752` |
| L0480_N752 | c = exp⟨ln c⟩ | 500c | 4 | -28.7 to +17.8 | -47.9 to +32.4 | 101356 / 423 | `c15_L0480_N0752` |
| L0480_N752 | c, ≥ 2 000 particles | 500c | 3 | -16.1 to +18.1 | -20.2 to +26.7 | 1350 / 43 | `c02_L0480_N0752` |
| L0480_N752 | f(ν) of dn/dM | 500c | 4 | -18.8 to +11.4 | -96.0 to +31.1 | 13572 / 377 | `c15_L0480_N0752` |
| L1334_N315 | f(ν) of dn/dM | 500c | 21 | -43.2 to +25.1 | -92.0 to +6423.4 | 1710 / 1179 | `c05_L1334_N0315` |

### Per run, 200m

| run | σ8 | Ω_m | P_hm/P_mm k ≤ 0.1 | P_hm/P_mm 0.3–1 | b | c | f(ν) | c ≥ 2 000 | b at fixed M | c at fixed M | f at fixed M |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `c01_L0480_N0188` | 0.665 | 0.240 | -4.9 ± 3.5 | -7.9 ± 0.4 | +15.1 ± 14.5 | -4.3 ± 1.9 | +0.7 ± 3.0 | – | +24.3 ± 25.8 | -9.1 ± 2.8 | -72.1 ± 1.3 |
| `c01_L0480_N0752` | 0.665 | 0.240 | -0.2 ± 0.4 | -11.7 ± 0.0 | -1.0 ± 0.9 | -13.1 ± 0.1 | -3.0 ± 0.1 | -5.8 ± 0.4 | +45.2 ± 1.5 | -18.9 ± 0.1 | -33.4 ± 0.1 |
| `c01_L1334_N0315` | 0.665 | 0.240 | – | – | – | – | -14.0 ± 1.8 | – | – | – | -90.5 ± 0.3 |
| `c02_L0480_N0188` | 0.973 | 0.400 | +0.8 ± 3.1 | +2.4 ± 0.3 | -6.2 ± 12.0 | +14.7 ± 2.2 | -8.5 ± 2.5 | – | -33.2 ± 6.5 | +12.2 ± 1.2 | +101.1 ± 2.7 |
| `c02_L0480_N0752` | 0.973 | 0.400 | +0.0 ± 0.5 | +9.0 ± 0.0 | -2.3 ± 1.7 | +13.9 ± 0.1 | +2.3 ± 0.2 | +7.2 ± 0.4 | -28.2 ± 0.9 | +23.8 ± 0.1 | +9.9 ± 0.1 |
| `c02_L1334_N0315` | 0.973 | 0.400 | -1.5 ± 0.5 | -7.7 ± 0.1 | -1.7 ± 2.4 | +6.6 ± 0.8 | -6.0 ± 1.1 | – | -24.0 ± 1.2 | +3.3 ± 0.4 | +383.5 ± 2.3 |
| `c03_L1334_N0315` | 0.860 | 0.309 | -0.0 ± 0.4 | -0.8 ± 0.1 | -0.7 ± 2.0 | +0.8 ± 0.6 | +0.7 ± 1.0 | – | -7.7 ± 1.8 | +1.5 ± 0.5 | +50.7 ± 1.1 |
| `c04_L1334_N0315` | 0.760 | 0.309 | -2.6 ± 0.7 | +1.9 ± 0.2 | -0.7 ± 3.2 | +1.5 ± 0.9 | -6.1 ± 1.1 | – | +10.8 ± 2.6 | -1.5 ± 0.7 | -48.6 ± 0.7 |
| `c05_L1334_N0315` | 0.711 | 0.309 | – | – | – | – | -14.3 ± 1.4 | – | – | – | -74.7 ± 0.5 |
| `c06_L0480_N0188` | 0.980 | 0.309 | +2.5 ± 3.0 | +4.4 ± 0.3 | -3.2 ± 10.9 | +21.0 ± 2.3 | -5.5 ± 2.9 | – | -30.1 ± 6.2 | +18.8 ± 1.3 | +89.4 ± 2.8 |
| `c06_L1334_N0315` | 0.980 | 0.309 | +0.2 ± 0.5 | -2.5 ± 0.1 | -4.5 ± 2.2 | +11.4 ± 0.8 | +0.7 ± 1.3 | – | -22.6 ± 1.1 | +7.2 ± 0.4 | +255.7 ± 1.5 |
| `c07_L0480_N0188` | 0.802 | 0.309 | +0.2 ± 2.3 | +0.3 ± 0.3 | -9.0 ± 8.2 | -2.0 ± 1.3 | +0.4 ± 1.9 | – | -6.7 ± 9.0 | -3.0 ± 1.4 | -6.2 ± 2.1 |
| `c07_L1334_N0315` | 0.802 | 0.309 | +0.9 ± 0.5 | +2.7 ± 0.1 | +0.5 ± 2.3 | +0.1 ± 0.6 | +0.6 ± 0.9 | – | +1.9 ± 2.2 | -2.5 ± 0.6 | -5.7 ± 1.0 |
| `c09_L1334_N0315` | 0.740 | 0.309 | -7.5 ± 1.1 | -1.4 ± 0.3 | -2.3 ± 5.6 | +5.2 ± 1.5 | -8.2 ± 1.2 | – | +18.3 ± 3.6 | -2.5 ± 0.9 | -67.1 ± 0.6 |
| `c10_L0480_N0188` | 0.898 | 0.309 | -0.4 ± 2.5 | +4.2 ± 0.3 | -7.9 ± 8.9 | +6.8 ± 1.6 | -1.5 ± 2.2 | – | -17.7 ± 7.3 | +6.1 ± 1.4 | +37.6 ± 2.3 |
| `c10_L0480_N0752` | 0.898 | 0.309 | -0.1 ± 0.4 | +4.9 ± 0.0 | -1.5 ± 1.2 | +8.0 ± 0.1 | +1.6 ± 0.2 | +4.0 ± 0.4 | -12.4 ± 0.9 | +9.3 ± 0.1 | +6.4 ± 0.1 |
| `c10_L1334_N0315` | 0.898 | 0.309 | +0.7 ± 0.4 | +1.6 ± 0.1 | -2.6 ± 2.2 | +1.1 ± 0.8 | +2.8 ± 1.2 | – | -14.1 ± 1.4 | -0.6 ± 0.5 | +127.0 ± 1.3 |
| `c11_L1334_N0315` | 0.670 | 0.240 | – | – | – | – | -10.0 ± 1.6 | – | – | – | -87.1 ± 0.4 |
| `c12_L1334_N0315` | 0.565 | 0.240 | – | – | – | – | -56.4 ± 3.8 | – | – | – | -97.9 ± 0.2 |
| `c13_L1334_N0315` | 0.765 | 0.240 | +0.1 ± 0.5 | +4.8 ± 0.2 | -1.8 ± 2.6 | +12.2 ± 0.8 | +5.8 ± 1.0 | – | +17.0 ± 3.6 | +0.5 ± 1.2 | -59.9 ± 0.7 |
| `c14_L1334_N0315` | 0.961 | 0.240 | +1.6 ± 0.4 | +3.3 ± 0.1 | -6.6 ± 2.1 | +14.8 ± 0.8 | +9.1 ± 1.3 | – | -16.3 ± 1.4 | +8.8 ± 0.6 | +169.8 ± 1.6 |
| `c15_L0480_N0188` | 0.475 | 0.240 | – | – | – | – | -16.3 ± 12.2 | – | – | – | -97.9 ± 0.4 |
| `c15_L0480_N0752` | 0.475 | 0.240 | -1.4 ± 0.5 | -27.5 ± 0.0 | +0.8 ± 1.1 | -23.9 ± 0.1 | -7.3 ± 0.2 | -19.6 ± 1.9 | +161.6 ± 3.1 | -43.9 ± 0.1 | -95.0 ± 0.0 |
| `c16_L1334_N0315` | 0.587 | 0.240 | – | – | – | – | -35.3 ± 2.9 | – | – | – | -97.0 ± 0.2 |
| `c18_L1334_N0315` | 0.669 | 0.240 | – | – | – | – | -17.8 ± 1.8 | – | – | – | -91.9 ± 0.3 |
| `c19_L1334_N0315` | 0.790 | 0.400 | -3.2 ± 0.6 | -4.7 ± 0.2 | -0.6 ± 3.2 | -3.6 ± 0.8 | -8.7 ± 1.0 | – | -2.9 ± 3.3 | -3.9 ± 0.8 | -6.0 ± 1.0 |
| `c20_L1334_N0315` | 0.985 | 0.400 | -1.0 ± 0.5 | -6.7 ± 0.1 | -3.5 ± 2.4 | +4.5 ± 0.8 | -5.4 ± 1.3 | – | -26.3 ± 1.2 | +3.6 ± 0.4 | +442.5 ± 2.4 |
| `c21_L0480_N0188` | 1.303 | 0.400 | +6.2 ± 4.7 | +5.6 ± 0.4 | +17.4 ± 16.9 | +25.5 ± 3.6 | -4.0 ± 4.2 | – | -53.2 ± 4.3 | +49.4 ± 1.3 | +213.4 ± 3.3 |
| `c21_L1334_N0315` | 1.303 | 0.400 | +4.1 ± 0.6 | -9.3 ± 0.1 | -7.2 ± 2.9 | +21.6 ± 1.3 | -15.2 ± 1.6 | – | -55.1 ± 0.6 | +28.6 ± 0.3 | +1762.8 ± 4.5 |
| `c22_L1334_N0315` | 1.120 | 0.400 | -1.4 ± 0.6 | -14.2 ± 0.1 | -2.2 ± 2.9 | +15.0 ± 1.0 | -11.9 ± 1.5 | – | -39.1 ± 0.9 | +15.1 ± 0.4 | +806.8 ± 3.0 |
| `c23_L1334_N0315` | 0.875 | 0.400 | -0.5 ± 0.4 | -0.2 ± 0.1 | -2.2 ± 2.1 | -4.0 ± 0.6 | -5.3 ± 1.0 | – | -18.5 ± 1.6 | -3.8 ± 0.5 | +181.3 ± 1.8 |
| `c24_L1334_N0315` | 0.741 | 0.400 | – | – | – | – | -19.4 ± 1.3 | – | – | – | -58.6 ± 0.7 |
| `c25_L1334_N0315` | 0.972 | 0.400 | -1.5 ± 0.5 | -8.6 ± 0.1 | -2.4 ± 2.4 | +4.6 ± 0.8 | -7.4 ± 1.0 | – | -23.1 ± 1.3 | +3.2 ± 0.4 | +369.1 ± 2.2 |
| `c26_L0480_N0188` | 1.228 | 0.400 | +3.6 ± 3.6 | +6.3 ± 0.3 | -12.5 ± 12.0 | +23.8 ± 2.8 | -7.1 ± 3.8 | – | -49.4 ± 4.8 | +43.7 ± 1.3 | +196.9 ± 3.2 |
| `c26_L1334_N0315` | 1.228 | 0.400 | +3.9 ± 0.6 | -9.9 ± 0.1 | -6.5 ± 3.0 | +24.1 ± 1.2 | -19.7 ± 1.3 | – | -50.7 ± 0.7 | +20.2 ± 0.3 | +1373.0 ± 3.9 |

All offsets in per cent; ± is the lower bound of the error described above.

![X / X_c00 − 1 at fixed ν (top) and at fixed mass (bottom), z = 0, 752³ particles in 480 Mpc/h](universality_stats/curves_L0480_N0752.png)

![Offsets at fixed ν against σ8, with the predictions of the fits](universality_stats/offsets.png)

### The literature on the same bins, 200m

| run | b meas. | Tinker10 | f(ν) meas. | Tinker08 | c meas. | Diemer & Joyce 19 | Bhattacharya 13 | c ≥ 2 000 meas. | Diemer & Joyce 19 | Bhattacharya 13 |
|---|---|---|---|---|---|---|---|---|---|---|
| `c01_L0480_N0188` | +15.1 ± 14.5 | +0.0 | +0.7 ± 3.0 | +0.0 | -4.3 ± 1.9 | +0.3 | -0.0 | – | – | – |
| `c01_L0480_N0752` | -1.0 ± 0.9 | +0.0 | -3.0 ± 0.1 | -0.0 | -13.1 ± 0.1 | -4.2 | +2.2 | -5.8 ± 0.4 | -1.5 | +1.3 |
| `c01_L1334_N0315` | – | – | -14.0 ± 1.8 | +0.8 | – | – | – | – | – | – |
| `c02_L0480_N0188` | -6.2 ± 12.0 | +0.0 | -8.5 ± 2.5 | -0.1 | +14.7 ± 2.2 | +0.0 | -0.0 | – | – | – |
| `c02_L0480_N0752` | -2.3 ± 1.7 | +0.0 | +2.3 ± 0.2 | +0.0 | +13.9 ± 0.1 | +5.4 | -2.7 | +7.2 ± 0.4 | +2.6 | -1.8 |
| `c02_L1334_N0315` | -1.7 ± 2.4 | -0.1 | -6.0 ± 1.1 | +0.4 | +6.6 ± 0.8 | -0.9 | -0.9 | – | – | – |
| `c03_L1334_N0315` | -0.7 ± 2.0 | -0.1 | +0.7 ± 1.0 | +0.4 | +0.8 ± 0.6 | +1.6 | +0.0 | – | – | – |
| `c04_L1334_N0315` | -0.7 ± 3.2 | -0.1 | -6.1 ± 1.1 | +0.5 | +1.5 ± 0.9 | -2.0 | +0.0 | – | – | – |
| `c05_L1334_N0315` | – | – | -14.3 ± 1.4 | +0.7 | – | – | – | – | – | – |
| `c06_L0480_N0188` | -3.2 ± 10.9 | +0.0 | -5.5 ± 2.9 | -0.0 | +21.0 ± 2.3 | +7.5 | -0.0 | – | – | – |
| `c06_L1334_N0315` | -4.5 ± 2.2 | -0.1 | +0.7 ± 1.3 | +0.4 | +11.4 ± 0.8 | +5.7 | +0.0 | – | – | – |
| `c07_L0480_N0188` | -9.0 ± 8.2 | +0.0 | +0.4 ± 1.9 | -0.1 | -2.0 ± 1.3 | -2.7 | -0.0 | – | – | – |
| `c07_L1334_N0315` | +0.5 ± 2.3 | -0.1 | +0.6 ± 0.9 | +0.4 | +0.1 ± 0.6 | -1.9 | +0.0 | – | – | – |
| `c09_L1334_N0315` | -2.3 ± 5.6 | -0.1 | -8.2 ± 1.2 | +0.6 | +5.2 ± 1.5 | -1.8 | +0.0 | – | – | – |
| `c10_L0480_N0188` | -7.9 ± 8.9 | +0.0 | -1.5 ± 2.2 | -0.1 | +6.8 ± 1.6 | +2.4 | -0.0 | – | – | – |
| `c10_L0480_N0752` | -1.5 ± 1.2 | -0.0 | +1.6 ± 0.2 | +0.0 | +8.0 ± 0.1 | +3.0 | +0.0 | +4.0 ± 0.4 | +2.6 | -0.0 |
| `c10_L1334_N0315` | -2.6 ± 2.2 | -0.1 | +2.8 ± 1.2 | +0.4 | +1.1 ± 0.8 | +1.8 | +0.0 | – | – | – |
| `c11_L1334_N0315` | – | – | -10.0 ± 1.6 | +0.7 | – | – | – | – | – | – |
| `c12_L1334_N0315` | – | – | -56.4 ± 3.8 | +1.0 | – | – | – | – | – | – |
| `c13_L1334_N0315` | -1.8 ± 2.6 | -0.1 | +5.8 ± 1.0 | +0.4 | +12.2 ± 0.8 | +4.7 | +0.8 | – | – | – |
| `c14_L1334_N0315` | -6.6 ± 2.1 | -0.1 | +9.1 ± 1.3 | +0.4 | +14.8 ± 0.8 | +12.2 | +0.8 | – | – | – |
| `c15_L0480_N0188` | – | – | -16.3 ± 12.2 | +0.7 | – | – | – | – | – | – |
| `c15_L0480_N0752` | +0.8 ± 1.1 | +0.0 | -7.3 ± 0.2 | -0.1 | -23.9 ± 0.1 | -14.6 | +1.6 | -19.6 ± 1.9 | -9.4 | +0.0 |
| `c16_L1334_N0315` | – | – | -35.3 ± 2.9 | +1.0 | – | – | – | – | – | – |
| `c18_L1334_N0315` | – | – | -17.8 ± 1.8 | +0.8 | – | – | – | – | – | – |
| `c19_L1334_N0315` | -0.6 ± 3.2 | -0.1 | -8.7 ± 1.0 | +0.5 | -3.6 ± 0.8 | -7.3 | -0.8 | – | – | – |
| `c20_L1334_N0315` | -3.5 ± 2.4 | -0.1 | -5.4 ± 1.3 | +0.5 | +4.5 ± 0.8 | -0.8 | -0.9 | – | – | – |
| `c21_L0480_N0188` | +17.4 ± 16.9 | +0.0 | -4.0 ± 4.2 | -0.1 | +25.5 ± 3.6 | +10.1 | -0.0 | – | – | – |
| `c21_L1334_N0315` | -7.2 ± 2.9 | -0.1 | -15.2 ± 1.6 | +0.5 | +21.6 ± 1.3 | +7.1 | -0.9 | – | – | – |
| `c22_L1334_N0315` | -2.2 ± 2.9 | -0.1 | -11.9 ± 1.5 | +0.5 | +15.0 ± 1.0 | +6.2 | -0.9 | – | – | – |
| `c23_L1334_N0315` | -2.2 ± 2.1 | -0.1 | -5.3 ± 1.0 | +0.4 | -4.0 ± 0.6 | -6.5 | -0.9 | – | – | – |
| `c24_L1334_N0315` | – | – | -19.4 ± 1.3 | +0.7 | – | – | – | – | – | – |
| `c25_L1334_N0315` | -2.4 ± 2.4 | -0.1 | -7.4 ± 1.0 | +0.4 | +4.6 ± 0.8 | -0.7 | -0.9 | – | – | – |
| `c26_L0480_N0188` | -12.5 ± 12.0 | +0.0 | -7.1 ± 3.8 | -0.0 | +23.8 ± 2.8 | +10.4 | -0.0 | – | – | – |
| `c26_L1334_N0315` | -6.5 ± 3.0 | -0.1 | -19.7 ± 1.3 | +0.4 | +24.1 ± 1.2 | +6.6 | -0.9 | – | – | – |

Tinker10 and Tinker08 at 200m are functions of ν (and of z for Tinker08) alone, so their prediction at fixed ν and fixed z is zero by construction; the columns check that the mapping to c00 introduces nothing.

### Evolution at fixed ν in c00

Universality across cosmologies at fixed z is not universality in redshift; for c00 we compare each output with the lowest z at fixed ν.

| statistic | z | measured, per cent | prediction, per cent |
|---|---|---|---|
| b (fit_hm) | 2.00 | +1.5 ± 3.4 | tinker10 +0.0 |
| c = exp⟨ln c⟩ | 2.00 | -49.3 ± 0.1 | diemer19 -45.8, bhattacharya13 -63.3 |
| f(ν) of dn/dM | 2.00 | -17.1 ± 0.4 | tinker08 -23.9 |

### β^NL

From CHK12 (β^NL on the diagonal at ν ≈ 1, z = 0, 752³ in 480 Mpc/h, k = 0.498 h/Mpc: c00 0.50 ± 0.04, c02 0.08 ± 0.07, c10 0.54 ± 0.05).
β^NL is measured by Mead & Verde (2021, `MeadVerde_2021MNRAS.503.3095M`) in MultiDark at one cosmology and carried to others in ggah_mod by the rescaling of Angulo & White, which assumes it is a function of ν alone; CHK12 finds that it depends on Ω_m at fixed ν.

## What the literature expected

The statements below are from the abstracts of the papers (arXiv 1001.3162, 0803.2706, 1112.5479, 1809.07326) and from paper I for β^NL.

- **Large-scale bias.** Tinker et al. (2010) fit b(ν) to flat ΛCDM simulations with a scatter of about 6 per cent about their relation, and find that it evolves with redshift weakly, if at all. A bias universal in ν at the per cent level was therefore expected but not shown; our offsets at fixed ν are a tighter bound than their scatter.
- **Mass function.** Tinker et al. (2008) calibrate f(σ) to 5 per cent at z = 0 and conclude that it cannot be represented by a universal function at that accuracy: its amplitude falls by 20–50 per cent from z = 0 to 2.5 and its shape evolves. Despali et al. (2016) find the virial definition the most universal. A departure of a few per cent between cosmologies at fixed z, and a larger one in redshift, were expected.
- **Concentration.** Bhattacharya et al. (2013) write c as a function of ν whose slope is constant from z = 0 to 2, and state that the c–ν relation is not universal: it changes by about ±20 per cent when the cosmological parameters change. Their fitting formula carries only the growth factor, so colossus predicts no departure at z = 0. Diemer & Joyce (2019) make c a function of ν, of the effective slope of P(k) and of the effective exponent of linear growth, matching simulations to 5 per cent in scale-free and ΛCDM models; they predict a departure from universality wherever Ω_m, h or n_s change these.
- **β^NL.** Mead & Verde (2021) measure the beyond-linear bias in N-body simulations at one cosmology (MultiDark, as paper I uses it); the abstract says nothing of its dependence on cosmology, and paper I carries it to other cosmologies by the rescaling of Angulo & White, which assumes it depends on ν alone.

## Conclusions

For the runs of 752³ particles in 480 Mpc/h (c01, c02, c10, c15 against c00, z ≤ 3, 200m, at least 100 particles):

- **The large-scale bias is universal in ν.** b differs from c00 by -2.3 to +0.8 per cent at fixed ν, against -28.2 to +161.6 at fixed mass; P_hm / P_mm at k ≤ 0.1 h/Mpc by -1.4 to +0.0 per cent at fixed ν, against -29.9 to +193.5 at fixed mass. σ(M) carries the dependence on cosmology, as Tinker et al. (2010) assume, to a precision their 6 per cent scatter did not reach.
- **P_hm / P_mm is not universal on small scales.** At 0.3 < k ≤ 1 h/Mpc it differs by -27.5 to +9.0 per cent at fixed ν, against -47.5 to +597.3 at fixed mass, and at 1–3 h/Mpc by -34.2 to +11.7 per cent at fixed ν, against -50.0 to +825.4 at fixed mass: inside haloes the ratio depends on their profiles and on the size of a halo of given ν in Mpc/h, neither of which ν fixes.
- **The mass function is nearly universal between cosmologies, not in redshift.** f(ν) differs by -7.3 to +2.3 per cent at fixed ν, against -95.0 to +9.9 at fixed mass (virial: -12.6 to +5.0 per cent at fixed ν, against -95.7 to +14.3 at fixed mass); in c00 it changes by -17.1 ± 0.4 per cent from z = 0 to z = 2.00, against -23.9 for Tinker et al. (2008); both agree with that paper.
- **The concentration is not universal in ν.** In bins of at least 2 000 particles c differs by -19.6 to +7.2 per cent at fixed ν, against -30.4 to +17.2 at fixed mass; it depends on the amplitude as well as on Ω_m: c10, which differs from c00 only in A_s, departs by +4.0 ± 0.4 per cent, and c01 and c15, which share Ω_m = 0.24, by -5.8 ± 0.4 and -19.6 ± 1.9. Diemer & Joyce (2019) predict its sign in every run and a quarter to two thirds of its size (table above); the fit of Bhattacharya et al. (2013) predicts none, although their paper reports a ±20 per cent dependence on cosmology. In redshift c00 changes by -49.3 ± 0.1 per cent to z = 2.00, against -45.8 (Diemer & Joyce) and -63.3 (Bhattacharya).
- **β^NL is not universal in ν** (CHK12): it changes with Ω_m and not with A_s at fixed ν, which the rescaling of paper I does not capture.

None of these results contradicts the literature: universality of b in ν and its failure for c were reported, at lower precision, by the papers whose fits paper I uses. What is new is the precision of the test of b (per cent, from runs sharing their phases with c00) and the size of the departures of c and β^NL from universality at fixed ν, which an emulator in ν alone would miss.
The runs of 188³ particles are left out of these conclusions: their errors are larger and their f(ν) and c differ from the 752³ runs of the same cosmology by more than those errors, a dependence on resolution at 100–2 000 particles that CHK11 (R1) has to settle.

For the runs of 315³ particles in 1334 Mpc/h (16 cosmologies against c00 for b, 23 for f(ν), 0.07 ≤ z ≤ 1.11, 200m, haloes of 100 to 404 particles at the lower bin edge):

- **b is universal in ν within their errors.** b differs from c00 by -7.2 to +0.5 per cent at fixed ν, against -55.1 to +18.3 at fixed mass (χ² 78 for 262 bins); P_hm / P_mm at k ≤ 0.1 h/Mpc by -7.5 to +4.1 per cent at fixed ν, against -59.9 to +28.0 at fixed mass.
- **f(ν) departs most where σ8 is lowest.** It differs by -56.4 to +9.1 per cent at fixed ν, against -97.9 to +1762.8 at fixed mass; the three runs of lowest σ8 depart by -56.4 ± 3.8 per cent (c12, σ8 = 0.565), -35.3 ± 2.9 per cent (c16, σ8 = 0.587), -14.0 ± 1.8 per cent (c01, σ8 = 0.665). In those runs the bins of at least 100 particles lie at the highest ν, in the exponential tail where c00 has few haloes; the departure is not yet separated from the interpolation of the reference there.
- **c is not tested here.** It differs by -4.0 to +24.1 per cent at fixed ν, against -3.9 to +28.6 at fixed mass, in haloes of fewer than 2 000 particles, below the convergence of D30.

This is one iteration on the runs fetched so far; c00 of `L1334_N0315` is being run again from its initial conditions, and the page is written again with the same command when it and the other runs reach z = 0.
