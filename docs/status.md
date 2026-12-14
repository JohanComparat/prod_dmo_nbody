# Status of the runs on Kraken

This page gives the state of every run on Kraken at 2026-12-14 20:34:01: the frozen suite and the cancellation test C8.
`tools/status_page.py` writes it from `prod-dmo-nbody status --json` and the scheduler's queue, and every number quoted is in `docs/status.json`.
A run is `stale` when the ledger says it runs but its job has ended; the next job of the run resumes it.

## The frozen suite

| stage | runs | done | outputs done | core-h done | core-h predicted |
|---|---|---|---|---|---|
| planck | 18 | 1 | 180 / 2376 | 529 | 2.77e+07 |
| axial | 64 | 10 | 1320 / 8448 | 5.29e+03 | 5.09e+06 |
| corners | 160 | 16 | 2112 / 21120 | 8.46e+03 | 1.36e+07 |
| neutrinos | 30 | 3 | 495 / 3960 | 1.22e+03 | 2.18e+06 |
| all | 272 | 30 | 4107 / 35904 | 1.55e+04 | 4.86e+07 |

### Runs started

| run | stage | state | outputs | jobs |
|---|---|---|---|---|
| `c00_L1334_N0315` | planck | done | 132/132 | – |
| `c00_L2713_N1875` | planck | in progress | 48/132 | 1965028 (waiting) |
| `c02_L1334_N0315` | axial | done | 132/132 | – |
| `c03_L1334_N0315` | axial | done | 132/132 | – |
| `c04_L1334_N0315` | axial | done | 132/132 | – |
| `c05_L1334_N0315` | axial | done | 132/132 | – |
| `c06_L1334_N0315` | axial | done | 132/132 | – |
| `c07_L1334_N0315` | axial | done | 132/132 | – |
| `c08_L1334_N0315` | axial | done | 132/132 | – |
| `c09_L1334_N0315` | axial | done | 132/132 | – |
| `c10_L1334_N0315` | axial | done | 132/132 | – |
| `c01_L1334_N0315` | axial | done | 132/132 | – |
| `c19_L1334_N0315` | corners | done | 132/132 | – |
| `c20_L1334_N0315` | corners | done | 132/132 | – |
| `c21_L1334_N0315` | corners | done | 132/132 | – |
| `c22_L1334_N0315` | corners | done | 132/132 | – |
| `c23_L1334_N0315` | corners | done | 132/132 | – |
| `c24_L1334_N0315` | corners | done | 132/132 | – |
| `c25_L1334_N0315` | corners | done | 132/132 | – |
| `c26_L1334_N0315` | corners | done | 132/132 | – |
| `c11_L1334_N0315` | corners | done | 132/132 | – |
| `c12_L1334_N0315` | corners | done | 132/132 | – |
| `c13_L1334_N0315` | corners | done | 132/132 | – |
| `c14_L1334_N0315` | corners | done | 132/132 | – |
| `c15_L1334_N0315` | corners | done | 132/132 | – |
| `c16_L1334_N0315` | corners | done | 132/132 | – |
| `c17_L1334_N0315` | corners | done | 132/132 | – |
| `c18_L1334_N0315` | corners | done | 132/132 | – |
| `c00_L1334_N0315_pkd000` | neutrinos | done | 132/132 | – |
| `c00_L1334_N0315_pkd006` | neutrinos | done | 132/132 | – |
| `c00_L1334_N0315_pkd030` | neutrinos | done | 132/132 | – |
| `c00_L1060_N1008_pkd000` | neutrinos | in progress | 55/132 | 229728 (waiting) |
| `c00_L1060_N1008_pkd006` | neutrinos | failed | 22/132 | – |
| `c00_L1060_N1008_pkd030` | neutrinos | failed | 22/132 | – |

### Runs by geometry

| geometry | runs | done | failed | in progress | not started | core-h predicted |
|---|---|---|---|---|---|---|
| `L1334_N0315` | 30 | 30 | 0 | 0 | 0 | 1.55e+04 |
| `L1334_N0686` | 26 | 0 | 0 | 0 | 26 | 1.72e+05 |
| `L2034_N0875` | 26 | 0 | 0 | 0 | 26 | 3.4e+05 |
| `L1060_N1008` | 26 | 0 | 2 | 1 | 23 | 6.48e+05 |
| `L3103_N1120` | 26 | 0 | 0 | 0 | 26 | 6.79e+05 |
| `L0390_N1225` | 26 | 0 | 0 | 0 | 26 | 1.63e+06 |
| `L0298_N1372` | 26 | 0 | 0 | 0 | 26 | 2.55e+06 |
| `L0228_N1568` | 26 | 0 | 0 | 0 | 26 | 4.26e+06 |
| `L0252_N1701` | 26 | 0 | 0 | 0 | 26 | 5.39e+06 |
| `L0171_N1701` | 26 | 0 | 0 | 0 | 26 | 6.03e+06 |
| `L2713_N1875` | 1 | 0 | 0 | 1 | 0 | 1.5e+05 |
| `L4917_N2560` | 1 | 0 | 0 | 0 | 1 | 3.53e+05 |
| `L1679_N3584` | 1 | 0 | 0 | 0 | 1 | 1.43e+06 |
| `L0252_N3402` | 1 | 0 | 0 | 0 | 1 | 2.03e+06 |
| `L1309_N4320` | 1 | 0 | 0 | 0 | 1 | 2.82e+06 |
| `L1000_N4800` | 1 | 0 | 0 | 0 | 1 | 4.3e+06 |
| `L0765_N5376` | 1 | 0 | 0 | 0 | 1 | 6.7e+06 |
| `L0574_N5760` | 1 | 0 | 0 | 0 | 1 | 9.1e+06 |

## The cancellation test C8 (480 Mpc/h, 188³ and 752³)

46 of 74 runs are done.

| run | stage | state | outputs | jobs |
|---|---|---|---|---|
| `c00_L0240_N0188` | planck | not started | 0/9 | – |
| `c00_L0240_N0752` | planck | done | 9/9 | – |
| `c00_L0480_N0188` | planck | done | 9/9 | – |
| `c00_L0480_N0752` | planck | done | 9/9 | – |
| `c01_L0240_N0188` | axial | not started | 0/9 | – |
| `c01_L0240_N0752` | axial | done | 9/9 | – |
| `c01_L0480_N0188` | axial | done | 9/9 | – |
| `c01_L0480_N0752` | axial | done | 9/9 | – |
| `c02_L0240_N0188` | axial | not started | 0/9 | – |
| `c02_L0240_N0752` | axial | done | 9/9 | – |
| `c02_L0480_N0188` | axial | done | 9/9 | – |
| `c02_L0480_N0752` | axial | done | 9/9 | – |
| `c03_L0240_N0188` | axial | not started | 0/9 | – |
| `c03_L0240_N0752` | axial | done | 9/9 | – |
| `c04_L0240_N0188` | axial | not started | 0/9 | – |
| `c04_L0240_N0752` | axial | done | 9/9 | – |
| `c04_L0480_N0188` | axial | not started | 0/9 | – |
| `c04_L0480_N0752` | axial | done | 9/9 | – |
| `c05_L0240_N0188` | axial | not started | 0/9 | – |
| `c05_L0240_N0752` | axial | done | 9/9 | – |
| `c06_L0240_N0188` | axial | not started | 0/9 | – |
| `c06_L0240_N0752` | axial | done | 9/9 | – |
| `c06_L0480_N0188` | axial | done | 9/9 | – |
| `c06_L0480_N0752` | axial | done | 9/9 | – |
| `c07_L0240_N0188` | axial | not started | 0/9 | – |
| `c07_L0240_N0752` | axial | done | 9/9 | – |
| `c07_L0480_N0188` | axial | done | 9/9 | – |
| `c07_L0480_N0752` | axial | done | 9/9 | – |
| `c08_L0240_N0188` | axial | not started | 0/9 | – |
| `c08_L0240_N0752` | axial | done | 9/9 | – |
| `c09_L0240_N0188` | axial | not started | 0/9 | – |
| `c09_L0240_N0752` | axial | done | 9/9 | – |
| `c10_L0240_N0188` | axial | not started | 0/9 | – |
| `c10_L0240_N0752` | axial | done | 9/9 | – |
| `c10_L0480_N0188` | axial | done | 9/9 | – |
| `c10_L0480_N0752` | axial | done | 9/9 | – |
| `c11_L0240_N0188` | axial | not started | 0/9 | – |
| `c11_L0240_N0752` | axial | done | 9/9 | – |
| `c12_L0240_N0188` | axial | not started | 0/9 | – |
| `c12_L0240_N0752` | axial | done | 9/9 | – |
| `c13_L0240_N0188` | axial | not started | 0/9 | – |
| `c13_L0240_N0752` | axial | done | 9/9 | – |
| `c14_L0240_N0188` | axial | not started | 0/9 | – |
| `c14_L0240_N0752` | axial | done | 9/9 | – |
| `c15_L0240_N0188` | axial | not started | 0/9 | – |
| `c15_L0240_N0752` | axial | done | 9/9 | – |
| `c15_L0480_N0188` | axial | done | 9/9 | – |
| `c15_L0480_N0752` | axial | done | 9/9 | – |
| `c16_L0240_N0188` | axial | not started | 0/9 | – |
| `c16_L0240_N0752` | axial | done | 9/9 | – |
| `c17_L0240_N0188` | axial | not started | 0/9 | – |
| `c17_L0240_N0752` | axial | done | 9/9 | – |
| `c18_L0240_N0188` | axial | not started | 0/9 | – |
| `c18_L0240_N0752` | axial | done | 9/9 | – |
| `c19_L0240_N0188` | axial | not started | 0/9 | – |
| `c19_L0240_N0752` | axial | done | 9/9 | – |
| `c20_L0240_N0188` | axial | not started | 0/9 | – |
| `c20_L0240_N0752` | axial | done | 9/9 | – |
| `c21_L0240_N0188` | axial | not started | 0/9 | – |
| `c21_L0240_N0752` | axial | done | 9/9 | – |
| `c21_L0480_N0188` | axial | done | 9/9 | – |
| `c21_L0480_N0752` | axial | done | 9/9 | – |
| `c22_L0240_N0188` | axial | not started | 0/9 | – |
| `c22_L0240_N0752` | axial | done | 9/9 | – |
| `c23_L0240_N0188` | axial | not started | 0/9 | – |
| `c23_L0240_N0752` | axial | done | 9/9 | – |
| `c24_L0240_N0188` | axial | not started | 0/9 | – |
| `c24_L0240_N0752` | axial | done | 9/9 | – |
| `c25_L0240_N0188` | axial | not started | 0/9 | – |
| `c25_L0240_N0752` | axial | done | 9/9 | – |
| `c26_L0240_N0188` | axial | not started | 0/9 | – |
| `c26_L0240_N0752` | axial | done | 9/9 | – |
| `c26_L0480_N0188` | axial | done | 9/9 | – |
| `c26_L0480_N0752` | axial | done | 9/9 | – |

The results of C8 are in `validation/c8_L0480` and `validation/c8_blind`; the failures and their causes are dated in `CONTINUE.md`.
