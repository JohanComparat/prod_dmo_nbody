# Status of the runs on Kraken

This page gives the state of every run on Kraken at 2026-12-04 06:58:06: the frozen suite and the cancellation test C8.
`tools/status_page.py` writes it from `prod-dmo-nbody status --json` and the scheduler's queue, and every number quoted is in `docs/status.json`.
A run is `stale` when the ledger says it runs but its job has ended; the next job of the run resumes it.

## The frozen suite

| stage | runs | done | outputs done | core-h done | core-h predicted |
|---|---|---|---|---|---|
| planck | 17 | 0 | 40 / 2244 | 0 | 2.76e+07 |
| axial | 90 | 0 | 439 / 11880 | 0 | 6.93e+06 |
| corners | 144 | 10 | 1778 / 19008 | 5.21e+03 | 1.11e+07 |
| neutrinos | 27 | 2 | 392 / 3564 | 811 | 1.8e+06 |
| all | 278 | 12 | 2649 / 36696 | 6.02e+03 | 4.74e+07 |

### Runs started

| run | stage | state | outputs | jobs |
|---|---|---|---|---|
| `c00_L1334_N0315` | planck | failed | 40/132 | – |
| `c02_L1334_N0315` | axial | failed | 38/132 | – |
| `c03_L1334_N0315` | axial | failed | 36/132 | – |
| `c04_L1334_N0315` | axial | failed | 33/132 | – |
| `c05_L1334_N0315` | axial | failed | 32/132 | – |
| `c06_L1334_N0315` | axial | failed | 131/132 | 1876284 (waiting) |
| `c07_L1334_N0315` | axial | failed | 32/132 | – |
| `c08_L1334_N0315` | axial | failed | 30/132 | – |
| `c09_L1334_N0315` | axial | failed | 29/132 | – |
| `c10_L1334_N0315` | axial | failed | 32/132 | – |
| `c01_L1334_N0315` | axial | failed | 46/132 | – |
| `c19_L1334_N0315` | corners | done | 132/132 | – |
| `c20_L1334_N0315` | corners | done | 132/132 | – |
| `c21_L1334_N0315` | corners | done | 132/132 | – |
| `c22_L1334_N0315` | corners | done | 132/132 | – |
| `c23_L1334_N0315` | corners | done | 132/132 | – |
| `c24_L1334_N0315` | corners | done | 132/132 | – |
| `c25_L1334_N0315` | corners | done | 132/132 | 1882943 (waiting) |
| `c26_L1334_N0315` | corners | done | 132/132 | – |
| `c11_L1334_N0315` | corners | failed | 30/132 | – |
| `c12_L1334_N0315` | corners | failed | 26/132 | – |
| `c13_L1334_N0315` | corners | failed | 131/132 | 1876481 (waiting) |
| `c14_L1334_N0315` | corners | done | 132/132 | – |
| `c15_L1334_N0315` | corners | failed | 131/132 | 1876559 (waiting) |
| `c16_L1334_N0315` | corners | failed | 130/132 | – |
| `c17_L1334_N0315` | corners | failed | 10/132 | – |
| `c18_L1334_N0315` | corners | done | 132/132 | – |
| `c00_L1334_N0315_pkd000` | neutrinos | done | 132/132 | – |
| `c00_L1334_N0315_pkd006` | neutrinos | done | 132/132 | – |
| `c00_L1334_N0315_pkd030` | neutrinos | failed-gate | 128/132 | – |

### Runs by geometry

| geometry | runs | done | failed | failed-gate | not started | core-h predicted |
|---|---|---|---|---|---|---|
| `L1334_N0315` | 30 | 12 | 17 | 1 | 0 | 1.55e+04 |
| `L2034_N0405` | 30 | 0 | 0 | 0 | 30 | 3.14e+04 |
| `L3103_N0512` | 30 | 0 | 0 | 0 | 30 | 6.02e+04 |
| `L1060_N1008` | 30 | 0 | 0 | 0 | 30 | 7.49e+05 |
| `L0842_N1225` | 30 | 0 | 0 | 0 | 30 | 1.51e+06 |
| `L0644_N1372` | 30 | 0 | 0 | 0 | 30 | 2.37e+06 |
| `L0492_N1568` | 30 | 0 | 0 | 0 | 30 | 3.96e+06 |
| `L0369_N1701` | 30 | 0 | 0 | 0 | 30 | 5.6e+06 |
| `L0252_N1701` | 30 | 0 | 0 | 0 | 30 | 6.23e+06 |
| `L2713_N1875` | 1 | 0 | 0 | 0 | 1 | 1.5e+05 |
| `L4917_N2560` | 1 | 0 | 0 | 0 | 1 | 3.53e+05 |
| `L1679_N3584` | 1 | 0 | 0 | 0 | 1 | 1.43e+06 |
| `L0252_N3402` | 1 | 0 | 0 | 0 | 1 | 2.03e+06 |
| `L1309_N4320` | 1 | 0 | 0 | 0 | 1 | 2.82e+06 |
| `L1000_N4800` | 1 | 0 | 0 | 0 | 1 | 4.3e+06 |
| `L0765_N5376` | 1 | 0 | 0 | 0 | 1 | 6.7e+06 |
| `L0574_N5760` | 1 | 0 | 0 | 0 | 1 | 9.1e+06 |

## The cancellation test C8 (480 Mpc/h, 188³ and 752³)

14 of 20 runs are done.

| run | stage | state | outputs | jobs |
|---|---|---|---|---|
| `c00_L0480_N0188` | planck | done | 9/9 | – |
| `c00_L0480_N0752` | planck | done | 9/9 | – |
| `c01_L0480_N0188` | axial | done | 9/9 | – |
| `c01_L0480_N0752` | axial | done | 9/9 | – |
| `c02_L0480_N0188` | axial | done | 9/9 | – |
| `c02_L0480_N0752` | axial | done | 9/9 | – |
| `c04_L0480_N0188` | axial | not started | 0/9 | – |
| `c04_L0480_N0752` | axial | failed | 8/9 | 1876594 (waiting) |
| `c06_L0480_N0188` | axial | done | 9/9 | – |
| `c06_L0480_N0752` | axial | failed | 2/9 | 1876589 (waiting) |
| `c07_L0480_N0188` | axial | done | 9/9 | – |
| `c07_L0480_N0752` | axial | failed | 2/9 | 1876592 (waiting) |
| `c10_L0480_N0188` | axial | done | 9/9 | – |
| `c10_L0480_N0752` | axial | done | 9/9 | – |
| `c15_L0480_N0188` | axial | done | 9/9 | – |
| `c15_L0480_N0752` | axial | done | 9/9 | – |
| `c21_L0480_N0188` | axial | done | 9/9 | – |
| `c21_L0480_N0752` | axial | failed | 2/9 | 1878394 (waiting) |
| `c26_L0480_N0188` | axial | done | 9/9 | – |
| `c26_L0480_N0752` | axial | failed | 2/9 | 1879212 (waiting) |

The results of C8 are in `validation/c8_L0480` and `validation/c8_blind`; the failures and their causes are dated in `CONTINUE.md`.
