# Status of the runs on Kraken

This page gives the state of every run on Kraken at 2026-12-02 06:53:59: the frozen suite and the cancellation test C8.
`tools/status_page.py` writes it from `prod-dmo-nbody status --json` and the scheduler's queue, and every number quoted is in `docs/status.json`.
A run is `stale` when the ledger says it runs but its job has ended; the next job of the run resumes it.

## The frozen suite

| stage | runs | done | outputs done | core-h done | core-h predicted |
|---|---|---|---|---|---|
| planck | 17 | 0 | 40 / 2244 | 0 | 2.76e+07 |
| axial | 90 | 0 | 339 / 11880 | 0 | 6.93e+06 |
| corners | 144 | 0 | 1346 / 19008 | 0 | 1.11e+07 |
| neutrinos | 27 | 2 | 392 / 3564 | 811 | 1.8e+06 |
| all | 278 | 2 | 2117 / 36696 | 811 | 4.74e+07 |

### Runs started

| run | stage | state | outputs | jobs |
|---|---|---|---|---|
| `c00_L1334_N0315` | planck | failed | 40/132 | – |
| `c02_L1334_N0315` | axial | in progress | 38/132 | – |
| `c03_L1334_N0315` | axial | failed | 36/132 | – |
| `c04_L1334_N0315` | axial | stale | 33/132 | – |
| `c05_L1334_N0315` | axial | failed | 32/132 | – |
| `c06_L1334_N0315` | axial | failed | 31/132 | – |
| `c07_L1334_N0315` | axial | failed | 32/132 | – |
| `c08_L1334_N0315` | axial | failed | 30/132 | – |
| `c09_L1334_N0315` | axial | failed | 29/132 | – |
| `c10_L1334_N0315` | axial | failed | 32/132 | – |
| `c01_L1334_N0315` | axial | in progress | 46/132 | – |
| `c19_L1334_N0315` | corners | in progress | 120/132 | – |
| `c20_L1334_N0315` | corners | in progress | 122/132 | – |
| `c21_L1334_N0315` | corners | in progress | 112/132 | – |
| `c22_L1334_N0315` | corners | in progress | 115/132 | – |
| `c23_L1334_N0315` | corners | in progress | 120/132 | – |
| `c24_L1334_N0315` | corners | in progress | 121/132 | – |
| `c25_L1334_N0315` | corners | in progress | 116/132 | – |
| `c26_L1334_N0315` | corners | in progress | 113/132 | – |
| `c11_L1334_N0315` | corners | stale | 30/132 | – |
| `c12_L1334_N0315` | corners | failed | 26/132 | – |
| `c13_L1334_N0315` | corners | failed | 23/132 | – |
| `c14_L1334_N0315` | corners | in progress | 88/132 | – |
| `c15_L1334_N0315` | corners | failed | 13/132 | – |
| `c16_L1334_N0315` | corners | in progress | 96/132 | – |
| `c17_L1334_N0315` | corners | failed | 10/132 | – |
| `c18_L1334_N0315` | corners | in progress | 121/132 | – |
| `c00_L1334_N0315_pkd000` | neutrinos | done | 132/132 | – |
| `c00_L1334_N0315_pkd006` | neutrinos | done | 132/132 | – |
| `c00_L1334_N0315_pkd030` | neutrinos | failed-gate | 128/132 | – |

### Runs by geometry

| geometry | runs | done | failed | failed-gate | in progress | not started | stale | core-h predicted |
|---|---|---|---|---|---|---|---|---|
| `L1334_N0315` | 30 | 2 | 12 | 1 | 13 | 0 | 2 | 1.55e+04 |
| `L2034_N0405` | 30 | 0 | 0 | 0 | 0 | 30 | 0 | 3.14e+04 |
| `L3103_N0512` | 30 | 0 | 0 | 0 | 0 | 30 | 0 | 6.02e+04 |
| `L1060_N1008` | 30 | 0 | 0 | 0 | 0 | 30 | 0 | 7.49e+05 |
| `L0842_N1225` | 30 | 0 | 0 | 0 | 0 | 30 | 0 | 1.51e+06 |
| `L0644_N1372` | 30 | 0 | 0 | 0 | 0 | 30 | 0 | 2.37e+06 |
| `L0492_N1568` | 30 | 0 | 0 | 0 | 0 | 30 | 0 | 3.96e+06 |
| `L0369_N1701` | 30 | 0 | 0 | 0 | 0 | 30 | 0 | 5.6e+06 |
| `L0252_N1701` | 30 | 0 | 0 | 0 | 0 | 30 | 0 | 6.23e+06 |
| `L2713_N1875` | 1 | 0 | 0 | 0 | 0 | 1 | 0 | 1.5e+05 |
| `L4917_N2560` | 1 | 0 | 0 | 0 | 0 | 1 | 0 | 3.53e+05 |
| `L1679_N3584` | 1 | 0 | 0 | 0 | 0 | 1 | 0 | 1.43e+06 |
| `L0252_N3402` | 1 | 0 | 0 | 0 | 0 | 1 | 0 | 2.03e+06 |
| `L1309_N4320` | 1 | 0 | 0 | 0 | 0 | 1 | 0 | 2.82e+06 |
| `L1000_N4800` | 1 | 0 | 0 | 0 | 0 | 1 | 0 | 4.3e+06 |
| `L0765_N5376` | 1 | 0 | 0 | 0 | 0 | 1 | 0 | 6.7e+06 |
| `L0574_N5760` | 1 | 0 | 0 | 0 | 0 | 1 | 0 | 9.1e+06 |

## The cancellation test C8 (480 Mpc/h, 188³ and 752³)

14 of 18 runs are done.

| run | stage | state | outputs | jobs |
|---|---|---|---|---|
| `c00_L0480_N0188` | planck | done | 9/9 | – |
| `c00_L0480_N0752` | planck | done | 9/9 | – |
| `c01_L0480_N0188` | axial | done | 9/9 | – |
| `c01_L0480_N0752` | axial | done | 9/9 | – |
| `c02_L0480_N0188` | axial | done | 9/9 | – |
| `c02_L0480_N0752` | axial | done | 9/9 | – |
| `c06_L0480_N0188` | axial | done | 9/9 | – |
| `c06_L0480_N0752` | axial | failed | 2/9 | 1842487 (waiting) |
| `c07_L0480_N0188` | axial | done | 9/9 | – |
| `c07_L0480_N0752` | axial | failed | 2/9 | 1842491 (waiting) |
| `c10_L0480_N0188` | axial | done | 9/9 | – |
| `c10_L0480_N0752` | axial | done | 9/9 | – |
| `c15_L0480_N0188` | axial | done | 9/9 | – |
| `c15_L0480_N0752` | axial | done | 9/9 | – |
| `c21_L0480_N0188` | axial | done | 9/9 | – |
| `c21_L0480_N0752` | axial | stale | 2/9 | 1842585 (waiting) |
| `c26_L0480_N0188` | axial | done | 9/9 | – |
| `c26_L0480_N0752` | axial | stale | 2/9 | 1842582 (waiting) |

The results of C8 are in `validation/c8_L0480` and `validation/c8_blind`; the failures and their causes are dated in `CONTINUE.md`.
