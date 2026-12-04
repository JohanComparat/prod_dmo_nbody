# Status of the runs on Kraken

This page gives the state of every run on Kraken at 2026-12-04 20:33:47: the frozen suite and the cancellation test C8.
`tools/status_page.py` writes it from `prod-dmo-nbody status --json` and the scheduler's queue, and every number quoted is in `docs/status.json`.
A run is `stale` when the ledger says it runs but its job has ended; the next job of the run resumes it.

## The frozen suite

| stage | runs | done | outputs done | core-h done | core-h predicted |
|---|---|---|---|---|---|
| planck | 17 | 0 | 112 / 2244 | 0 | 2.76e+07 |
| axial | 90 | 8 | 1282 / 11880 | 4.23e+03 | 6.93e+06 |
| corners | 144 | 12 | 1989 / 19008 | 6.3e+03 | 1.11e+07 |
| neutrinos | 27 | 0 | 0 / 3564 | 0 | 1.8e+06 |
| all | 278 | 20 | 3383 / 36696 | 1.05e+04 | 4.74e+07 |

### Runs started

| run | stage | state | outputs | jobs |
|---|---|---|---|---|
| `c00_L1334_N0315` | planck | running | 112/132 | 1921472 (running), 1921473 (waiting) |
| `c02_L1334_N0315` | axial | done | 132/132 | – |
| `c03_L1334_N0315` | axial | done | 132/132 | – |
| `c04_L1334_N0315` | axial | done | 132/132 | – |
| `c05_L1334_N0315` | axial | done | 132/132 | – |
| `c06_L1334_N0315` | axial | failed | 132/132 | 1920172 (waiting) |
| `c07_L1334_N0315` | axial | done | 132/132 | – |
| `c08_L1334_N0315` | axial | running | 94/132 | 1921475 (running), 1921477 (waiting) |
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
| `c13_L1334_N0315` | corners | failed | 132/132 | 1920434 (waiting) |
| `c14_L1334_N0315` | corners | done | 132/132 | – |
| `c15_L1334_N0315` | corners | failed | 132/132 | 1920436 (waiting) |
| `c16_L1334_N0315` | corners | running | 130/132 | 1928070 (running), 1928071 (waiting) |
| `c17_L1334_N0315` | corners | running | 11/132 | 1928072 (running), 1928138 (waiting) |
| `c18_L1334_N0315` | corners | done | 132/132 | – |

### Runs by geometry

| geometry | runs | done | failed | not started | running | core-h predicted |
|---|---|---|---|---|---|---|
| `L1334_N0315` | 30 | 20 | 3 | 3 | 4 | 1.55e+04 |
| `L2034_N0405` | 30 | 0 | 0 | 30 | 0 | 3.14e+04 |
| `L3103_N0512` | 30 | 0 | 0 | 30 | 0 | 6.02e+04 |
| `L1060_N1008` | 30 | 0 | 0 | 30 | 0 | 7.49e+05 |
| `L0842_N1225` | 30 | 0 | 0 | 30 | 0 | 1.51e+06 |
| `L0644_N1372` | 30 | 0 | 0 | 30 | 0 | 2.37e+06 |
| `L0492_N1568` | 30 | 0 | 0 | 30 | 0 | 3.96e+06 |
| `L0369_N1701` | 30 | 0 | 0 | 30 | 0 | 5.6e+06 |
| `L0252_N1701` | 30 | 0 | 0 | 30 | 0 | 6.23e+06 |
| `L2713_N1875` | 1 | 0 | 0 | 1 | 0 | 1.5e+05 |
| `L4917_N2560` | 1 | 0 | 0 | 1 | 0 | 3.53e+05 |
| `L1679_N3584` | 1 | 0 | 0 | 1 | 0 | 1.43e+06 |
| `L0252_N3402` | 1 | 0 | 0 | 1 | 0 | 2.03e+06 |
| `L1309_N4320` | 1 | 0 | 0 | 1 | 0 | 2.82e+06 |
| `L1000_N4800` | 1 | 0 | 0 | 1 | 0 | 4.3e+06 |
| `L0765_N5376` | 1 | 0 | 0 | 1 | 0 | 6.7e+06 |
| `L0574_N5760` | 1 | 0 | 0 | 1 | 0 | 9.1e+06 |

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
| `c04_L0480_N0752` | axial | failed | 8/9 | 1920559 (waiting) |
| `c06_L0480_N0188` | axial | done | 9/9 | – |
| `c06_L0480_N0752` | axial | running | 4/9 | 1920511 (running), 1920512 (waiting) |
| `c07_L0480_N0188` | axial | done | 9/9 | – |
| `c07_L0480_N0752` | axial | running | 2/9 | 1928139 (running), 1928140 (waiting) |
| `c10_L0480_N0188` | axial | done | 9/9 | – |
| `c10_L0480_N0752` | axial | done | 9/9 | – |
| `c15_L0480_N0188` | axial | done | 9/9 | – |
| `c15_L0480_N0752` | axial | done | 9/9 | – |
| `c21_L0480_N0188` | axial | done | 9/9 | – |
| `c21_L0480_N0752` | axial | running | 2/9 | 1921569 (running), 1921570 (waiting) |
| `c26_L0480_N0188` | axial | done | 9/9 | – |
| `c26_L0480_N0752` | axial | running | 2/9 | 1928727 (running), 1928728 (waiting) |

The results of C8 are in `validation/c8_L0480` and `validation/c8_blind`; the failures and their causes are dated in `CONTINUE.md`.
