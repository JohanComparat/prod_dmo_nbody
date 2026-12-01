# Status of the runs on Kraken

This page gives the state of every run on Kraken at 2026-12-01 10:32:50: the frozen suite and the cancellation test C8.
`tools/status_page.py` writes it from `prod-dmo-nbody status --json` and the scheduler's queue, and every number quoted is in `docs/status.json`.
A run is `stale` when the ledger says it runs but its job has ended; the next job of the run resumes it.

## The frozen suite

| stage | runs | done | outputs done | core-h done | core-h predicted |
|---|---|---|---|---|---|
| planck | 17 | 0 | 22 / 2244 | 0 | 2.76e+07 |
| axial | 90 | 0 | 0 / 11880 | 0 | 6.93e+06 |
| corners | 144 | 0 | 0 / 19008 | 0 | 1.11e+07 |
| neutrinos | 27 | 2 | 392 / 3564 | 811 | 1.8e+06 |
| all | 278 | 2 | 414 / 36696 | 811 | 4.74e+07 |

### Runs started

| run | stage | state | outputs | jobs |
|---|---|---|---|---|
| `c00_L1334_N0315` | planck | failed | 22/132 | – |
| `c00_L1334_N0315_pkd000` | neutrinos | done | 132/132 | – |
| `c00_L1334_N0315_pkd006` | neutrinos | done | 132/132 | – |
| `c00_L1334_N0315_pkd030` | neutrinos | failed-gate | 128/132 | – |

### Runs by geometry

| geometry | runs | done | failed | failed-gate | not started | core-h predicted |
|---|---|---|---|---|---|---|
| `L1334_N0315` | 30 | 2 | 1 | 1 | 26 | 1.55e+04 |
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
| `c06_L0480_N0752` | axial | running | 2/9 | 1842486 (running), 1842487 (waiting) |
| `c07_L0480_N0188` | axial | done | 9/9 | – |
| `c07_L0480_N0752` | axial | failed | 2/9 | 1842489 (waiting), 1842491 (waiting) |
| `c10_L0480_N0188` | axial | done | 9/9 | – |
| `c10_L0480_N0752` | axial | done | 9/9 | – |
| `c15_L0480_N0188` | axial | done | 9/9 | – |
| `c15_L0480_N0752` | axial | done | 9/9 | – |
| `c21_L0480_N0188` | axial | done | 9/9 | – |
| `c21_L0480_N0752` | axial | not started | 0/9 | 1842583 (waiting), 1842585 (waiting) |
| `c26_L0480_N0188` | axial | done | 9/9 | – |
| `c26_L0480_N0752` | axial | not started | 0/9 | 1842492 (waiting), 1842582 (waiting) |

The results of C8 are in `validation/c8_L0480` and `validation/c8_blind`; the failures and their causes are dated in `CONTINUE.md`.
