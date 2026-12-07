# Status of the runs on Kraken

This page gives the state of every run on Kraken at 2026-12-06 20:52:38: the frozen suite and the cancellation test C8.
`tools/status_page.py` writes it from `prod-dmo-nbody status --json` and the scheduler's queue, and every number quoted is in `docs/status.json`.
A run is `stale` when the ledger says it runs but its job has ended; the next job of the run resumes it.

## The frozen suite

| stage | runs | done | outputs done | core-h done | core-h predicted |
|---|---|---|---|---|---|
| planck | 17 | 1 | 132 / 2244 | 529 | 2.76e+07 |
| axial | 90 | 9 | 1320 / 11880 | 4.76e+03 | 6.93e+06 |
| corners | 144 | 14 | 2112 / 19008 | 7.38e+03 | 1.11e+07 |
| neutrinos | 27 | 0 | 0 / 3564 | 0 | 1.8e+06 |
| all | 278 | 24 | 3564 / 36696 | 1.27e+04 | 4.74e+07 |

### Runs started

| run | stage | state | outputs | jobs |
|---|---|---|---|---|
| `c00_L1334_N0315` | planck | done | 132/132 | – |
| `c02_L1334_N0315` | axial | done | 132/132 | – |
| `c03_L1334_N0315` | axial | done | 132/132 | – |
| `c04_L1334_N0315` | axial | done | 132/132 | – |
| `c05_L1334_N0315` | axial | done | 132/132 | – |
| `c06_L1334_N0315` | axial | failed | 132/132 | 1920172 (waiting) |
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
| `c13_L1334_N0315` | corners | failed | 132/132 | 1920434 (waiting) |
| `c14_L1334_N0315` | corners | done | 132/132 | – |
| `c15_L1334_N0315` | corners | failed | 132/132 | 1920436 (waiting) |
| `c16_L1334_N0315` | corners | done | 132/132 | – |
| `c17_L1334_N0315` | corners | done | 132/132 | – |
| `c18_L1334_N0315` | corners | done | 132/132 | – |

### Runs by geometry

| geometry | runs | done | failed | not started | core-h predicted |
|---|---|---|---|---|---|
| `L1334_N0315` | 30 | 24 | 3 | 3 | 1.55e+04 |
| `L2034_N0405` | 30 | 0 | 0 | 30 | 3.14e+04 |
| `L3103_N0512` | 30 | 0 | 0 | 30 | 6.02e+04 |
| `L1060_N1008` | 30 | 0 | 0 | 30 | 7.49e+05 |
| `L0842_N1225` | 30 | 0 | 0 | 30 | 1.51e+06 |
| `L0644_N1372` | 30 | 0 | 0 | 30 | 2.37e+06 |
| `L0492_N1568` | 30 | 0 | 0 | 30 | 3.96e+06 |
| `L0369_N1701` | 30 | 0 | 0 | 30 | 5.6e+06 |
| `L0252_N1701` | 30 | 0 | 0 | 30 | 6.23e+06 |
| `L2713_N1875` | 1 | 0 | 0 | 1 | 1.5e+05 |
| `L4917_N2560` | 1 | 0 | 0 | 1 | 3.53e+05 |
| `L1679_N3584` | 1 | 0 | 0 | 1 | 1.43e+06 |
| `L0252_N3402` | 1 | 0 | 0 | 1 | 2.03e+06 |
| `L1309_N4320` | 1 | 0 | 0 | 1 | 2.82e+06 |
| `L1000_N4800` | 1 | 0 | 0 | 1 | 4.3e+06 |
| `L0765_N5376` | 1 | 0 | 0 | 1 | 6.7e+06 |
| `L0574_N5760` | 1 | 0 | 0 | 1 | 9.1e+06 |

## The cancellation test C8 (480 Mpc/h, 188³ and 752³)

23 of 74 runs are done.

| run | stage | state | outputs | jobs |
|---|---|---|---|---|
| `c00_L0240_N0188` | planck | not started | 0/9 | – |
| `c00_L0240_N0752` | planck | in progress | 6/9 | 1932707 (waiting) |
| `c00_L0480_N0188` | planck | done | 9/9 | – |
| `c00_L0480_N0752` | planck | done | 9/9 | – |
| `c01_L0240_N0188` | axial | not started | 0/9 | – |
| `c01_L0240_N0752` | axial | in progress | 8/9 | 1932804 (waiting) |
| `c01_L0480_N0188` | axial | done | 9/9 | – |
| `c01_L0480_N0752` | axial | done | 9/9 | – |
| `c02_L0240_N0188` | axial | not started | 0/9 | – |
| `c02_L0240_N0752` | axial | in progress | 6/9 | 1932805 (waiting) |
| `c02_L0480_N0188` | axial | done | 9/9 | – |
| `c02_L0480_N0752` | axial | done | 9/9 | – |
| `c03_L0240_N0188` | axial | not started | 0/9 | – |
| `c03_L0240_N0752` | axial | in progress | 6/9 | 1932806 (waiting) |
| `c04_L0240_N0188` | axial | not started | 0/9 | – |
| `c04_L0240_N0752` | axial | in progress | 6/9 | 1932816 (waiting) |
| `c04_L0480_N0188` | axial | not started | 0/9 | – |
| `c04_L0480_N0752` | axial | done | 9/9 | – |
| `c05_L0240_N0188` | axial | not started | 0/9 | – |
| `c05_L0240_N0752` | axial | in progress | 8/9 | 1932817 (waiting) |
| `c06_L0240_N0188` | axial | not started | 0/9 | – |
| `c06_L0240_N0752` | axial | in progress | 6/9 | 1932818 (waiting) |
| `c06_L0480_N0188` | axial | done | 9/9 | – |
| `c06_L0480_N0752` | axial | done | 9/9 | – |
| `c07_L0240_N0188` | axial | not started | 0/9 | – |
| `c07_L0240_N0752` | axial | in progress | 6/9 | 1932819 (waiting) |
| `c07_L0480_N0188` | axial | done | 9/9 | – |
| `c07_L0480_N0752` | axial | done | 9/9 | – |
| `c08_L0240_N0188` | axial | not started | 0/9 | – |
| `c08_L0240_N0752` | axial | in progress | 6/9 | 1932820 (waiting) |
| `c09_L0240_N0188` | axial | not started | 0/9 | – |
| `c09_L0240_N0752` | axial | in progress | 6/9 | 1932837 (waiting) |
| `c10_L0240_N0188` | axial | not started | 0/9 | – |
| `c10_L0240_N0752` | axial | in progress | 6/9 | 1932838 (waiting) |
| `c10_L0480_N0188` | axial | done | 9/9 | – |
| `c10_L0480_N0752` | axial | done | 9/9 | – |
| `c11_L0240_N0188` | axial | not started | 0/9 | – |
| `c11_L0240_N0752` | axial | in progress | 8/9 | 1933608 (waiting) |
| `c12_L0240_N0188` | axial | not started | 0/9 | – |
| `c12_L0240_N0752` | axial | in progress | 8/9 | 1933609 (waiting) |
| `c13_L0240_N0188` | axial | not started | 0/9 | – |
| `c13_L0240_N0752` | axial | in progress | 6/9 | 1933610 (waiting) |
| `c14_L0240_N0188` | axial | not started | 0/9 | – |
| `c14_L0240_N0752` | axial | in progress | 6/9 | 1936596 (waiting) |
| `c15_L0240_N0188` | axial | not started | 0/9 | – |
| `c15_L0240_N0752` | axial | in progress | 8/9 | 1937571 (waiting) |
| `c15_L0480_N0188` | axial | done | 9/9 | – |
| `c15_L0480_N0752` | axial | done | 9/9 | – |
| `c16_L0240_N0188` | axial | not started | 0/9 | – |
| `c16_L0240_N0752` | axial | in progress | 6/9 | 1937572 (waiting) |
| `c17_L0240_N0188` | axial | not started | 0/9 | – |
| `c17_L0240_N0752` | axial | in progress | 6/9 | 1937633 (waiting) |
| `c18_L0240_N0188` | axial | not started | 0/9 | – |
| `c18_L0240_N0752` | axial | in progress | 6/9 | 1938304 (waiting) |
| `c19_L0240_N0188` | axial | not started | 0/9 | – |
| `c19_L0240_N0752` | axial | in progress | 6/9 | 1939118 (waiting) |
| `c20_L0240_N0188` | axial | not started | 0/9 | – |
| `c20_L0240_N0752` | axial | in progress | 6/9 | 1940058 (waiting) |
| `c21_L0240_N0188` | axial | not started | 0/9 | – |
| `c21_L0240_N0752` | axial | in progress | 2/9 | 1942968 (waiting) |
| `c21_L0480_N0188` | axial | done | 9/9 | – |
| `c21_L0480_N0752` | axial | done | 9/9 | – |
| `c22_L0240_N0188` | axial | not started | 0/9 | – |
| `c22_L0240_N0752` | axial | in progress | 2/9 | 1943494 (waiting) |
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
