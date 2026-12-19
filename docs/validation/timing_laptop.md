# Timing of the pipeline

This page gives where the wall time and the node-hours of each run go, step by step, from the ledger and the logs fetched from Kraken to `~/data/pdn_timing, ~/data/pdn_timing_pkd_deflate9, ~/data/pdn_timing_pkd_nofilter, ~/data/pdn_timing_pkd_deflate9b` (read on 2026-12-19).
`tools/timing_report.py` writes it; every number quoted is in `docs/validation/timing.json`.
Node-hours are wall time times the nodes of the run; a part of the N-body code holds every node of the job, and so does the analysis of an output, run between the parts.

## Node-hours per step

| run | nodes | outputs | N-body | Rockstar | products | other | finalise | total | analysis / N-body |
|---|---|---|---|---|---|---|---|---|---|
| `c00_L0256_N0128 (pdn_timing)` | 1 | 14 | 1.1 (93%) | 0.0 (4%) | 0.0 (1%) | 0.0 (2%) | 0.0 (0%) | 1.1 | 0.07 |
| `c00_L0256_N0128_pkd000 (pdn_timing_pkd_deflate9)` | 1 | 14 | 0.2 (67%) | 0.0 (10%) | 0.0 (12%) | 0.0 (11%) | 0.0 (0%) | 0.3 | 0.50 |
| `c00_L0256_N0128_pkd000 (pdn_timing_pkd_nofilter)` | 1 | 14 | 0.1 (55%) | 0.0 (14%) | 0.0 (16%) | 0.0 (15%) | 0.0 (0%) | 0.2 | 0.82 |
| `c00_L0256_N0128_pkd000 (pdn_timing_pkd_deflate9b)` | 1 | 14 | 0.2 (64%) | 0.0 (12%) | 0.0 (13%) | 0.0 (12%) | 0.0 (0%) | 0.3 | 0.56 |

"Other" is the part of an output's `wall_s` outside Rockstar and the products: the inventory of the files, the gates, the deletion of the snapshot, PKDGRAV3's conversion to GADGET-4's layout, and the analyses killed for memory and run again with fewer ranks.
Outputs analysed since R28 split it in `steps_s`; earlier ones do not.

## The N-body codes

| run | parts | wall (h) | CPU use | snapshot write (s) | restart I/O (s) | peak RSS of the head node (GB) |
|---|---|---|---|---|---|---|
| `c00_L0256_N0128 (pdn_timing)` | 7 | 1.1 | 0.07 | 1 | 1 | 0 |
| `c00_L0256_N0128_pkd000 (pdn_timing_pkd_deflate9)` | 7 | 0.2 | – | 283 | 8 | 2 |
| `c00_L0256_N0128_pkd000 (pdn_timing_pkd_nofilter)` | 7 | 0.1 | – | 6 | 6 | 2 |
| `c00_L0256_N0128_pkd000 (pdn_timing_pkd_deflate9b)` | 7 | 0.2 | – | 247 | 5 | 2 |

The CPU use of a GADGET-4 part is its CPU time over its wall time times the 192 cores of the head node (the `time -v` report of `mpirun` counts the ranks of that node).
PKDGRAV3 writes each snapshot through one HDF5 writer; its snapshot write is the sum of the times its log reports.

## Rockstar

| run | outputs | wall (s) | per output (s) |
|---|---|---|---|
| `c00_L0256_N0128 (pdn_timing)` | 14 | 152 | 11.7 |
| `c00_L0256_N0128_pkd000 (pdn_timing_pkd_deflate9)` | 14 | 122 | 9.4 |
| `c00_L0256_N0128_pkd000 (pdn_timing_pkd_nofilter)` | 14 | 120 | 9.3 |
| `c00_L0256_N0128_pkd000 (pdn_timing_pkd_deflate9b)` | 14 | 119 | 9.1 |

Rockstar's clients fork their readers and writers, which `time -v` does not count, so neither its CPU time nor its memory is measured.

## Steps of an output

Summed over the outputs that record them (`steps_s`); the launch is the part of the products step outside `products_wall_s`: starting the ranks, their imports and numba's kernels, and the reading of P_lin and output 0.

| run | outputs | step | wall (s) | per output (s) |
|---|---|---|---|---|
| `c00_L0256_N0128 (pdn_timing)` | 14 | inventory | 0.2 | 0.01 |
| `c00_L0256_N0128 (pdn_timing)` | 14 | products | 107.7 | 7.69 |
| `c00_L0256_N0128 (pdn_timing)` | 14 | gates | 1.8 | 0.13 |
| `c00_L0256_N0128 (pdn_timing)` | 14 | keep | 1.4 | 0.10 |
| `c00_L0256_N0128 (pdn_timing)` | 14 | delete | 0.1 | 0.01 |
| `c00_L0256_N0128 (pdn_timing)` | 14 | sha256 | 0.0 | 0.00 |
| `c00_L0256_N0128 (pdn_timing)` | 14 | rockstar | 162.3 | 11.59 |
| `c00_L0256_N0128 (pdn_timing)` | 14 | tidy | 1.5 | 0.11 |
| `c00_L0256_N0128 (pdn_timing)` | 14 | launch (in products) | 58.7 | 4.19 |
| `c00_L0256_N0128_pkd000 (pdn_timing_pkd_deflate9)` | 14 | convert | 12.6 | 0.90 |
| `c00_L0256_N0128_pkd000 (pdn_timing_pkd_deflate9)` | 14 | inventory | 12.8 | 0.92 |
| `c00_L0256_N0128_pkd000 (pdn_timing_pkd_deflate9)` | 14 | products | 251.2 | 17.94 |
| `c00_L0256_N0128_pkd000 (pdn_timing_pkd_deflate9)` | 14 | gates | 4.9 | 0.35 |
| `c00_L0256_N0128_pkd000 (pdn_timing_pkd_deflate9)` | 14 | keep | 1.7 | 0.12 |
| `c00_L0256_N0128_pkd000 (pdn_timing_pkd_deflate9)` | 14 | delete | 0.1 | 0.01 |
| `c00_L0256_N0128_pkd000 (pdn_timing_pkd_deflate9)` | 14 | sha256 | 0.1 | 0.01 |
| `c00_L0256_N0128_pkd000 (pdn_timing_pkd_deflate9)` | 14 | rockstar | 132.4 | 9.45 |
| `c00_L0256_N0128_pkd000 (pdn_timing_pkd_deflate9)` | 14 | tidy | 0.0 | 0.00 |
| `c00_L0256_N0128_pkd000 (pdn_timing_pkd_deflate9)` | 14 | launch (in products) | 101.1 | 7.22 |
| `c00_L0256_N0128_pkd000 (pdn_timing_pkd_nofilter)` | 14 | convert | 7.4 | 0.53 |
| `c00_L0256_N0128_pkd000 (pdn_timing_pkd_nofilter)` | 14 | inventory | 7.7 | 0.55 |
| `c00_L0256_N0128_pkd000 (pdn_timing_pkd_nofilter)` | 14 | products | 248.1 | 17.72 |
| `c00_L0256_N0128_pkd000 (pdn_timing_pkd_nofilter)` | 14 | gates | 5.6 | 0.40 |
| `c00_L0256_N0128_pkd000 (pdn_timing_pkd_nofilter)` | 14 | keep | 1.4 | 0.10 |
| `c00_L0256_N0128_pkd000 (pdn_timing_pkd_nofilter)` | 14 | delete | 0.1 | 0.01 |
| `c00_L0256_N0128_pkd000 (pdn_timing_pkd_nofilter)` | 14 | sha256 | 0.1 | 0.01 |
| `c00_L0256_N0128_pkd000 (pdn_timing_pkd_nofilter)` | 14 | rockstar | 130.8 | 9.34 |
| `c00_L0256_N0128_pkd000 (pdn_timing_pkd_nofilter)` | 14 | tidy | 0.0 | 0.00 |
| `c00_L0256_N0128_pkd000 (pdn_timing_pkd_nofilter)` | 14 | launch (in products) | 101.7 | 7.26 |
| `c00_L0256_N0128_pkd000 (pdn_timing_pkd_deflate9b)` | 14 | convert | 9.8 | 0.70 |
| `c00_L0256_N0128_pkd000 (pdn_timing_pkd_deflate9b)` | 14 | inventory | 10.0 | 0.72 |
| `c00_L0256_N0128_pkd000 (pdn_timing_pkd_deflate9b)` | 14 | products | 226.8 | 16.20 |
| `c00_L0256_N0128_pkd000 (pdn_timing_pkd_deflate9b)` | 14 | gates | 3.9 | 0.28 |
| `c00_L0256_N0128_pkd000 (pdn_timing_pkd_deflate9b)` | 14 | keep | 1.2 | 0.09 |
| `c00_L0256_N0128_pkd000 (pdn_timing_pkd_deflate9b)` | 14 | delete | 0.1 | 0.01 |
| `c00_L0256_N0128_pkd000 (pdn_timing_pkd_deflate9b)` | 14 | sha256 | 0.1 | 0.00 |
| `c00_L0256_N0128_pkd000 (pdn_timing_pkd_deflate9b)` | 14 | rockstar | 128.3 | 9.17 |
| `c00_L0256_N0128_pkd000 (pdn_timing_pkd_deflate9b)` | 14 | tidy | 0.0 | 0.00 |
| `c00_L0256_N0128_pkd000 (pdn_timing_pkd_deflate9b)` | 14 | launch (in products) | 89.7 | 6.41 |

PKDGRAV3's `convert` lies within `inventory`.

## Phases of the analysis

Summed over the outputs that record them (`phases_s`, the slowest rank; `phases_cpu_s`, all ranks).

### `c00_L0256_N0128 (pdn_timing)` (14 outputs)

| phase | wall (s) | share | CPU (s) | cores busy | peak RSS (GiB) |
|---|---|---|---|---|---|
| inputs | 0.1 | 0.1% | 0 | 0.0 | 0.2 |
| read | 0.1 | 0.2% | 1 | 9.7 | 0.5 |
| paint | 5.6 | 8.3% | 50 | 8.9 | 0.5 |
| reduce | 8.5 | 12.6% | 88 | 10.3 | 0.5 |
| fft | 2.4 | 3.5% | 2 | 0.9 | 0.5 |
| join | 0.1 | 0.2% | 0 | 0.8 | 0.5 |
| write | 2.2 | 3.3% | 2 | 0.8 | 0.5 |
| sample | 4.8 | 7.1% | 68 | 14.3 | 0.5 |
| catalogue | 4.4 | 6.5% | 4 | 0.9 | 0.5 |
| accretion | 0.3 | 0.4% | 0 | 0.0 | 0.5 |
| bcast_haloes | 0.2 | 0.3% | 2 | 10.4 | 0.5 |
| bcast_modes | 2.7 | 4.0% | 34 | 12.5 | 0.5 |
| halo_spectra | 11.1 | 16.5% | 100 | 9.0 | 0.5 |
| bnl | 21.4 | 31.6% | 291 | 13.6 | 0.5 |
| hmf_conc | 0.2 | 0.3% | 0 | 0.9 | 0.5 |
| halotable | 0.0 | 0.1% | 0 | 0.0 | 0.5 |
| halostats | 3.3 | 4.9% | 3 | 1.0 | 0.5 |
| profiles_add | 0.1 | 0.2% | 2 | 12.0 | 0.5 |

### `c00_L0256_N0128_pkd000 (pdn_timing_pkd_deflate9)` (14 outputs)

| phase | wall (s) | share | CPU (s) | cores busy | peak RSS (GiB) |
|---|---|---|---|---|---|
| inputs | 0.3 | 0.1% | 0 | 0.0 | 0.2 |
| read | 0.4 | 0.2% | 1 | 1.7 | 0.5 |
| paint | 16.9 | 7.8% | 46 | 2.7 | 0.5 |
| reduce | 30.0 | 13.8% | 175 | 5.9 | 0.5 |
| fft | 7.4 | 3.4% | 4 | 0.5 | 0.5 |
| join | 1.0 | 0.5% | 0 | 0.5 | 0.5 |
| write | 6.8 | 3.1% | 5 | 0.7 | 0.5 |
| sample | 14.3 | 6.6% | 102 | 7.1 | 0.5 |
| catalogue | 13.2 | 6.1% | 7 | 0.5 | 0.5 |
| bcast_haloes | 0.7 | 0.3% | 5 | 6.6 | 0.5 |
| accretion | 0.7 | 0.3% | 0 | 0.0 | 0.5 |
| bcast_modes | 8.2 | 3.8% | 52 | 6.4 | 0.5 |
| halo_spectra | 36.0 | 16.6% | 169 | 4.7 | 0.5 |
| bnl | 66.9 | 30.9% | 451 | 6.7 | 0.5 |
| hmf_conc | 0.6 | 0.3% | 0 | 0.3 | 0.5 |
| halotable | 0.1 | 0.1% | 0 | 0.0 | 0.5 |
| halostats | 12.2 | 5.6% | 6 | 0.5 | 0.5 |
| profiles_add | 1.1 | 0.5% | 3 | 2.8 | 0.5 |

### `c00_L0256_N0128_pkd000 (pdn_timing_pkd_nofilter)` (14 outputs)

| phase | wall (s) | share | CPU (s) | cores busy | peak RSS (GiB) |
|---|---|---|---|---|---|
| inputs | 0.3 | 0.1% | 0 | 0.0 | 0.2 |
| read | 0.3 | 0.1% | 1 | 2.7 | 0.5 |
| paint | 16.8 | 7.9% | 45 | 2.7 | 0.5 |
| reduce | 32.3 | 15.2% | 194 | 6.0 | 0.5 |
| fft | 7.7 | 3.6% | 4 | 0.5 | 0.5 |
| join | 0.6 | 0.3% | 0 | 0.3 | 0.5 |
| write | 7.7 | 3.6% | 5 | 0.6 | 0.5 |
| sample | 15.3 | 7.2% | 113 | 7.4 | 0.5 |
| catalogue | 14.1 | 6.6% | 7 | 0.5 | 0.5 |
| accretion | 0.8 | 0.4% | 0 | 0.0 | 0.5 |
| bcast_haloes | 0.7 | 0.3% | 5 | 6.6 | 0.5 |
| bcast_modes | 8.7 | 4.1% | 58 | 6.7 | 0.5 |
| halo_spectra | 32.7 | 15.4% | 164 | 5.0 | 0.5 |
| bnl | 60.4 | 28.4% | 416 | 6.9 | 0.5 |
| hmf_conc | 0.3 | 0.2% | 0 | 0.3 | 0.5 |
| halotable | 0.1 | 0.1% | 0 | 0.0 | 0.5 |
| halostats | 12.7 | 6.0% | 6 | 0.5 | 0.5 |
| profiles_add | 1.4 | 0.6% | 4 | 2.6 | 0.5 |

### `c00_L0256_N0128_pkd000 (pdn_timing_pkd_deflate9b)` (14 outputs)

| phase | wall (s) | share | CPU (s) | cores busy | peak RSS (GiB) |
|---|---|---|---|---|---|
| inputs | 0.3 | 0.2% | 0 | 0.0 | 0.2 |
| read | 0.3 | 0.2% | 1 | 3.1 | 0.5 |
| paint | 16.5 | 8.1% | 44 | 2.7 | 0.5 |
| reduce | 29.6 | 14.6% | 180 | 6.1 | 0.5 |
| fft | 6.4 | 3.1% | 3 | 0.5 | 0.5 |
| join | 0.6 | 0.3% | 0 | 0.5 | 0.5 |
| write | 5.4 | 2.7% | 3 | 0.6 | 0.5 |
| sample | 18.1 | 8.9% | 133 | 7.4 | 0.5 |
| catalogue | 16.9 | 8.3% | 8 | 0.5 | 0.5 |
| accretion | 0.8 | 0.4% | 0 | 0.0 | 0.5 |
| bcast_haloes | 0.7 | 0.3% | 4 | 6.4 | 0.5 |
| bcast_modes | 7.6 | 3.7% | 51 | 6.8 | 0.5 |
| halo_spectra | 30.5 | 15.0% | 151 | 5.0 | 0.5 |
| bnl | 56.7 | 27.9% | 388 | 6.8 | 0.5 |
| hmf_conc | 0.7 | 0.4% | 0 | 0.4 | 0.5 |
| halotable | 0.1 | 0.0% | 0 | 0.0 | 0.5 |
| halostats | 10.8 | 5.3% | 6 | 0.5 | 0.5 |
| profiles_add | 1.1 | 0.5% | 3 | 2.7 | 0.5 |
