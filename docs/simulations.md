# Simulations run and products available

This page lists the simulations run on Kraken and what each one holds, as fetched to the laptop from `kraken-cpu` with the last ledger record at 2026-12-14 14:17:36.
`tools/simulations_page.py` writes it from the ledger, the manifests and the product files, and every number quoted is in `docs/simulations.json`.
[Status of the runs on Kraken](status.md) gives the runs under way and the queue, and [Explorations](explorations/index.md) the runs made on a laptop.

## Sets of runs

The data directory holds 80 runs, of which 76 are done, and 4 461 product files.
A run is done once its finalise stage is done.
The sizes are those of the files kept on Kraken, from the manifest that finalise writes.

| Set | Box (Mpc/h) | Particles | Code | Cosmologies | Runs done | Product files | Lowest $z$ | Products (GB) | Catalogues (GB) | Light-cone (GB) |
|---|---|---|---|---|---|---|---|---|---|---|
| frozen suite | 1 060 | $1008^3$ | PKDGRAV3 | c00 | 0 of 3 | 55 | 0.908 | – | – | – |
| frozen suite | 1 334 | $315^3$ | GADGET-4 | c00–c26 (27) | 27 of 27 | 3 559 | 0 | 203.98 | 1.66 | 113.20 |
| frozen suite | 1 334 | $315^3$ | PKDGRAV3 | c00 | 3 of 3 | 396 | 0 | 22.55 | – | 62.97 |
| frozen suite | 2 713 | $1875^3$ | GADGET-4 | c00 | 0 of 1 | 48 | 1.074 | – | – | – |
| cancellation test C8 | 480 | $188^3$ | GADGET-4 | 9 of c00–c26 | 9 of 9 | 81 | 0 | 1.83 | 0.35 | – |
| cancellation test C8 | 480 | $752^3$ | GADGET-4 | 10 of c00–c26 | 10 of 10 | 90 | 0 | 2.75 | 36.30 | – |
| c(M) set | 240 | $752^3$ | GADGET-4 | c00–c26 (27) | 27 of 27 | 232 | 0 | 2.92 | 81.81 | – |

[The suite](suite.md) defines the sets.

## Products of an output

Each product file holds the groups below, read from `c00_L1334_N0315/products/out_131.h5`.
[Product files](products.md) gives the datasets of each group with their units.

| Group | Content |
|---|---|
| `accretion` | `200c`, `200m`, `500c`, `vir` |
| `accretion_dyn` | `200m` |
| `alignments` | `b_k`, `b_k_err`, `b_to_a_median`, `c_to_a_median`, `cos2`, `mass_edges`, `n_shape`, `r_smooth` |
| `bias` | `200c`, `200m`, `500c`, `vir` |
| `bias_thr` | `200c`, `200m`, `500c`, `vir` |
| `bnl` | `200c`, `200m`, `500c`, `sigma`, `vir` |
| `conc` | `200c`, `200m`, `500c`, `vir` |
| `halostats` | `bias2`, `secondary` |
| `halotable` | `mc`, `mxs`, `table` |
| `hmf` | `200c`, `200m`, `500c`, `vir` |
| `profiles` | `200m` |
| `spectra` | `hh`, `hh_thr`, `hm`, `hm_thr`, `mm` |
| `subhalos` | `counts`, `mass_edges`, `mu_complete`, `mu_edges`, `n_hosts`, `r_edges` |

The copies on the laptop come without the Fourier modes (`spectra/modes`, `halostats/modes`), which stay in the files on Kraken.

## Where the files are

| Files | On Kraken | On the laptop, after `jobs/fetch.sh` |
|---|---|---|
| product files | `$PDN_DATA/runs/<run>/products/out_<NNN>.h5` | `$PDN_DATA/kraken-cpu/runs/<run>/products/` |
| halo catalogues and merger trees | `$PDN_DATA/runs/<run>/catalogues/` | `$PDN_DATA/kraken-cpu/runs/<run>/catalogues/` |
| light-cone shells | `$PDN_DATA/runs/<run>/lightcone/` | with `jobs/fetch.sh --lightcone <run>` |
| ledger | `$PDN_DATA/ledger/<run>/` | `$PDN_DATA/kraken-cpu/ledger/<run>/` |

No release is built yet, so the products are read file by file ([Product files](products.md), *Reading a file*).

## Runs of the frozen suite

| Run | State | Outputs done | Product files on the laptop | $z$ of the products | Catalogues | Light-cone shells | Kept on Kraken (GB) | Notes |
|---|---|---|---|---|---|---|---|---|
| `c00_L1060_N1008_pkd000` | stopped | 55 | 55 | 49 to 0.908 | – | – | – | Σmν = 0 eV |
| `c00_L1060_N1008_pkd006` | failed | 22 | 0 | 49 to 2.191 | – | – | – | Σmν = 0.06 eV |
| `c00_L1060_N1008_pkd030` | failed | 22 | 0 | 49 to 2.191 | – | – | – | Σmν = 0.3 eV |
| `c00_L1334_N0315` | done | 132 | 132 | 49 to 0 | 226 | 72 | 13.89 | merger trees from output 40 |
| `c00_L1334_N0315_pkd000` | done | 132 | 132 | 49 to 0 | – | 139 | 28.52 | Σmν = 0 eV |
| `c00_L1334_N0315_pkd006` | done | 132 | 132 | 49 to 0 | – | 139 | 28.51 | Σmν = 0.06 eV |
| `c00_L1334_N0315_pkd030` | done | 132 | 132 | 49 to 0 | – | 139 | 28.48 | Σmν = 0.3 eV |
| `c00_L2713_N1875` | stopped | 48 | 48 | 49 to 1.074 | – | – | – | – |
| `c01_L1334_N0315` | done | 132 | 132 | 49 to 0 | – | 77 | 12.57 | – |
| `c02_L1334_N0315` | done | 132 | 132 | 49 to 0 | – | 68 | 11.71 | – |
| `c03_L1334_N0315` | done | 132 | 132 | 49 to 0 | – | 72 | 12.02 | – |
| `c04_L1334_N0315` | done | 132 | 131 | 49 to 0 | – | 72 | 13.58 | 1 product file on Kraken only |
| `c05_L1334_N0315` | done | 132 | 132 | 49 to 0 | – | 72 | 11.73 | – |
| `c06_L1334_N0315` | done | 132 | 131 | 49 to 0 | – | 72 | 11.23 | no product at output 31 |
| `c07_L1334_N0315` | done | 132 | 132 | 49 to 0 | – | 72 | 11.59 | – |
| `c08_L1334_N0315` | done | 132 | 132 | 49 to 0 | – | 72 | 11.70 | – |
| `c09_L1334_N0315` | done | 132 | 132 | 49 to 0 | – | 72 | 13.01 | – |
| `c10_L1334_N0315` | done | 132 | 132 | 49 to 0 | – | 72 | 11.65 | – |
| `c11_L1334_N0315` | done | 132 | 132 | 49 to 0 | – | 77 | 11.82 | – |
| `c12_L1334_N0315` | done | 132 | 132 | 49 to 0 | – | 77 | 11.67 | – |
| `c13_L1334_N0315` | done | 132 | 131 | 49 to 0 | – | 77 | 11.43 | no product at output 23; 1 product file on Kraken only |
| `c14_L1334_N0315` | done | 132 | 132 | 49 to 0 | – | 77 | 11.55 | – |
| `c15_L1334_N0315` | done | 132 | 131 | 49 to 0 | – | 77 | 11.31 | no product at output 13; 1 product file on Kraken only |
| `c16_L1334_N0315` | done | 132 | 132 | 49 to 0 | – | 77 | 15.15 | – |
| `c17_L1334_N0315` | done | 132 | 131 | 49 to 0 | – | 77 | 11.45 | 1 product file on Kraken only |
| `c18_L1334_N0315` | done | 132 | 132 | 49 to 0 | – | 77 | 11.35 | – |
| `c19_L1334_N0315` | done | 132 | 132 | 49 to 0 | – | 68 | 10.94 | – |
| `c20_L1334_N0315` | done | 132 | 132 | 49 to 0 | – | 68 | 11.05 | – |
| `c21_L1334_N0315` | done | 132 | 132 | 49 to 0 | – | 68 | 11.22 | – |
| `c22_L1334_N0315` | done | 132 | 132 | 49 to 0 | – | 68 | 11.11 | – |
| `c23_L1334_N0315` | done | 132 | 132 | 49 to 0 | – | 68 | 10.99 | – |
| `c24_L1334_N0315` | done | 132 | 132 | 49 to 0 | – | 68 | 10.91 | – |
| `c25_L1334_N0315` | done | 132 | 132 | 49 to 0 | – | 68 | 11.04 | – |
| `c26_L1334_N0315` | done | 132 | 132 | 49 to 0 | – | 68 | 11.18 | – |

## Runs of the cancellation test C8

| Run | State | Outputs done | Product files on the laptop | $z$ of the products | Catalogues | Light-cone shells | Kept on Kraken (GB) | Notes |
|---|---|---|---|---|---|---|---|---|
| `c00_L0480_N0188` | done | 9 | 9 | 49 to 0 | 17 | 0 | 0.23 | – |
| `c00_L0480_N0752` | done | 9 | 9 | 49 to 0 | 19 | 0 | 3.76 | – |
| `c01_L0480_N0188` | done | 9 | 9 | 49 to 0 | 16 | 0 | 0.22 | – |
| `c01_L0480_N0752` | done | 9 | 9 | 49 to 0 | 19 | 0 | 2.90 | – |
| `c02_L0480_N0188` | done | 9 | 9 | 49 to 0 | 17 | 0 | 0.25 | – |
| `c02_L0480_N0752` | done | 9 | 9 | 49 to 0 | 19 | 0 | 4.55 | – |
| `c04_L0480_N0752` | done | 9 | 9 | 49 to 0 | 19 | 0 | 3.49 | – |
| `c06_L0480_N0188` | done | 9 | 9 | 49 to 0 | 18 | 0 | 0.25 | – |
| `c06_L0480_N0752` | done | 9 | 9 | 49 to 0 | 19 | 0 | 4.53 | – |
| `c07_L0480_N0188` | done | 9 | 9 | 49 to 0 | 16 | 0 | 0.23 | – |
| `c07_L0480_N0752` | done | 9 | 9 | 49 to 0 | 19 | 0 | 3.49 | – |
| `c10_L0480_N0188` | done | 9 | 9 | 49 to 0 | 17 | 0 | 0.24 | – |
| `c10_L0480_N0752` | done | 9 | 9 | 49 to 0 | 19 | 0 | 4.00 | – |
| `c15_L0480_N0188` | done | 9 | 9 | 49 to 0 | 15 | 0 | 0.21 | – |
| `c15_L0480_N0752` | done | 9 | 9 | 49 to 0 | 18 | 0 | 1.56 | – |
| `c21_L0480_N0188` | done | 9 | 9 | 49 to 0 | 19 | 0 | 0.27 | – |
| `c21_L0480_N0752` | done | 9 | 9 | 49 to 0 | 19 | 0 | 5.28 | – |
| `c26_L0480_N0188` | done | 9 | 9 | 49 to 0 | 19 | 0 | 0.27 | – |
| `c26_L0480_N0752` | done | 9 | 9 | 49 to 0 | 19 | 0 | 5.47 | – |

## Runs of the c(M) set

| Run | State | Outputs done | Product files on the laptop | $z$ of the products | Catalogues | Light-cone shells | Kept on Kraken (GB) | Notes |
|---|---|---|---|---|---|---|---|---|
| `c00_L0240_N0752` | done | 9 | 9 | 49 to 0 | 19 | 0 | 3.71 | – |
| `c01_L0240_N0752` | done | 9 | 9 | 49 to 0 | 19 | 0 | 3.01 | – |
| `c02_L0240_N0752` | done | 9 | 9 | 49 to 0 | 19 | 0 | 4.29 | – |
| `c03_L0240_N0752` | done | 9 | 9 | 49 to 0 | 19 | 0 | 3.85 | – |
| `c04_L0240_N0752` | done | 9 | 9 | 49 to 0 | 19 | 0 | 3.51 | – |
| `c05_L0240_N0752` | done | 9 | 9 | 49 to 0 | 19 | 0 | 3.26 | – |
| `c06_L0240_N0752` | done | 9 | 9 | 49 to 0 | 19 | 0 | 4.27 | – |
| `c07_L0240_N0752` | done | 9 | 9 | 49 to 0 | 19 | 0 | 3.44 | – |
| `c08_L0240_N0752` | done | 9 | 9 | 49 to 0 | 19 | 0 | 3.91 | – |
| `c09_L0240_N0752` | done | 9 | 9 | 49 to 0 | 19 | 0 | 3.52 | – |
| `c10_L0240_N0752` | done | 9 | 9 | 49 to 0 | 19 | 0 | 3.87 | – |
| `c11_L0240_N0752` | done | 9 | 9 | 49 to 0 | 19 | 0 | 2.70 | – |
| `c12_L0240_N0752` | done | 9 | 9 | 49 to 0 | 19 | 0 | 2.70 | – |
| `c13_L0240_N0752` | done | 9 | 9 | 49 to 0 | 19 | 0 | 3.36 | – |
| `c14_L0240_N0752` | done | 9 | 9 | 49 to 0 | 19 | 0 | 4.17 | – |
| `c15_L0240_N0752` | done | 9 | 9 | 49 to 0 | 19 | 0 | 1.79 | – |
| `c16_L0240_N0752` | done | 9 | 9 | 49 to 0 | 19 | 0 | 2.66 | – |
| `c17_L0240_N0752` | done | 9 | 9 | 49 to 0 | 19 | 0 | 3.26 | – |
| `c18_L0240_N0752` | done | 9 | 9 | 49 to 0 | 19 | 0 | 3.33 | – |
| `c19_L0240_N0752` | done | 9 | 9 | 49 to 0 | 19 | 0 | 3.56 | – |
| `c20_L0240_N0752` | done | 9 | 8 | 49 to 0 | – | 0 | – | – |
| `c21_L0240_N0752` | done | 9 | 4 | 49 to 0 | – | 0 | – | – |
| `c22_L0240_N0752` | done | 9 | 4 | 49 to 0 | – | 0 | – | – |
| `c23_L0240_N0752` | done | 9 | 9 | 49 to 0 | 19 | 0 | 3.66 | – |
| `c24_L0240_N0752` | done | 9 | 9 | 49 to 0 | 19 | 0 | 3.76 | – |
| `c25_L0240_N0752` | done | 9 | 9 | 49 to 0 | 19 | 0 | 4.31 | – |
| `c26_L0240_N0752` | done | 9 | 9 | 49 to 0 | 19 | 0 | 4.84 | – |

The PKDGRAV3 runs are run from `kraken-gpu`, whose ledger is apart.
Their state is read from the manifest: done with one, under way without.
The number of catalogue files is that of the manifest for a run that is done, and that of the files fetched for a run under way.
