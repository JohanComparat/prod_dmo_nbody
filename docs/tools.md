# Scripts

The scripts of `jobs/` run and move the runs.
Those of `tools/` write the pages of [Explorations](explorations/index.md) and make the checks of `PLAN.md`.
They all run from a checkout, with its Python environment.

## `jobs/`

| Script | Run on | Does |
|---|---|---|
| `_env.sh` | sourced by the others | reads `sites/site.local.sh` and the bootstrap of the site; defines `pdn_activate` and `pdn_export` |
| `deploy.sh` | laptop | sends `git archive HEAD` to the frontend, with the hash in `DEPLOYED_FROM` |
| `certify.sh` | compute node | the certification job that `certify --submit` queues |
| `run_part.sh` | compute node | one job of a run: every stage not done, until the walltime; `submit` queues it |
| `fetch.sh` | laptop | brings the ledger, the logs, the certificates and what the runs keep back to `$PDN_DATA/<host>/` |

## Pages of the documentation

Each script writes a Markdown page, its figures and a JSON that holds every number the page quotes.

| Script | Page | Reads |
|---|---|---|
| `status_page.py` | [Status of the runs on Kraken](status.md) | `status --all --json` and `oarstat -u -J`, made on the frontend |
| `simulations_page.py` | [Simulations run and products available](simulations.md) | the ledger, the manifests and the product files fetched to the laptop |
| `validation_page.py` | [c00_L0200_N0256](validation/c00_L0200_N0256.md), [c00_L0369_N0256](validation/c00_L0369_N0256.md) | the products of a laptop run |
| `accretion_page.py` | [Accretion rates of the haloes](validation/accretion.md) | the catalogues, merger trees and products of laptop runs |
| `c8_page.py` | [C8 on the laptop](validation/c8_L0120.md) | the runs of `make check-c8` |
| `c8_products_page.py` | [C8 at 480 Mpc/h](validation/c8_L0480.md) | the fetched C8 runs and the JSONs of the three scripts below |
| `c8_blind_page.py` | [The blind test](validation/c8_blind.md) | the C8 pairs against the frozen predictions |
| `r1_cut_page.py` | [The particle cut of the ratio boxes](validation/r1_cut.md) | the ratio to c00 of two geometries at the same mass, by window of coarse particles (D41) |
| `error_budget_page.py` | [The error budget of the suite at the particle cut](validation/error_budget.md) | the errors of the 17 frozen geometries on b, dn/dM and c against the tolerance, with the ratio boxes cut at 20, 100 and 200 particles (D41) |
| `ratio_variants_page.py` | [Ratio boxes that restore the error budget](validation/ratio_variants.md) | the budget at 200 particles and the extra cost of cluster boxes with more particles and of galaxy boxes with lighter particles |
| `kraken_l1334_page.py` | [Kraken runs at L1334_N0315](validation/kraken_L1334.md) | the fetched ledger and logs |
| `d38_page.py` | [L1334_N0315 at the 27 cosmologies](validation/d38_L1334.md) | `status --json` and the fetched ledger |
| `universality_page.py` | [Universality of the halo bias](validation/universality.md) | the products of every run on the laptop |
| `universality_stats_page.py` | [Universality of the halo statistics](validation/universality_stats.md) | the same |
| `campaign_page.py` | [Cosmologies of the suite](validation/campaign.md) | the offsets of the page above and `docs/status.json` |

## Checks and measurements

| Script | Does | Entry of `PLAN.md` |
|---|---|---|
| `make_c8_suite.py` | writes the specification of a C8 set: box, coarse $N$, cosmologies | D31, CHK11, CHK14 |
| `c8_cancellation.py` | measures $D_c$ with its jackknife errors | R1 |
| `particle_cut.py` | designs the particle cut of the ratio boxes from C8 | R1 |
| `analysis_cost.py` | the analysis time of finished runs against the cost model | R19 |
| `predict_analysis_cost.py` | the analysis cost of the suite from the mass function and measured times | R19 |
| `bench_mesh.py` | times one halo mesh against threads and processes | R19 |
| `bench_pkd_write.sh` | times the snapshot writes of PKDGRAV3 with one HDF5 writer and with several (`bParaWrite`), on one GPU node, and reads the files back | P5 |
| `calibrate_gates.py` | measures the two physics gates on the runs of the feasibility study | D27 |
| `check_ngenic.py` | the initial conditions of the patched N-GenIC on even and odd grids | CHK1–CHK6 |
| `check_odd_runs.py` | complete runs at odd $N$ against their even neighbours | CHK7 |
| `check_twin.py` | a GADGET-4 twin against its PKDGRAV3 run, particle by particle | CHK9 |
| `compare_halostats.py`, `compare_profiles.py` | the halo statistics and profiles against those of the feasibility study on one of its boxes | P1b |

## Inputs of the suite

| Script | Does |
|---|---|
| `import_feasibility.py` | freezes the geometries, $\sigma_8$ and predicted costs of the feasibility study into `prod_dmo_nbody/suite/data/feasibility.json` |
| `make_class_tables.py` | makes the CLASS tables of the PKDGRAV3 runs at 0, 0.06 and 0.3 eV with the class utility of CONCEPT (Dakin et al. 2022) |
