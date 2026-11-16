# Plan of record

This package runs the WP1 dark-matter-only suite (278 runs, 132 outputs each) on GRICAD Kraken and turns every output into the products the halo-layer emulators are trained on.
The design, approved on 2026-11-15, is `DESIGN.md`; this file holds the decisions and the Tracker.
The requirements come from paper I (`ggah_mod_technical_paper`, `23_appendix_halo_suite.tex`, `11_cosmology_results.tex:755-803`) and from `erc-cog-prop/B1/B1.tex:278-300`.

## Decisions

| ID | Decision | Date | Source |
|---|---|---|---|
| D1 | Tracking by a ledger in `$PDN_DATA/ledger` and `prod-dmo-nbody status`; this Tracker for the milestones | 2026-11-15 | user |
| D2 | Our own stage runner with scheduler adapters (local, OAR; Slurm behind the same interface) | 2026-11-15 | user |
| D3 | Sphinx documentation on Read the Docs | 2026-11-15 | user |
| D4 | Package `prod_dmo_nbody`, CLI `prod-dmo-nbody`, variables `PDN_*` | 2026-11-15 | user |
| D5 | HEALPix mass-shell light-cones in all runs (task viii); I/O and disk measured on the pilot | 2026-11-15 | user |
| D6 | Full Rockstar catalogues kept for the ten GADGET-4 Planck runs; products only elsewhere | 2026-11-15 | user |
| D7 | Product list: the B1 superset (`B1.tex:293-297`), at vir, 200m, 200c and 500c | 2026-11-15 | plan |
| D8 | Geometries, σ8 and predicted costs frozen from the feasibility study (`tools/import_feasibility.py`) | 2026-11-15 | plan |
| D9 | Output times computed at Planck and shared by every run | 2026-11-15 | feasibility `wp1feas/runs.py` |
| D10 | Site defaults live in `prod_dmo_nbody/site.py` only; `sites/<site>.sh` hold the conda bootstrap | 2026-11-15 | implementation |
| D11 | Mass shells of 50 Mpc/h at $N_{\rm side}=1024$ out to $z=2$, capped by GADGET-4's 1 000 box replicas (D14); provisional until the pilot measures their disk (R6) | 2026-11-15 | implementation |
| D12 | GADGET-4's `OutputDir` on `$PDN_RESTART`, each `snapdir_NNN` a link to the node-local `$PDN_SCRATCH`; 16 snapshot files per node | 2026-11-15 | implementation |
| D13 | N-GenIC's `Sigma8` is the $\sigma_8$ of the CAMB spectrum solved from $A_{\rm s}$, so the renormalisation is the identity; setup refuses a departure above $10^{-3}$ from the frozen $\sigma_8$ | 2026-11-15 | implementation |
| D14 | The light-cone depth of a box is the largest multiple of 0.01 in $z$ whose last shell boundary overlaps at most 1 000 box replicas, counted as GADGET-4 counts them (`lightcone_init_boxlist`): $z=0.52$–0.53 in the 262 Mpc/h boxes, 1.15 in the 483 Mpc/h box, 2 from 828 Mpc/h up; it supersedes the sphere-volume estimate, which GADGET-4 refused in a 100 Mpc/h box | 2026-11-15 | tier-2 run |
| D15 | Rockstar's `OUTBASE` on `$PDN_RESTART/<run>/rockstar`, shared by the nodes (every writer opens the same `out_<k>.list`); `OUTPUT_FORMAT = BINARY` in every run, since Rockstar writes the out lists in every format | 2026-11-15 | Rockstar source |
| D16 | Products of an output on meshes of side $N$, at most 1 024 on one rank until the distributed mesh of P4, folded by 1, 4 and 16; matter modes to 1.0, 0.5 and 0.2 h/Mpc below 500, between 500 and 2 000, and above 2 000 Mpc/h (feasibility) | 2026-11-15 | implementation |
| D17 | Halo spectra, bias and concentrations in adaptive mass bins of at least 200 haloes, built from slices of 0.05 dex from the most massive halo down to 50 particles, per mass definition and output (feasibility `halo_samples`); the HMF keeps fixed bins of 0.1 dex | 2026-11-15 | user |
| D18 | β^NL keeps the feasibility's fixed bins of peak height (0.3 to 5.1 in steps of 0.2), so that the bins of every output and run coincide and merge with count weights | 2026-11-15 | implementation |
| D19 | The halo statistics (quadratic, tidal and secondary bias, subhaloes, alignments) bin the distinct haloes in M200m with the edges of `bias/200m` (D17) instead of the feasibility's fixed 0.25 dex; the secondary bias uses adaptive bins of at least 800 haloes, so that each quartile holds 200 (the feasibility's 4 N_MIN); the halo modes of every bin are kept at $|k|\le0.12$ h/Mpc, as in the feasibility | 2026-11-15 | implementation |
| D20 | The halo profiles keep the feasibility's selection (above 1 000 particles of M200m, at most 1 000 per 0.1 dex), its 40 shells of r/R200m from 0.01 to 5 and its seed (CRC32 of `<run>_<NNN>`), so that its samples are reproduced; the centres are stored in float64, since the float32 centres of the feasibility move particles across the innermost shell edges (518 of 29 400 shells of `res_L25_N256` output 58 by up to 5 particles) | 2026-11-16 | implementation |
| D21 | On Kraken the jobs use the existing env `dev-full` (built from `~/software/dev_env` on both frontends: camb 1.6.6, mpi4py 4.1.2, gcc 15.3, Open MPI 5.0.11, FFTW, GSL, HDF5, CHEALPix) instead of a new env `pdn`, and the codes already in `~/software/nbody_codes` (sources identical to the laptop's commits; the Rockstar build links the HDF5 of the feasibility env `wp1feas`, which stays); this package runs from the copy of `jobs/deploy.sh` through `PYTHONPATH`, not installed | 2026-11-16 | user |
| D22 | No job of the suite is submitted, the pilot included, until the WP1 feasibility study has settled the set of simulations computed; `suite/suite.yaml` is then generated again from the revised design (a change to the code, deployed and certified again) | 2026-11-16 | user |
| D23 | The amended suite of the feasibility study (`docs/24_suite_errors.md`, `results/73_suite_amended_tables.json`) replaces the ten geometries: eight reference boxes of 252–4 917 Mpc/h at Planck (500 particles for dn/dM, 200 for b, 2 000 for c) and nine ratio boxes of 252–3 103 Mpc/h at the 27 cosmologies (20, 20, 2 000), every box from fixed amplitudes (`NGENIC_FIX_MODE_AMPLITUDES`), side a whole Mpc/h and N 7-smooth; 278 runs, 4.74e7 core-h and 5 434 H100-h predicted. The ten planned geometries missed the tolerance on b (0.52 against 0.19 per cent); the amended suite reaches 0.17 per cent on b, 0.11 and 0.53 on dn/dM, 0.59 on c. The first run is now `c00_L1334_N0315` (529 core-h), which has no feasibility twin | 2026-11-16 | user |

## Tracker

Last update: 2026-11-16.

### Software phases

| ID | Item | Exit criterion | Status |
|---|---|---|---|
| P0 | Repository rules, packaging, CI, docs skeleton, site profiles, suite specification | `make check` and `make docs` pass; suite tables equal paper I | done (2026-11-15, laptop; commit 6fbb16e) |
| P1 | Cosmology and P_lin, run configuration (Config.sh, param.txt, outputs, rockstar.cfg, light-cone), atomic HDF5 store and schemas, matter spectra and HMF with chunk-invariance tests | tier 0 passes, coverage ≥ 85% | done (2026-11-15, laptop; commit 953c682) |
| P1b | Halo kernels ported from `wp1feas/`: P_hm and P_hh per mass bin, b(k) and the k → 0 fit, concentration, profiles, β^NL, halo statistics, subhaloes, alignments, halo tables | each in the products of the tier-1 and tier-2 runs, chunk-invariant | done (2026-11-16, laptop; tiers 1–2) |
| P2 | Stage runner, ledger, status, local scheduler, fake-code pipeline tests, laptop end-to-end with real codes, light-cones, catalogues and consistent-trees | tiers 1–2 pass on the laptop | done (2026-11-15, laptop; tiers 1–2) |
| P3 | Kraken env, deploy and fetch, OAR adapter, certification job, pilot (`c00_L2896_N0420` before D23; `c00_L1334_N0315`, or a feasibility box at fixed amplitudes, after it) | certificate issued; pilot agrees with the feasibility products; light-cone and catalogue disk measured | running (env, deploy, OAR adapter, submit done; the three test runs done on Kraken, 2026-11-16; certificate of 9096b39 issued on kraken-c29, 2026-11-16; suite revised (D23, branch `suite-amended`); the revised code to be deployed and certified again) |
| P4 | Multi-node GADGET-4, Rockstar and analysis; 2-node certification; the two-node ratio boxes; reference boxes in increasing size (up to 72 nodes) | multi-node products equal the 1-node run; cost within 1.3× of the model | open |
| P5 | PKDGRAV3 stage on kraken-gpu | GPU certificate; 0 eV PKDGRAV3 run agrees with its GADGET-4 twin | open |
| P6 | Release builder, loaders, emulator contract test | release v0.1 of the Planck runs loads into emu_hmf | open |
| M0 | `production-software` merged into `main` | P0–P2 and the Kraken set-up of P3 on `main` | done (2026-11-16, laptop) |

### Production

| ID | Item | Status |
|---|---|---|
| S1 | Planck stage: 17 runs, $2.8\times10^{7}$ core-h | open |
| S2 | Axial stage: 90 runs, $6.9\times10^{6}$ core-h | open |
| S3 | Corners stage: 144 runs, $1.1\times10^{7}$ core-h | open |
| S4 | Neutrino stage: 27 runs, $1.8\times10^{6}$ core-h and 5 434 H100-h | open |

### Milestones of the proposal (M1 = June 2028)

| ID | Item | Due | Status |
|---|---|---|---|
| D1.1 | Planck + linear response; particle number of the ratio boxes | M7 | open |
| MS1 | Simulation products in place | M12 | open |
| D1.2 | Measurements: dn/dM, b, c at four mass definitions, z ≤ 2, with covariances | M16 | open |

### Open questions and risks

| ID | Item | Status |
|---|---|---|
| R1 | Ratio-box mass deficit at 20 particles cancels between cosmologies (feasibility C8, fine 1120³ boxes) | open |
| R2 | dn/dM converged to 1% above 500 particles | open |
| R3 | Post-processing one output of the three largest boxes: 56–290 h on one node, so multi-node analysis (P4) | open |
| R4 | Particle mass of the PKDGRAV3 neutrino runs: Ω_cb or Ω_m at fixed Planck Ω_m (`suite.yaml` carries the Ω_m value) | open |
| R5 | GADGET-4 `LIGHTCONE_MASSMAPS` links `-lchealpix -lcfitsio`: `chealpix` added to `~/software/dev_env/environment-dev.yml` and `dev` rebuilt (2026-11-15); the Kraken env `pdn` gets it in P3 | done on the laptop (2026-11-15) |
| R7 | The `snapdir_NNN` links of D12 and the file-to-node map hold on several nodes (certification, tier 3) | open |
| R6 | Disk of the Planck catalogues and of the light-cones beyond the costed 1.0 TB | open |
| R8 | GADGET-4 exits with status 0 when it refuses a setting (the light-cone replicas, D14): the nbody stage fails a part that ends without one of GADGET-4's own stop messages, quoting its log | done (2026-11-15, laptop) |
| R9 | Disk of `halostats/modes`: one row of modes per bin of D19, and the adaptive bins of a large-N box outnumber the feasibility's 0.25-dex bins; measured on the pilot | open |
