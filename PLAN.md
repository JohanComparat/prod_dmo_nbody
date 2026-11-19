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
| D23 | On several nodes, the hostfile lists the job's nodes sorted by the text of their IP address, the order in which Rockstar's server sorts its readers (`server.c`, `sort_clients`; reader r reads block r, and each node forks as many readers as it holds files), so that GADGET-4 writes and Rockstar reads every snapshot file on the same node without a patch; the stage refuses a layout in which a file would cross nodes | 2026-11-16 | Rockstar source |
| D24 | On several nodes, the files are listed, given Rockstar's header and deleted by one MPI rank per node (`prod_dmo_nbody.nodeops`), and the products are computed by one rank per node reading its own disk, the sums reduced to rank 0, which transforms them and writes the file (`prod_dmo_nbody.stages.analyse`); the meshes stay at most 1 024 per side on one rank (D16) | 2026-11-16 | implementation |
| D25 | A release holds the products of the finished runs only, the mass function as one table per mass definition with θ in the order of `emu_hmf.box.PARAMS` (Ω_b, Ω_m, H0, n_s, 10⁹A_s, w0, wa, Σm_ν), σ(M) of the linear spectrum grown to the output and the particles per halo for a cut at load time; the other groups stacked per output; the matter and halo modes left out; the same products give the same bytes, and a version is never replaced | 2026-11-16 | implementation |
| D27 | Gates of every run (tier 4): the scratch disk before GADGET-4 (32 bytes per particle per snapshot); on every output after the first, the growth of the fold-1 shells with k ≤ 0.03 h/Mpc from output 0 within 2% plus Δ²_lin, and the median HMF at 200m within 30% of Tinker08 where three bins of 100 haloes above 100 particles exist at z ≤ 2; a physics failure is `failed-gate`, kept until a decision (calibration: `$PDN_DATA/validation/gates_calibration.json`) | 2026-11-16 | implementation |
| D28 | Large k by folding, not by a larger mesh (D16 stays: side min(N, 1 024) on one rank): the folds 1, 4, 16, 64, ... of each geometry are the fewest reaching, for P_mm, 4 k_Nyq of the particles (π N / L), at most 300 h/Mpc (`emu_pk`'s K_MAX), and, for P_hm, P_hh and b(k), k_Nyq, at most 10 h/Mpc (the top of `emu_pk`'s trusted range); the halo fields are folded with the matter; β^NL keeps its own mesh to 1.5 h/Mpc; releases add the spectra rebinned on `emu_pk`'s k grid (411 nodes, 1e-4 to 300 h/Mpc), the product files keeping the shells | 2026-11-16 | user |
| D29 | On several nodes GADGET-4 sets aside one listener rank per island of at most 64 ranks of a node (`main.cc`), and lowers `NumFilesPerSnapshot` to its compute ranks: the files per node are min(16, cores − listeners), `NUMBER_OF_MPI_LISTENERS_PER_NODE` = ⌈cores/64⌉ goes into Config.sh above 1 (3 on 192 cores, which one listener would have stopped at start), and the file-to-node map counts compute ranks only; the inventory refuses a snapshot whose files differ in number from the configuration or lie away from their Rockstar reader, and Rockstar is stopped on a line of a client gone (`Network IO Failure`, in none of the 217 feasibility logs) or `[Error]`, after which it waits for ever (the 2-node certification job 1718867 hung so until its walltime) | 2026-11-16 | implementation |
| D26 | A run on several nodes needs, besides the certificate of the deployed hash, that of a job on two nodes (`certify --nodes 2`, adding the tests marked `cluster`); the contract test with `emu_hmf` (marker `emu`) stays on the laptop | 2026-11-16 | implementation |
| D30 | The amended suite of the feasibility study (`docs/24_suite_errors.md`, `results/73_suite_amended_tables.json`) replaces the ten geometries: eight reference boxes of 252–4 917 Mpc/h at Planck (500 particles for dn/dM, 200 for b, 2 000 for c) and nine ratio boxes of 252–3 103 Mpc/h at the 27 cosmologies (20, 20, 2 000), every box from fixed amplitudes (`NGENIC_FIX_MODE_AMPLITUDES`), side a whole Mpc/h and N 7-smooth; 278 runs, 4.74e7 core-h and 5 434 H100-h predicted. The ten planned geometries missed the tolerance on b (0.52 against 0.19 per cent); the amended suite reaches 0.17 per cent on b, 0.11 and 0.53 on dn/dM, 0.59 on c. The first run is now `c00_L1334_N0315` (529 core-h), which has no feasibility twin | 2026-11-16 | user |
| D31 | The cancellation test C8 runs in this package at 480 Mpc/h with 187³ and 748³ particles at c00, c02 and c10 (`prod_dmo_nbody.cancellation`, `tools/make_c8_suite.py`, `tools/c8_cancellation.py`), nine outputs, full catalogues, no light-cone; the coarse boxes first, the fine ones after them, about 8 300 core-h; the feasibility repository stays untouched. Kept at 480 Mpc/h knowing that the error expected on D_c is 1.0–1.2 per cent per output at z ≤ 0.25 (`docs/validation/c8_L0120.md`), so a 1 per cent departure shows at about 1σ per output | 2026-11-18 | user |
| D32 | Every large-scale bias method is computed for every bin and kept under its name in `bias/<mdef>` (`fit_hm`: b0 + b2 k² to k ≤ 0.08 h/Mpc, 4 shells, the former `b0`; `fit_hm_min3`; `fit_hm_k012`; `mean_hm`; `mean_hh`), the choice between them left for later; boxes below 314 Mpc/h get the means and the relaxed fits | 2026-11-18 | user |
| D33 | Particle mass of the PKDGRAV3 runs at Σmν > 0 (R4): total Ω_m fixed at the cosmology's value, the particles carry Ω_cb = Ω_m − Ω_ν (0.45 and 2.27 per cent lighter at 0.06 and 0.3 eV); the CLASS tables and the release's θ follow the same convention | 2026-11-19 | user |
| D34 | Every PKDGRAV3 run, the 0 eV one included, takes its background and linear species from a CLASS table with radiation, so that the ratios between neutrino masses are consistent; the 0 eV PKDGRAV3 run then departs from its GADGET-4 twin by the radiation (1.6–2.0 per cent in P_mm at k ≤ 0.05 h/Mpc in the feasibility, `results/59_neutrino_pair_*.json`) | 2026-11-19 | user |
| D35 | The PKDGRAV3 light-cone stays PKDGRAV3's native HEALPix map per step (from z = 2), not re-binned into the shells of D11 | 2026-11-19 | user |
| D36 | Initial conditions: PKDGRAV3's own for the GADGET-4/PKDGRAV3 twins only (GADGET-4 started from PKDGRAV3's output 0, shared phases); N-GenIC everywhere else, patched for odd N (`nbody/gadget4/ngenic_odd_n.patch`, applied to a copy of the source in every build and part of the build's hash) so that the frozen suite keeps its N; the patch leaves an even grid bit-identical by construction; no odd-N production run before the checking campaign CHK1–CHK10 is through | 2026-11-19 | user |

## Tracker

Last update: 2026-11-19.

### Software phases

| ID | Item | Exit criterion | Status |
|---|---|---|---|
| P0 | Repository rules, packaging, CI, docs skeleton, site profiles, suite specification | `make check` and `make docs` pass; suite tables equal paper I | done (2026-11-15, laptop; commit 6fbb16e) |
| P1 | Cosmology and P_lin, run configuration (Config.sh, param.txt, outputs, rockstar.cfg, light-cone), atomic HDF5 store and schemas, matter spectra and HMF with chunk-invariance tests | tier 0 passes, coverage ≥ 85% | done (2026-11-15, laptop; commit 953c682) |
| P1b | Halo kernels ported from `wp1feas/`: P_hm and P_hh per mass bin, b(k) and the k → 0 fit, concentration, profiles, β^NL, halo statistics, subhaloes, alignments, halo tables | each in the products of the tier-1 and tier-2 runs, chunk-invariant | done (2026-11-16, laptop; tiers 1–2) |
| P2 | Stage runner, ledger, status, local scheduler, fake-code pipeline tests, laptop end-to-end with real codes, light-cones, catalogues and consistent-trees | tiers 1–2 pass on the laptop | done (2026-11-15, laptop; tiers 1–2) |
| P3 | Kraken env, deploy and fetch, OAR adapter, certification job, pilot (`c00_L2896_N0420` before D30; `c00_L1334_N0315`, or a feasibility box at fixed amplitudes, after it) | certificate issued; pilot agrees with the feasibility products; light-cone and catalogue disk measured | running (env, deploy, OAR adapter, submit done; the three test runs done on Kraken, 2026-11-16; certificate of 9096b39 issued on kraken-c29, 2026-11-16; pilot waits for the revised suite, D22; certificate of 506fd06 failed (job 1720506, a GADGET-4 build inside the tests without the Kraken conda), fix c24346c waits for room on the Kraken /home, 2026-11-18; certificate of 5819792 issued (job 1721424), 2026-11-18; pilot `c00_L1334_N0315` waits for R11) |
| P4 | Multi-node GADGET-4, Rockstar and analysis; 2-node certification; the two-node ratio boxes; reference boxes in increasing size (up to 72 nodes) | multi-node products equal the 1-node run; cost within 1.3× of the model | running (hostfile, launcher, node operations, analysis on every node and the multi-node certificate done; products of two fake nodes equal the run on one, 2026-11-16, laptop; 2-node certification done (e98c02a, 212 tests, kraken-c12 and kraken-c24, 2026-11-16, Kraken) after the first job (1718867, 286feef) hung in Rockstar on GADGET-4's listener ranks (D29); folds per geometry for the matter and halo spectra, D28) |
| P5 | PKDGRAV3 stage on kraken-gpu | GPU certificate; 0 eV PKDGRAV3 run agrees with its GADGET-4 twin | running (merged into `production-software` 06251ee on 2026-11-19; D33, D34, the twin route of D36; CLASS tables at 0, 0.06 and 0.3 eV made on the laptop with `tools/make_class_tables.py`, Ω_cb today 0.308900, 0.307496 and 0.301881 as D33 sets, `$PDN_DATA/linear/c00/class_mnu*.json`, copied to Kraken; deployed to kraken-gpu, 846debe; next: CHK9, the GPU build check and certificate on kraken-gpu) |
| P6 | Release builder, loaders, emulator contract test | release v0.1 of the Planck runs loads into emu_hmf | running (builder, loaders and the contract test with emu_hmf done on the tier-1 run, 2026-11-16, laptop; release v0.1 waits for the Planck runs, D22) |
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

### Checking campaign of the odd-N N-GenIC patch (D36)

| ID | Check | Where | Status |
|---|---|---|---|
| CHK1 | Even grid unchanged: patched and unpatched builds give bit-identical positions and velocities at 32³ (`tools/check_ngenic.py`) | laptop | done (2026-11-19, laptop: IDs, positions and velocities bit-identical, `~/data/prod_dmo_nbody_validation/ngenic_odd_n_laptop/ngenic_campaign.json`) |
| CHK2 | Odd grid deterministic: 33³ identical on 1, 2, 4, 8, 16 ranks, no NaN | laptop | done (2026-11-19, laptop: largest difference 0.0 spacing on 1–16 ranks, no NaN) |
| CHK3 | Phases nested: 33³ against 132³ and 32³ at \|n\| ≤ N/4, from the lattice displacements | laptop | done (2026-11-19, laptop: median phase difference 0.00019–0.00026 rad, maximum 0.0036, over 2 312 modes) |
| CHK4 | Fixed amplitudes mode by mode, the middle column x = (N − 1)/2 included | laptop | done (2026-11-19, laptop: mean 1.0003 at 32³, 33³ and 132³, scatter 0.0065, 0.0063 and 0.017; the modes at \|n\| = N//2 exactly are not set by N-GenIC's float comparison, at even and odd N) |
| CHK5 | CHK1–CHK4 on a Kraken compute node (1–32 ranks), and the first 4 096 particles equal to the laptop's to float precision | Kraken | running (2026-11-19, kraken-cpu: OAR 1722957 on b3bf2cc, deployed to `~/software/prod_dmo_nbody_chk` beside the C8 jobs; `--ranks 1,2,4,8,16,32 --compare-with` the laptop's particles) |
| CHK6 | 187³ and 315³ initial conditions on Kraken at 32 and 192 ranks: no NaN, displacements of the expected size, equal to the laptop's | Kraken | running (2026-11-19, kraken-cpu: OAR 1722957, `--grids 187:480,315:1334 --ranks 32,192`, with the even grids 188 and 316 beside them) |
| CHK7 | Full laptop runs at odd N (33³, 65³) through every stage: gates at every output, P_mm and dn/dM against the even neighbours (32³, 64³) | laptop | open |
| CHK8 | The laptop C8 test at odd coarse N (33³ / 132³): T1–T4 | laptop | open |
| CHK9 | Twin with shared phases: GADGET-4 started from PKDGRAV3's output 0 against the PKDGRAV3 run, particle by particle (P5; `tools/check_twin.py`, 250 Mpc/h, 128³, transfer-function route) | kraken-gpu | running (2026-11-19, kraken-gpu: OAR 224026 on 846debe) |
| CHK10 | The pilot `c00_L1334_N0315` on Kraken after CHK1–CHK9, its products against the even-N boxes of the same windows | Kraken | open |

### Open questions and risks

| ID | Item | Status |
|---|---|---|
| R1 | Ratio-box mass deficit at 20 particles cancels between cosmologies (feasibility C8; here 480 Mpc/h, 187³ and 748³, c00, c02, c10, D31) | running (laptop test at 120 Mpc/h, 32³ and 128³, done 2026-11-18: same modes, fixed amplitudes, shared phases, D_c consistent with 1 within 11–19 per cent, `docs/validation/c8_L0120.md`; error expected at 480 Mpc/h 1.0–1.2 per cent per output at z ≤ 0.25, so the Kraken test resolves 1 per cent at about 1σ; the coarse runs on Kraken stopped by R11, 2026-11-18) |
| R2 | dn/dM converged to 1% above 500 particles | open |
| R3 | Post-processing one output of the three largest boxes: 56–290 h on one node, so multi-node analysis (P4) | open (the particles are read and painted on every node, D24; the FFTs and halo products stay on rank 0; timed on the first run on several nodes) |
| R4 | Particle mass of the PKDGRAV3 neutrino runs: Ω_cb or Ω_m at fixed Planck Ω_m (`suite.yaml` carries the Ω_m value) | done (2026-11-19): D33 |
| R5 | GADGET-4 `LIGHTCONE_MASSMAPS` links `-lchealpix -lcfitsio`: `chealpix` added to `~/software/dev_env/environment-dev.yml` and `dev` rebuilt (2026-11-15); the Kraken env `pdn` gets it in P3 | done on the laptop (2026-11-15) |
| R7 | The `snapdir_NNN` links of D12 and the file-to-node map hold on several nodes (certification, tier 3) | done (2026-11-16, Kraken: the 2-node certificate of e98c02a, with the listener ranks of D29 counted; the 192-core nodes of production need 3 listeners, not yet run) |
| R6 | Disk of the Planck catalogues and of the light-cones beyond the costed 1.0 TB | open |
| R10 | The canary of DESIGN.md §7 (stop after three outputs) is replaced by the gates of every output (D27); the comparison of the finished Planck runs with the feasibility values (HMF, b0) stays for the pilot | open |
| R8 | GADGET-4 exits with status 0 when it refuses a setting (the light-cone replicas, D14): the nbody stage fails a part that ends without one of GADGET-4's own stop messages, quoting its log | done (2026-11-15, laptop) |
| R11 | GADGET-4's N-GenIC on an odd grid: the column N/2 of the phases and the row and column N/2 of the seed table are never set (`src/ngenic/ngenic.cc`), so their values are uninitialised memory; on Kraken they gave NaN displacements (printed as `Maximum displacement: 0`) for the 187³ boxes of C8 at 16 and 32 ranks, on the laptop finite values, and 32³ and 33³ on Kraken looked normal by chance | done (2026-11-18): Config.sh refuses an odd N (94c8b75); C8 moved to 188³ and 752³; the suite's odd geometries wait for R13 |
| R13 | Six geometries of the frozen suite have an odd N (151 of 278 runs, the pilot `c00_L1334_N0315` among them): resolved by the N-GenIC patch of D36 once the campaign CHK1–CHK10 passes; the suite keeps its N | running (2026-11-19: patch written, campaign started) |
| R14 | GPU resources per box: each PKDGRAV3 geometry gets its own GPU count and memory from its N (134 B per particle); the 1701³ boxes (659.5 GB) may run on another machine later; setup refuses a run that does not fit | open (2026-11-19, user) |
| R15 | Questions of P5 on the PKDGRAV3 runs (branch `p5-pkdgrav3`, 2026-11-18): (a) the route of the initial conditions, (b) the memory of the 1701³ boxes at 134 B per particle, (c) radiation in the 0 eV run, (d) the light-cone maps per step | done (2026-11-19, user): (a) D36, (b) R14, (c) D34, (d) D35 |
| R16 | `jobs/deploy.sh` took the host of `sites/site.local.sh` over `PDN_SSH_HOST=kraken-gpu` given on the command line, so a deploy meant for kraken-gpu went to kraken-cpu (refused there by its live jobs) | done (2026-11-19, 846debe) |
| R17 | OAR on the kraken-gpu nodes refuses a request without GPUs (`/nodes=1/core=16`: "You must provide gpu or nodes descriptions"), so `certify --submit` and every PKDGRAV3 submission failed | done (2026-11-19, b3bf2cc: `/nodes=N/gpu=1` on the GPU nodes; the certificate of 846debe submitted by hand as OAR 224027) |
| R12 | A part of a run on another node found the `snapdir_NNN` links of the previous part and skipped their targets, so GADGET-4 could not write output 0 (c00 and c02 of 480 Mpc/h, 2026-11-18): `Nbody.prepare` now makes the targets on every start and replaces a link to another scratch directory (`test_a_part_on_another_node_makes_the_targets_of_the_links`) | done (2026-11-18, laptop; not yet deployed) |
| R9 | Disk of `halostats/modes`: one row of modes per bin of D19, and the adaptive bins of a large-N box outnumber the feasibility's 0.25-dex bins; measured on the pilot | open |
