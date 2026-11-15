# Session log

## 2026-11-15 — P1 committed and pushed, P2: stages, ledger, lock, status, fake and real codes

**Done.**
- P1 committed (953c682) and pushed with P0 on `origin/production-software`.
- P2, not committed yet:
  - `ledger`, `lock` (mkdir lock with heartbeat), `timing`, `provenance`, `codes` (GADGET-4 log, Rockstar server and clients, process groups ended on SIGTERM or SIGUSR2), `build` (GADGET-4 per Config hash), `status`, `sched` (local);
  - `stages`: setup, nbody (port of `run_chunks` with the ledger, D12 links, early phase, deadlines), finalise (last catalogue, mass shells, clean-up, manifest);
  - `io.rockstar` (out lists, distinct haloes), `analysis.output` (P_mm, modes, HMF at four mass definitions);
  - CLI `setup`, `run`, `status`, `next`, `ledger`, `suite tests`; `jobs/run_part.sh`; `nbody/*/build.sh`;
  - tier 1: fake GADGET-4 and Rockstar, 13 pipeline scenarios; docs pages *Stages of a run* and *Testing*.
- Tier 2 on the laptop (`~/data/prod_dmo_nbody_tests`, `c00_L0100_N0032`, 13 outputs): GADGET-4 built with CHEALPix in 7 s; the first real run caught two bugs the fakes hid:
  - GADGET-4 refused the light-cone (1 064 box replicas > 1 000) and exited with status 0; the stage failed it as designed. The depth now follows GADGET-4's count (D14), and the error quotes the log (R8).
  - Rockstar names its binary haloes `halos_<NNN>.<i>.bin` after the snapshot name; the clean-up globbed the number.
  - Rockstar refuses a number of writers that its `factor_3` does not split into three factors above 1 (4 on 4 cores); the writers per node now follow that rule.
- The 32³ run then went to the end in 8 min on 24 ranks: 14 product files, 13 catalogues, 10 mass shells (z ≤ 0.17), 120 haloes at 200m at z = 0, P_mm/(D² P_lin) of the lowest shell constant to 1 % from a = 0.39 to 1.
- `make check-codes` (tier 2, `tests/test_real_codes.py`): a 16³ run of six outputs with GADGET-4, Rockstar and CAMB, 54 s.
- `make check`: 147 tests, coverage 97.2%; docs build with `-W`.
- Rockstar's `OUTBASE` on `$PDN_RESTART` (D15); meshes and modes of the products (D16).

- P2 committed and pushed (ad87415).
- Merger trees in finalise: `config.ctrees` (port of `gen_merger_cfg.pl`), fake consistent-trees for tier 1; the real consistent-trees on the 32³ catalogues: 7 catalogues above 20 000 bytes, 3 tree files, 7 hlists, 107 haloes at z = 0 (120 in Rockstar's catalogue). P2 done.
- `make check`: 151 tests, coverage 97.3%.

- P1b started: `analysis.bias` (P_hm, P_hh at four mass definitions in adaptive bins of ≥ 200 haloes, as the user asked, b0 + b2 k² fit to k ≤ 0.08 h/Mpc), `analysis.conc` (c = R_Δ/r_s statistics per bin), `cosmology.radius`; schemas `bias/<mdef>` and `conc/<mdef>`; in the products of every output with haloes.
- `make check`: 154 tests, coverage 97.4%; `make check-codes` passes (51 s).

- Adaptive mass bins of ≥ 200 haloes (D17, the user's choice); committed and pushed (2be6cfd).
- `analysis.bnl` (β^NL, D18) using the products of output 0 for the initial field; `analysis.halotable`; 159 tests, coverage 97.6%; `make check-codes` passes. Not committed yet.

**Next.**
- Commit β^NL and the halo tables once the user agrees.
- P1b, the rest: quadratic and tidal bias, secondary bias, subhaloes and alignments (`wp1feas/halostats.py`), then the stacked profiles (`wp1feas/profiles.py`, the one kernel that needs the particles again).
- Then P3.
- P1b, the halo kernels; then P3 (Kraken env, OAR adapter, certify, pilot).

## 2026-11-15 — dev rebuilt with chealpix, P0 committed, P1 started

**Done.**
- `chealpix` added to `~/software/dev_env/environment-dev.yml`; `dev` rebuilt (44/44 checks), `prod_dmo_nbody` reinstalled editable (R5 on the laptop).
- P0 tested (53 tests, slow CAMB test, docs) and committed on branch `production-software` (6fbb16e).
- P1, not committed yet:
  - `cosmology` (growth factor, comoving distance), `linear` (CAMB P_lin, N-GenIC table, sigma_8 check);
  - `config` (Config.sh, param.txt, output lists, rockstar.cfg, run.json; D11–D13), light-cone policy added to `suite/suite.yaml` (sha256 9a852a3b…);
  - `io` (atomic writes, HDF5 store and schemas, multi-file snapshots and GADGET-4's file-to-node map);
  - `analysis` (interlaced CIC meshes with folding, spectra, HMF) and `parallel`;
  - 111 tests, coverage 98.3%, including chunk and rank invariance, the folding identity and a 2-rank `mpirun` test; docs pages *Configuration of a run* and *Product files*.

**Next.**
- P1, rest of the kernels: Rockstar binary reader, P_hm and P_hh per mass bin, b(k) and the k → 0 fit, concentration, profiles, β^NL, halo statistics, subhaloes, alignments, halo tables (port from `wp1feas/`).
- Then P2: the setup stage (P_lin tables and config through the CLI), the stage runner and the ledger.

## 2026-11-15 — repository set-up and suite specification (P0)

**Done.**
- Plan approved: requirements from paper I and B1, prototype from the feasibility study, decisions D1–D10 in `PLAN.md`.
- Repository rules as in ggah_mod and the feasibility study: hooks enabled, local files excluded through `.git/info/exclude`, no attribution trailers.
- `prod_dmo_nbody.suite`: the 27 cosmologies, the ten geometries, the 132 output times, run identifiers; `suite/suite.yaml` frozen (155 runs, $2.66\times10^{7}$ core-h, 3 480 H100-h; sha256 c8e76f4a…).
- `prod_dmo_nbody.site` and `sites/`, `jobs/_env.sh`: laptop, kraken-cpu, kraken-gpu, generic.
- CLI `prod-dmo-nbody site | suite generate|check|show | version`.
- 53 tests (paper tables, σ8 against CAMB to $4\times10^{-4}$), ruff clean, docs build with `-W`.

**Next.**
- P1: port `wp1feas/runs.py` (Config.sh, param.txt, rockstar.cfg) with the light-cone options and multi-file snapshots; P_lin through CAMB; atomic HDF5 store and product schemas; the mesh and spectra kernels with chunk-invariance tests.
- `chealpix` is missing from `dev` (R5): add it to `dev_env` once the user agrees to the rebuild.
