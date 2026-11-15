# Session log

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
