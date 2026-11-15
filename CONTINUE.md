# Session log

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
