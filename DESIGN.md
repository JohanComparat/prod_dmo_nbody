# Design: production software for WP1 (the DMO N-body suite) in `prod_dmo_nbody`

## Context

WP1 of the ERC CoG proposal UNCUT (`erc-cog-prop/B1/B1.tex:278-300`) runs its own dark-matter-only suite on GRICAD Kraken.
It uses GADGET-4 on the CPU nodes and PKDGRAV3 on the H100 nodes for the neutrino runs.
Haloes are found with Rockstar on every output, and a set of products is kept in place of the particles.
The suite is fixed by `ggah_mod_technical_paper/sections/23_appendix_halo_suite.tex` and `11_cosmology_results.tex:755-803`:
- 27 flat ΛCDM cosmologies (c00 Planck15/Uchuu, c01–c10 axial, c11–c26 corners over Ωm, Ωb, h, ns, As);
- nine ratio boxes per cosmology (20 particles at the lower edge of a window for dn/dM and b, 2 000 for c) and eight reference boxes at Planck (500 for dn/dM, 200 for b, 2 000 for c), every box from fixed amplitudes;
- the nine Planck ratio boxes rerun with PKDGRAV3 at Σmν = 0, 0.06 and 0.3 eV;
- 278 runs in all, each with 132 outputs from z = 49 to 0, analysed as they are written and then deleted;
- 4.7×10⁷ core-hours and 5 430 H100 hours.

Since 7 December 2026 (`PLAN.md` D39) the Ω_b and n_s axial cosmologies (c03, c04, c07, c08) keep only `L1334_N0315`: 246 runs and 4.46×10⁷ core-hours.

Since 9 December 2026 (`PLAN.md` D41, D44) a ratio box serves dn/dM and b from 200 particles at the lower edge of a window, and seven of the nine ratio boxes are replaced to keep their windows at that cut: the four galaxy boxes keep N in a side 10^(1/3) times smaller (`L0171_N1701`, `L0228_N1568`, `L0298_N1372`, `L0390_N1225`), and the three cluster boxes keep their side with 10^(1/3) times N (`L1334_N0686`, `L2034_N0875`, `L3103_N1120`).
`L1334_N0315`, whose runs were done, stays beside `L1334_N0686`: 272 runs, 4.86×10⁷ core-hours and 5 485 H100 hours (`docs/validation/ratio_variants.md`, `docs/validation/error_budget.md`).

These are the boxes of the amended suite (16 November 2026, `PLAN.md` D30; feasibility `docs/24_suite_errors.md`, `results/73_suite_amended_tables.json`), which replaced ten geometries and 155 runs that missed the tolerance on b.

The feasibility study (`cog-prop-wp1-feasibilty`) proved the chain on Kraken, on single-node boxes.
It left these open:
- multi-file snapshots, since I/O was 60 % of the cost at 16–38 MB/s on /bettik;
- multi-node GADGET-4 and multi-node analysis, since one output of the reference boxes of 252–1 679 Mpc/h takes 48–330 h on one node;
- OAR chains deeper than two jobs;
- a release format for emulator training.

This repository is the production version.
It is one installable package with a stage runner, site profiles driven by environment variables, a ledger of what is done, a test pyramid that certifies the code before core-hours are spent, and Sphinx documentation.

### Decisions taken with the user
- Tracking: an in-repo ledger plus a `status` CLI. `PLAN.md` holds the human milestones.
- Orchestration: our own stage runner with scheduler adapters (local and OAR; Slurm behind the same interface).
- Docs: Sphinx on ReadTheDocs, as for ggah_mod.
- The package is named `prod_dmo_nbody`, with the CLI `prod-dmo-nbody` and the environment prefix `PDN_`.
- Light-cones: HEALPix mass-shell maps written in-run in every run. This adds an I/O and disk line beyond the costed budget, measured on the pilot.
- Catalogues: the full Rockstar `out_*.list` files, gzipped, are kept for the 17 Planck runs (c00: eight reference and nine ratio boxes). The other runs keep products only.
- Product list: the B1 superset (`B1.tex:293-297`), already timed in the feasibility study: P_mm, P_hm and P_hh, linear modes, dn/dM, b, c and β^NL at vir, 200m, 200c and 500c, stacked density and velocity profiles, b2 and bs2, subhalo and alignment statistics, and halo property tables.

## 1. Repository rules (copied from ggah_mod and the feasibility repo)

- `.gitignore` is the ggah_mod one, plus `sites/site.local.sh`, `DEPLOYED_FROM`, `*.h5`, `*.hdf5` and `/data/`.
- Local-only files (assistant configuration, hooks, `COVERAGE_PLAN.md`) are listed in `.git/info/exclude`, never committed.
- The hooks of the feasibility repository (`commit-msg`, `pre-commit`, `pre-push`) are enabled with `git config core.hooksPath .githooks`; commits carry no attribution trailer.
- Tracking at session end: the Tracker of `PLAN.md` and a dated entry of `CONTINUE.md`; push only on request.
- Prose follows the house style and `~/software/ggah_mod_technical_paper/STYLE.md`.

## 2. Repository layout

```
pyproject.toml   README.md   CHANGELOG.md   CITATION.cff   LICENSE   Makefile   .readthedocs.yaml
PLAN.md (Tracker of milestones: MS1, D1.1–D1.6, stages)   CONTINUE.md (dated session log)
suite/suite.yaml                 # frozen design: cosmologies, geometries, runs, stages, light-cone and catalogue policy
sites/{laptop,kraken-cpu,kraken-gpu,generic}.sh  + sites/site.local.sh.example
nbody/                           # build scripts, patches and Config templates for the external codes (no source)
  gadget4/build.sh  rockstar/{build.sh,io_notipsy.c,stub_include/}  consistent_trees/build.sh
  pkdgrav3/{build.sh,measurelinpk_nbins.patch}  fftw/build.sh
jobs/                            # bash only, thin: run_part.sh, certify.sh, build_env.sh, deploy.sh, fetch.sh, _env.sh
prod_dmo_nbody/
  site.py        # PDN_* environment variables -> validated Site dataclass; host detection
  suite/         # design.py, geometry.py (smooth7 N, softening, M_min, nodes), spec.py (suite.yaml load/validate), runid.py
  cosmology.py   # particle mass, rho_m, P_lin through CAMB 1.6.6 (ggah_mod CambPk where present), growth without radiation
  config/        # gadget.py (Config.sh, param.txt, outputs.txt, light-cone definition), rockstar.py, pkdgrav.py, ctrees.py
  build.py       # one executable per Config hash, cached under $PDN_CODES/builds/<hash>
  stages/        # setup.py, ics.py, nbody.py (chunked run + restart), analyse.py, finalise.py, catalogues.py, export.py
  analysis/      # mesh.py (CIC, interlacing, folding), spectra.py, hmf.py, bias.py (+k->0 fit), conc.py, nfw.py,
                 # profiles.py, halostats.py, halotable.py, subhalos.py, alignments.py, bnl.py, lightcone.py
  io/            # snapshots.py (multi-file, chunked), rockstar.py, store.py (atomic HDF5), schema.py (product schemas)
  parallel.py    # mpi4py helpers; identical serial path without MPI
  sched/         # base.py, local.py, oar.py, slurm.py
  lock.py        # mkdir lock + heartbeat (BeeGFS-safe)
  ledger.py  status.py  budget.py (cost model)  gates.py (physics gates)  provenance.py  timing.py
  release.py     # consolidate products -> training tables
  load.py        # user-facing loaders for emulator training
  cli.py
tests/  unit/  integration/  pipeline/ (fake_gadget.py, scenarios)  cluster/  data/ (tiny golden products)
docs/   (Sphinx, MyST, furo)
.github/workflows/ci.yml
```

## 3. Software environment and dependencies

- **Laptop:** the `dev` env, with nothing new. `numpy<2.5`, scipy, h5py 3.16, mpi4py 4.1.2, numba 0.68, astropy, colossus, camb 1.6.6, classy, pyyaml, pytest, pytest-cov, pytest-xdist, ruff, sphinx, furo, myst-nb, sphinx-copybutton and sphinxcontrib-bibtex are all present.
- `pyproject.toml`, modelled on ggah_mod:
  - setuptools ≥ 77, MIT, Python ≥ 3.11;
  - deps: numpy, scipy, h5py, numba, pyyaml, astropy, colossus;
  - extras `mpi` = mpi4py, `cosmo` = camb, `dev` = pytest, pytest-cov, pytest-xdist and ruff, `docs` = the ggah_mod docs set;
  - `[project.scripts] prod-dmo-nbody = "prod_dmo_nbody.cli:main"`;
  - pytest markers: `slow`, `mpi`, `codes` (needs the built external binaries), `cluster` (Kraken only), `gpu`;
  - coverage: `branch = true` and `fail_under` starting at 85, raised to one point below the measured figure, as in ggah_mod.
- **Install:** `pip install -e .` into `dev`, done once and flagged to the user since it changes `dev`. The user's rule allows editable own packages, so `prod_dmo_nbody` goes into `~/software/dev_env/own-packages.txt`.
- **Possible new dependency:** GADGET-4 `LIGHTCONE_MASSMAPS` links against CHEALPix. If `dev` lacks it, `chealpix`/`healpix_cxx` from conda-forge go into `environment-dev.yml` and the rebuild waits for the user. `healpy` is only needed to read the maps in tests and is optional (`importorskip`).
- **Kraken:** `jobs/build_env.sh`, ported from `cog-prop-wp1-feasibilty/oarsub/build_env.sh`:
  - it builds a user-Miniforge env `pdn` pinned to the `dev` lock versions (gcc 15.3, Open MPI 5.0.11, FFTW 3.3.11, GSL 2.8, HDF5 1.14.6);
  - it is run once on each frontend, because `kraken-cpu` and `kraken-gpu` have separate homes;
  - `--gpu` adds the cuda-nvcc/boost set for PKDGRAV3.
  The cluster env is a cluster script, so the user's no-new-env rule for the laptop does not apply.
- **External codes:** they stay in `$PDN_CODES` (default `~/software/nbody_codes`).
  - `nbody/*/build.sh` record the commits (GADGET-4 6fb393b, rockstar-galaxies 18ac0a8, consistent-trees 7c20add, PKDGRAV3 dcce745f) and the flags.
  - GADGET-4 is built per Config hash, because NGENIC and PMGRID are compile-time.
  - CPU builds use `-march=native` and run on `cpumodel='AMD EPYC 9654'` only.

## 4. Site profiles and environment variables

- `prod_dmo_nbody/site.py` reads every `PDN_*` variable once, validates it and refuses to run with a message naming the missing variable.
- `prod-dmo-nbody site` prints the resolved profile.
- `jobs/_env.sh` sources:
  1. `sites/$PDN_SITE.sh`, which is committed and generic: paths built from `$HOME`, `$USER` and `$PDN_PROJECT`, with no account names;
  2. then the git-ignored `sites/site.local.sh` (project, ssh alias, overrides), following the emu_pk `site.sh.example` pattern.
  A variable already set in the environment wins.
- `PDN_SITE` is detected from the hostname prefix: `kraken-c*`/`kraken-cpu` → kraken-cpu, `kraken-g*` → kraken-gpu, otherwise laptop. A new laptop copies `site.local.sh.example` and sets `PDN_DATA`.

| Variable | Laptop default | Kraken default |
|---|---|---|
| `PDN_DATA` (persistent products, ledger) | `~/data/prod_dmo_nbody` | `/bettik/PROJECTS/$PDN_PROJECT/$USER/prod_dmo_nbody` |
| `PDN_SCRATCH` (snapshots, transient) | `$PDN_DATA/scratch` | node-local `/var/tmp/$USER/pdn` |
| `PDN_RESTART` (restart files, must outlive a job) | `$PDN_DATA/restart` | `$PDN_DATA/restart` (/bettik) |
| `PDN_CODES` | `~/software/nbody_codes` | same |
| `PDN_CONDA`, `PDN_ENV` | `~/software/miniforge3`, `dev` | `~/miniforge3`, `pdn` |
| `PDN_SCHEDULER` | `local` | `oar` |
| `PDN_PROJECT` (OAR project) | (none) | **required, no default** |
| `PDN_CORES_PER_NODE`, `PDN_MEM_PER_NODE_GB` | from `nproc` (with `env -u OMP_NUM_THREADS`), `/proc/meminfo` | 192, 672 usable |
| `PDN_CPU_CONSTRAINT`, `PDN_GPU_CONSTRAINT`, `PDN_CUDA_ARCH` | none, none, 120 | `cpumodel='AMD EPYC 9654'`, `gpumodel='H100'`, 90 |
| `PDN_MAX_WALLTIME_H` | none | 48 |
| `PDN_MPIRUN`, `PDN_SSH_HOST` | `mpirun`, — | `mpirun`, used by deploy/fetch from the laptop (`kraken-cpu`, an ssh alias) |

## 5. Suite specification and run identity

- `suite/suite.yaml` is generated once by `prod-dmo-nbody suite generate` from `suite/design.py` and `suite/geometry.py`, ported from `wp1feas/design.py:36` and the `smooth7`/geometry code in `scripts/09_kraken_suite.py`.
- It is then frozen and committed, with its sha256 recorded in every run's provenance.
- A test checks it against the 27-row and 10-row tables of `23_appendix_halo_suite.tex`, including the σ8 column, to 10⁻³.
- Run ID: `<cosmo>_L<LLLL>_N<NNNN>[_<code><mnu>]`, for example `c00_L0262_N1764` and `c00_L0262_N1764_pkd006` (the feasibility convention).
- Each run carries:
  - stage (planck, axial, corners, neutrinos) and priority;
  - code (gadget4 or pkdgrav3), nodes and seed (7272, shared phases);
  - its 132 output times (`runs.py:74 output_times_dt`, at most 100 Myr apart below z = 5);
  - the light-cone flag (all) and the catalogue policy (`full` for c00, `none` otherwise);
  - the predicted core-hours from `budget.py`, the cost model of `scripts/61_wp1_budget.py`.

## 6. Pipeline stages and stage runner

`prod-dmo-nbody run <run_id> --stage <s>` runs one stage.
Every stage is idempotent: it checks its preconditions and returns at once if its ledger record says `done`.
Writes are atomic (temp file + rename).

| Stage | Where | What |
|---|---|---|
| `setup` | laptop or frontend | writes `config/` (Config.sh, param.txt, outputs.txt, rockstar.cfg, light-cone definition, `run.json`), builds or reuses the executable, P_lin table (CAMB, ln10As solved for σ8), preflight checks |
| `ics` | job | N-GenIC 2LPT inside GADGET-4 at z = 49; for PKDGRAV3 the GADGET-4 ICs are converted (`snapshots.write_gadget2`) |
| `nbody` | job, N nodes | chunked GADGET-4 (port of `wp1feas/onthefly.py:219 run_chunks`): run to a stop file after k outputs, write restarts to `$PDN_RESTART`, analyse each output in the same allocation, resume |
| `analyse` (inside `nbody`) | same nodes | per output: Rockstar → products → gates → (catalogues kept if policy) → snapshot deleted |
| `finalise` | 1 node | checks all 132 outputs and the light-cone shells; consistent-trees for the Planck runs with catalogues; gzip; run manifest |
| `export` | anywhere | adds the run to a release (Section 8) |

Job mechanics carry every feasibility lesson (`CONTINUE.md`, `oarsub/run.sh`):
- The job body is wrapped in `{ ...; exit; }` so bash reads the whole file first.
- `set +u` is used around conda activation.
- The core count comes from `env -u OMP_NUM_THREADS -u OMP_THREAD_LIMIT nproc`.
- SIGTERM is trapped: the run's codes are killed and the lock released.
- The lock is a mkdir lock with host, pid and job, refreshed every 60 s. A lock from another host is stale after 600 s.
- The walltime reserve is max(2 700 s, 1.3 × chunk × mean output time + margin).
- At most two OAR parts are queued with `-a`. `prod-dmo-nbody submit --next` tops the chain up from the frontend, because compute nodes cannot run `oarsub`.
- `--name` is used, not `-n`.
- `deploy.sh` refuses a dirty tree or live jobs and writes `DEPLOYED_FROM`.
- `TimeMax` is never raised on restart.
- A run that reaches `TimeMax` with outputs missing fails.

Changes from the feasibility study:
- **Multi-file snapshots:** `NumFilesPerSnapshot` = nodes × 16, written to node-local `PDN_SCRATCH`, with `MaxFilesWithConcurrentIO` tuned. File i is read by the rank on the node that wrote it, using GADGET-4's deterministic file-to-rank map. This is verified by a 2-node test before any production run.
- **Multi-node GADGET-4:** `mpirun --hostfile $OAR_NODEFILE`, with nodes from `suite.yaml` (51, 32, 16, 7, 3, 2 or 1).
- **Multi-node Rockstar:** the server runs on the head node (its address from the nodefile, never `auto`), with readers and writers on all nodes. The `halos_*.bin` of output k−1 is kept until output k is linked, for descendants.
- **Multi-node analysis:** every product is a sum over particles. Each rank streams its own files in chunks (`profiles.read_rows` pattern), paints CIC meshes with interlacing at folding factors 1, 4 and 16 for high k, and accumulates halo-centred profile histograms against the broadcast halo list. The sums are combined with `MPI.Allreduce` and the FFTs run on rank 0. This needs no distributed FFT and no new dependency, and memory per rank stays bounded.
- **Light-cones:** GADGET-4 `LIGHTCONE` + `LIGHTCONE_MASSMAPS` (HEALPix shells, replication up to a z_max per geometry); PKDGRAV3 `bLightCone` with HEALPix maps. Shells go to `$PDN_DATA/runs/<id>/lightcone/`.

## 7. Testing so that no core-hour is wasted

Five tiers. `submit` refuses a production run unless tiers 0–3 passed for the deployed git hash and env lock (a certificate file in `$PDN_DATA/certificates/<hash>.json`).

0. **Unit (CI, under 60 s, `-m "not slow"`).** Each test asserts a number, an identity or a refusal message, as in ggah_mod's COVERAGE_PLAN rules.
   - Design and geometry: the paper tables, smooth7 N, softening L/(40N), M_min.
   - Config generation: golden files for Config.sh, param.txt and rockstar.cfg. The GADGET-4 constraints are checked: output spacing ≥ MaxSizeTimestep, memory per rank ≤ node memory at 250 B per particle, PMGRID = 2N.
   - Units, and P_lin growth without radiation.
   - Mesh: a Gaussian field recovers its P(k) and Poisson shot noise is recovered; the interlacing phase sign; folding equals the unfolded mesh where they overlap.
   - The HMF on a synthetic Poisson catalogue, the bias on displaced mocks, the k → 0 fit, the NFW concentration against colossus.
   - **Chunk and rank invariance:** every product is identical, to round-off, when the same particles are split into 1, 2, 7 or 16 pieces. This guards the multi-node path.
   - Store atomicity; schema validation refuses NaN, a wrong shape or missing units.
   - Site resolution and refusal messages; the ledger; the budget model against `61_wp1_budget.json`.
1. **Pipeline with fake codes (laptop, minutes).** `tests/fake_gadget.py` is ported, and the 15 scenarios of `tests/pipeline/run_series.sh` become pytest:
   - a rerun, a chain, a duplicate job, SIGKILL in GADGET-4 and in Rockstar;
   - a job too short, a foreign lock, an edit under a running job;
   - a fake `oarsub` for the OAR adapter;
   - the deletion gate never removes a snapshot whose products failed.
2. **Real codes, tiny boxes (laptop, `-m codes`, about 30 min).** GADGET-4 at 32³ and 64³ in 100 Mpc/h, Rockstar, light-cone maps, kept catalogues and consistent-trees, run end to end on 2 MPI ranks and on 1. The products agree between the two to tolerance, and against golden products in `tests/data/`.
3. **Kraken certification job (`prod-dmo-nbody certify`).** It runs tiers 0–2 in a job, because the frontend is too slow, and then a **2-node** 128³ run checking:
   - multi-file local-disk snapshots;
   - multi-node Rockstar;
   - Allreduce products equal to the 1-node run.
   A GPU variant runs on kraken-gpu for PKDGRAV3 at 64³.
4. **In-run gates (`gates.py`, every production run).**
   - *Preflight:* binary hash matches the Config, quota on /bettik and local disk covers the predicted products and catalogues, `PDN_PROJECT` is set, no live lock, walltime reserve rule.
   - *Canary:* the first part of every run stops after three outputs and checks low-k P_mm/(D² P_lin) within 2 %, particle count and mass, finite products, and the HMF within 30 % of Tinker08. A failure stops the chain and marks the run `failed-gate`.
   - *Every output:* GADGET-4's own `POWERSPEC_ON_OUTPUT` low-k ratio is checked, which catches the `TimeMax` bug (0.24 at z = 0), and the deletion gate requires all products valid and checksummed.
   - *Final:* 132 outputs, the light-cone shells complete, products against the feasibility Planck values (vir HMF 1.007 ± 0.003 of Comparat17, b0 0.989 ± 0.009 of Tinker10) as a regression.

`make check` runs tiers 0–1; `make check-codes` adds tier 2. CI (`.github/workflows/ci.yml`) runs tier 0 on Python 3.11–3.13 plus `sphinx -W`.

## 8. Organisation of the outputs for emulator training

```
$PDN_DATA/
  suite/suite.yaml (+sha256)            linear/<cosmo>/plin.h5, ngenic_pk.txt
  certificates/<git>.json               ledger/  (see Section 9)
  runs/<run_id>/
    config/   provenance.json (git, deployed hash, code commits, env lock, suite sha, host, jobs)
    products/out_<NNN>.h5               # one HDF5 per output, groups below
    lightcone/shell_<NNN>.h5            catalogues/out_<NNN>.list.gz, trees/  (Planck only)
    logs/  manifest.json (sha256 of every kept file)
  releases/v<MAJOR.MINOR>/
    cosmologies.csv  outputs.csv  MANIFEST.json  README.md
    hmf_<mdef>.h5  bias_<mdef>.h5  conc_<mdef>.h5  bnl_<mdef>.h5  accretion_<mdef>.h5  accretion_dyn_200m.h5
    pk_mm.h5  pk_hm_<mdef>.h5  pk_hh_<mdef>.h5  profiles_<mdef>.h5  halostats.h5  subhalos.h5  alignments.h5
```

- **Per-output HDF5 groups:** `/spectra/{mm,hm,hh,modes}`, `/hmf/<mdef>`, `/bias/<mdef>` (b(k), the b0 + b2 k² fit), `/conc/<mdef>`, `/bnl/<mdef>`, `/profiles/<mdef>`, `/halostats`, `/halotable`, `/subhalos`, `/alignments`, `/accretion/<mdef>`, `/accretion_dyn/200m`.
- Every dataset carries `units`, `mass_definition`, `z`, `a`, `run_id` and the estimator, as attributes. The schemas live in `io/schema.py` and are enforced on write.
- **Release tables:** each is indexed `(run, output, bin)`, with the cosmology vector θ = (Ωb, Ωcb, H0, ns, 10⁹As, w, wa, Σmν) in the `emu_hmf` order. They hold σ(M) and dlnσ/dlnM of the cb field, ν, ρ̄_cb (the conventions of `04_halos.tex:34-66`), Poisson and sub-volume covariances, and the particle count per bin, so that a resolution cut can be applied at load time.
- **Loaders:** `prod_dmo_nbody.load`:
  - `load_training_set("hmf", mdef="200m", zmax=2, min_particles=20)` returns arrays shaped for emu_hmf's `fsigma(sigma, theta, z)`;
  - `ratio_pairs()` pairs each cosmology with its Planck phase twin;
  - `run_products(run_id, out)`.
  A contract test, skipped when emu_hmf is absent, feeds a release to `emu_hmf`.
- **Release discipline:** `prod-dmo-nbody release build v0.1` is reproducible from the products alone. Its `MANIFEST.json` lists the inputs, hashes and code versions, and a release is immutable once tagged.

## 9. Tracking what is done and what remains

- **Ledger:** each stage and each output writes `$PDN_DATA/ledger/<run_id>/<stage>[_<NNN>].json`. A record holds: state (`pending`, `running`, `done`, `failed`, `failed-gate`), start and end, host, job id, git hash, core-hours, wall time, peak RSS (`/usr/bin/time -v`) and bytes kept.
- **`prod-dmo-nbody status`:**
  - aggregates the ledger against `suite.yaml`, per run: outputs done out of 132, core-hours used against predicted, last job, state;
  - aggregates per stage and overall: runs done, core-hours and H100-hours burnt against 4.7×10⁷ and 5 430, disk against budget;
  - flags anomalies: a heartbeat older than 10 min, a cost above 1.3× predicted.
  - `--write` produces `status.json` and `docs/status.md`.
- `prod-dmo-nbody next` lists the runs ready to submit, in stage order: Planck, then axial, then corners and neutrinos.
- `jobs/fetch.sh` pulls the ledger and products to the laptop. `budget refit` refits the cost model on finished runs.
- **`PLAN.md` Tracker:** the human-level items, with Status cells `open`, `running`, `done (date, where)` or `dropped (reason)`:
  - milestones MS1 (M12) and the D1.1 inputs (M7);
  - the stages and the software phases of Section 11;
  - the open risks: the C8 ratio-deficit test, the convergence above 500 particles, PKDGRAV3 against GADGET-4 twins.
- **`CONTINUE.md`:** a dated session log (`## YYYY-MM-DD — topic`, **Done.**, **Next.**), as in the feasibility repo.

## 10. Sphinx documentation

MyST, furo, autodoc with napoleon (NumPy), `fail_on_warning`, built on ReadTheDocs; `conf.py` and `.readthedocs.yaml` are modelled on ggah_mod.
The prose follows the house-style skill and `ggah_mod_technical_paper/STYLE.md`:
- British spelling, "we" for what was done, "this package" for the code;
- one sentence per line;
- no number typed by hand that the code produces. Tables are generated at build time from `suite.yaml`, `site.py` and the ledger snapshot by a small `docs/_ext` extension, as `ggah_tables.py` does.

Pages:
1. `index` (pulls install and quickstart from the README markers);
2. `install` (laptop with `dev`, Kraken CPU and GPU env build, a new laptop);
3. `sites` (the variable table, generated);
4. `suite` (the design and geometry tables, generated);
5. `runbook` (deploy, certify, setup, submit, monitor, recover from each failure state, fetch);
6. `stages` (files in and out of each);
7. `products` (HDF5 schema, units, mass definitions, estimators);
8. `using_outputs` (loaders, emulator examples);
9. `testing` (tiers, certification);
10. `status` (generated);
11. `api`;
12. `changelog`.

## 11. Order of work

| Phase | Content | Exit criterion |
|---|---|---|
| P0 | Section 1 rules, pyproject, Makefile, CI, docs skeleton, site.py, suite.yaml + tests | `make check` and `sphinx -W` pass; suite tables match the paper |
| P1 | Port and test cosmology, config, store, schema, analysis kernels, with chunk-invariance tests | tier 0 passes, coverage ≥ 85 % |
| P2 | Stage runner, ledger, status, local scheduler, fake-code pipeline, laptop end-to-end with real codes, light-cones and Planck catalogues + consistent-trees | tiers 1–2 pass on the laptop |
| P3 | Kraken env, deploy and fetch, OAR adapter, certify job; pilot `c00_L2896_N0420` (≈1.1×10³ core-h), compared with the feasibility products from the same seed | certificate issued; pilot products agree with feasibility; light-cone and catalogue disk measured |
| P4 | Multi-node: 2-node certification, then the two-node ratio boxes, then the reference boxes in increasing size | multi-node products match the 1-node run; cost within 1.3× of the model |
| P5 | PKDGRAV3 stage on kraken-gpu (node-local run directory, converters `snapshots.pkdgrav_to_arepo`) | GPU certificate; the 0 eV PKDGRAV3 run matches its GADGET-4 twin |
| P6 | Release builder, loaders, emulator contract test, data docs | release v0.1 of the Planck runs loads into emu_hmf |

Production then follows the stage order in `suite.yaml`, driven by `status` and `next`.

## Code to port from the feasibility repo (`cog-prop-wp1-feasibilty/`)

- Design and geometry: `wp1feas/design.py:36`, `wp1feas/runs.py:60-209` (times, max timestep, Config.sh, param.txt, rockstar.cfg), `wp1feas/onthefly.py:195,204,219`.
- Cosmology: `wp1feas/cosmo.py:14-28`, `products.py:132 growth`, `:142 plin_at`, `scripts/08_plin_ggah.py:47-84`.
- I/O: `wp1feas/snapshots.py:11-190`, `profiles.py:117 read_rows`, `hlist.py`, `halos.py`, `store.py:26-91`.
- Analysis: `spectra.py:74-153`, `bnl.py:93-236`, `halostats.py:62-109`, `nfw.py`, `profiles.py:204`, `halotable.py`, `products.py:181,284,292`, `subvol.py`, k → 0 fit in `scripts/66_bias_klimit.py`.
- Ops: `provenance.py:14-88`, `timing.py:24-75`, `oarsub/{run.sh,submit.sh,deploy.sh,fetch.sh,build_env.sh,env.sh}` (with the uncommitted SIGTERM and lock fixes in `run.sh`), `nbody/*/build.sh` and patches, `tests/fake_gadget.py`, `tests/pipeline/run_series.sh`.
- Costing: `scripts/09_kraken_suite.py` (smooth7, geometry), `scripts/61_wp1_budget.py` (cost model).

Ported modules are reorganised for streaming and MPI. `products.process` (`products.py:307`), which loads every particle at once, is replaced rather than copied.

## Verification

- `make check`, run as `pytest -m "not slow and not codes"` with coverage ≥ floor, plus `ruff check`.
- `make docs`: `sphinx -W --keep-going -b html docs docs/_build/html`.
- `make check-codes` (laptop, with built codes): `prod-dmo-nbody run test_L0100_N0064 --stage all --site laptop`, then `prod-dmo-nbody status` shows 132 out of 132 done, the products validate, and the 1-rank and 2-rank products agree.
- `prod-dmo-nbody suite check`: suite.yaml against the paper tables.
- On Kraken, `jobs/deploy.sh`, then `prod-dmo-nbody certify --site kraken-cpu` (and `kraken-gpu`); then the pilot run, with `status` and a comparison against `cog-prop-wp1-feasibilty` products of `c00_L2896_N0420`.

## Notes for the user (from reading the sources)

- The light-cone and Planck-catalogue choices add disk and I/O beyond the costed 4.7×10⁷ core-hours and 0.86 TB. The pilot (P3) measures both, and the proposal's budget line may need updating.
- The 0 eV PKDGRAV3 runs are kept, so there are 15 neutrino runs (`23_appendix_halo_suite.tex:9`). B2 lists only 0.06 and 0.3 eV.
- emu_hmf has no 200c weights today. The release provides all four definitions anyway.
- B1 cites GADGET-2 (Springel 2005) for GADGET-4 and gives Rockstar as ApJ 763, 18; the paper uses SpringelPakmorZier 2021 and ApJ 762, 109.
