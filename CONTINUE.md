# Session log

## 2026-12-21 — kraken-gpu freed of the waiting parts

**Done.**
- The user's request: the waiting jobs of this package on kraken-gpu deleted, OAR 230990 (pkd006, second part) and 230992 (pkd030, second part). OAR 230989 (pkd006) and 230991 (pkd030) still run; 230988 (pkd000) had ended; no watcher script runs there.

**Next.**
- 230989 (pkd006) and 230991 (pkd030) end at their 48 h walltime near 00:16 and 00:55 on 22 December, at about output 104 of 132 (101 and 102 done at 22:58 on 21 December).
- Re-submission, planned for later (the user): when the user says so, on kraken-gpu, `cd ~/software/prod_dmo_nbody_r28 && source jobs/_env.sh && pdn_activate`, then `python -m prod_dmo_nbody.cli submit c00_L1060_N1008_pkd006 --parts 1` and the same for `pkd030` (about 28 outputs and the finalisation, 14–15 h each; the certificates of 052b669 exist).
  Before it: check in the ledger that the last checkpoint of each run matches its last output done (`Pkdgrav.behind_restart`; else the first part fails at start, R21), and whether 230988 finished pkd000 (132 of 132) or it needs a part too.

## 2026-12-20 — dahu on the env dev

**Done.**
- ff75e8b pushed.
- Build OAR 1150991 failed too: `create.sh dev-full --force` needs `~/software/external/cigale`, absent on dahu. dahu now runs on `dev`, built from its lock (no capfit, no local checkout), which holds everything this package and the codes use (the laptop runs on it): `site.py`, `sites/dahu.sh`, tests, docs. make check: 361 passed, 1 skipped; check-codes: 1 passed.
- That change was committed by another session's `git commit` as dce3a85 ("tracking: CONTINUE, the build.sh fix was committed in ea0e420"), already pushed; the message does not name it.
- Certificates 1150992 and 1150993 and the pilot watcher of b27406b deleted; dce3a85 deployed to `~/software/prod_dmo_nbody_s5` on dahu (the deleted jobs still blocked `~/software/prod_dmo_nbody`). Build OAR 1151077 (`dev` from its lock, Rockstar, consistent-trees; log `~/software/build_dahu_1151077.out`), certificates OAR 1151078 (one node) and 1151079 (two nodes) after it; `~/software/pilot_dahu_2026-12-20.sh` (nohup, pid 1942645) submits `c00_L1334_N0315` from `prod_dmo_nbody_s5` once both exist.
- Those ids are void: the upload of the corrected build script ran after `pkill -f pilot_dahu_2026-12-20.sh` in the same remote command, which killed that shell, so OAR 1151077 ran the old script and removed the partial `dev-full` before solving it again. 1151077, 1151078 and 1151079 deleted; the right script uploaded; build OAR 1151082 (`create.sh dev --from-lock`, Rockstar, consistent-trees; log `~/software/build_dahu_1151082.out`), certificates OAR 1151083 (one node) and 1151084 (two nodes) after it, submitted with the env `sum_stat` (the jobs themselves use `dev`); the pilot watcher started again without `PDN_ENV` (pid 2034792, hash dce3a85). No `dev-full` remains on dahu.
- `jobs/fetch.sh` (f7b405c): the host and copy given on the command line win over `sites/site.local.sh`; `PDN_SSH_HOST=dahu PDN_REMOTE_REPO=software/prod_dmo_nbody_s5 jobs/fetch.sh` fetches into `$PDN_DATA/dahu/`.

**Next.**
- As in the entry below, with the job ids above.

## 2026-12-20 — dahu as a second CPU site (D46)

**Done.**
- The user's choice (D46): the GADGET-4 runs of `L2034_N0875`, `L1060_N1008` and `L3103_N1120` (69 runs, 1.51 million predicted Kraken core-hours) run on dahu; those of `L1334_N0686` on the laptop (another session runs them).
- dahu surveyed: Gold 5318Y nodes (49, 47 alive; 48 cores, 256 GB, about 360 GB SSD at `/var/tmp`), Gold 6130 (66, 58 alive) and 5218 (32, 31 alive) of 32 cores and 192 GB; `/silenus` 35 TB free, `/bettik` 95 per cent full; system Open MPI 5.0.7.
- b27406b: the site `dahu` (`PDN_DATA` on `/silenus`, `cpumodel='Gold 5318Y'`, 48 cores, 224 GB, two analysis ranks per node), `PDN_NODES_PER_SUITE_NODE` (4 on dahu, so a run of one Kraken node runs on four dahu nodes and needs the certificate on several nodes), `certify --submit --after`. make check: 361 passed, 1 skipped; check-codes: 1 passed.
- Deployed to `~/software/prod_dmo_nbody` on dahu (from a clean worktree: `PLAN.md` and `CONTINUE.md` held uncommitted changes). Sources of GADGET-4, rockstar-galaxies and consistent-trees copied from the laptop to `~/software/nbody_codes` on dahu (`COMMIT` in each).
- Build OAR 1150986 failed: `create.sh dev-full --from-lock` stops on `capfit==3.0.2`, no longer on PyPI (3.0.3 is). OAR 1150991 solves `dev-full` again (`--force`) and builds Rockstar and consistent-trees on a Gold 5318Y node (log `~/software/build_dahu_1150991.out`, marker `~/software/nbody_codes/build_dahu.done`). Certificates of b27406b after it: OAR 1150992 (one node), 1150993 (two nodes).
- `~/software/pilot_dahu_2026-12-20.sh` (dahu, nohup, pid 1037422) waits for both certificates, then submits `c00_L1334_N0315` (four nodes, one part); log `$PDN_DATA/logs/pilot_dahu_2026-12-20.log` on /silenus; gives up after 72 h.

**Next.**
- Read `build_dahu_1150991.out`, the certificate logs and `pilot_dahu_2026-12-20.log`. If the build failed again, the certificates fail too; fix and queue them again (`certify --submit [--nodes 2] --after <build>`).
- The maximum walltime of dahu is not known: the pilot asks for 48 h; a refusal shows in the pilot log.
- Compare the pilot's products with those of `c00_L1334_N0315` on Kraken; then, with the user's go, the first runs of D46 (`c00_L2034_N0875` first, 13 461 core-hours).
- `jobs/fetch.sh` and the status page read only one data directory: add the dahu ledger on /silenus, and a mirror to /bettik.
- dev_env: the lock of `dev-full` pins `capfit==3.0.2`, gone from PyPI (the user's repository; not changed from here).

## 2026-12-20 — R28 deployed to both frontends; PKDGRAV3 rebuilt on a GPU node

**Done.**
- With the user's go: 052b669 deployed to `~/software/prod_dmo_nbody_r28` on kraken-cpu (`PDN_ANALYSIS_RANKS=8`, `PDN_ANALYSIS_RANKS_PER_NODE=4` in its `sites/site.local.sh`) and on kraken-gpu; CPU certificates OAR 2050279 (one node) and 2050280 (two nodes) waiting.
- The certificates of 9adf6a0 on kraken-cpu had passed; its GPU certificate (OAR 230885) still waited behind other jobs, so it was deleted and the watcher `pkd_2026-12-19.sh` (pid 1704008) stopped, before either submitted anything.
- The PKDGRAV3 source on kraken-gpu (`~/software/nbody_codes/pkdgrav3`) is not a git checkout: `build.sh` skipped every patch without a word. `hdf5_nofilter.patch` applied there by hand (`io/fio.c.deflate9` kept); `measurelinpk_nbins.patch` was already applied. Fixed in `build.sh` (`patch -p1 -F 0`, no fuzz; refused when neither applied nor applicable; tested on non-git copies: applied, missing, applied again, a source that differs) and `nbody/_activate.sh` (finds `~/miniforge3` on Kraken); committed and pushed, not deployed (a deploy changes the hash the waiting certificates are of).
- The checkpoints of PKDGRAV3 are raw binary (`pkdCheckpoint`, `pkd.cxx`, asynchronous I/O), not HDF5, so the patched executable resumes the checkpoints of the former one (pkd000 at 119, pkd006 and pkd030 at 62); the GPU certificate asserts that a snapshot carries no filter, so the watcher submits nothing from an executable without the patch.
- The executable of 3 November (sha256 0000f174…) was built from the old `wp1feas` env; its `build/` is kept as `build.deflate9/`. In a clean directory the frontend kills `cc1plus` and `nvcc` at 16, 4 and 1 make jobs, so the build runs in OAR 230924 on an H100 node (`~/software/pkd_build_2026-12-20.sh`, log `$PDN_DATA/logs/pkd_build_r28.log`, marker `pkd_build_r28.done`).
- `~/software/pkd_2026-12-20.sh` (kraken-gpu, nohup, pid 2022858) waits for the build, queues the GPU certificate of 052b669, then with both certificates submits pkd000 (one part) and pkd006, pkd030 (two parts each) from `prod_dmo_nbody_r28`; log `$PDN_DATA/logs/pkd_2026-12-20.log`; it gives up after 72 h.
- `c00_L2713_N1875`: part 4 (OAR 2044425) ended at output 95 (96 of 132; outputs 68–95 at 3 620–5 370 s, of which products 2 496–4 109 s and Rockstar 302–351 s). The CPU certificates of 052b669 passed; with the user's go part 5 (OAR 2044426, 8555bee) deleted and submitted again from `prod_dmo_nbody_r28` (OAR 2050289, 3 nodes, 48 h, `--chunk 2`), so that outputs from 96 record `phases_s` and `steps_s` and carry the R27 fix.
- S6 in the Tracker: the new machine announced by the user.
- With the user's go, PKDGRAV3 boxes on the laptop (the patch makes their writes minutes instead of hours; memory is unchanged, 134 B per particle, `config/pkdgrav.py`): HEAD d2325f5 copied to `~/software/pdn_runs/prod_dmo_nbody_d2325f5` (`git archive`, `DEPLOYED_FROM`, run through `PYTHONPATH`, so edits of the repository do not reach the runs); `~/software/pdn_runs/n0686_2026-12-20.sh` runs as the systemd user unit `pdn-n0686` (MemoryMax=100G, no swap, Nice=19, CPUWeight=20; `PDN_MEM_PER_NODE_GB=95`, `PDN_ANALYSIS_RANKS=2`): the laptop certificate with the GPU tests, then `c00_L1334_N0686_pkd000` and its GADGET-4 twin `c00_L1334_N0686` (`run --stage all`), neither on Kraken; log `~/data/prod_dmo_nbody/logs/n0686_2026-12-20.log`, ledger `~/data/prod_dmo_nbody/ledger`. The laptop certificate of d2325f5 with the GPU tests passed (354 passed, none skipped, 1 011 s; `~/data/prod_dmo_nbody/certificates/d2325f5….gpu.json`), and `c00_L1334_N0686_pkd000` started at 09:49. The test cap of 40 GB cannot hold these: PKDGRAV3 needs 43 GB at 686³, and the analysis about 15 GiB of matter meshes per rank (686³ mesh, 3 folds × 2).

**Next.**
- Read `pkd_build_r28.log` and `pkd_2026-12-20.log`: the build's sha256, the GPU certificate, five submissions. If the build failed, `mv build.deflate9 build` restores the former executable.
- `c00_L2713_N1875` (OAR 2050289): read `phases_s` and `steps_s` of its first outputs (item 2); part 6 with the user's go.
- Laptop runs (`systemctl --user status pdn-n0686`, the log above): the certificate, then the first outputs' `steps_s`, `phases_s` and `peak_rss_gib`; the timing report of both runs with `tools/timing_report.py --data ~/data/prod_dmo_nbody --runs c00_L1334_N0686_pkd000 c00_L1334_N0686 --name timing_n0686`; their products go to `$PDN_DATA` on /hoyt for the releases (`jobs/fetch.sh` goes the other way: a copy to write).

## 2026-12-19 — timing of the pipeline and resource savings (R28)

**Done.**
- Timing in the output records: `steps_s` (inventory, PKDGRAV3's convert, Rockstar, products, gates, tidy, keep, delete, sha256), `phases_s`, `phases_cpu_s` and `phases_rss_gib` of the analysis (`timing.PhaseClock`, reduced over the ranks), `rockstar_server_wall_s`; `earlier_parts` keeps the parts of the jobs before in `nbody.json`.
- `tools/timing_report.py` writes `docs/validation/timing.md` (83 runs fetched on 14 December) and `timing_laptop.md` (c00 L0256_N0128, GADGET-4 and PKDGRAV3 on the laptop, `~/data/pdn_timing*`); `tools/bench_r28.py` writes `~/data/prod_dmo_nbody_validation/timing/bench_*.json`.
- Findings: PKDGRAV3 spends 98.5% of its time at 1008³ writing snapshots (deflate 9 in `newSet`, `io/fio.c`); `c00_L1334_N0315` spends 16% of its node-hours in GADGET-4 and 41% in the untimed rest of its outputs, its parts of a minute last 1.82 times GADGET-4's own total; `c00_L2713_N1875` 57% in GADGET-4, 30% in the products.
- Changes with identical results: `nbody/pkdgrav3/hdf5_nofilter.patch` (writes 283.6 to 7.1 s on 128³; the patched run departs from the unpatched as two unpatched runs do: 0.322 against 0.321 Mpc/h rms at z = 0), σ(M) per distinct radius (88.9 to 1.1 s), pyarrow reader (1.71 to 0.42 s), `ultimate_hosts` cell list (4.34 to 0.67 s), parallel slab sort (1.4× at 16 threads), meshes of ranks ≠ 0 freed after the reduce. Products of 12 outputs re-analysed with HEAD (f5370a5) and with these changes: 6 792 of 6 792 columns identical.
- PKDGRAV3 on the laptop rebuilt with the patch (`$PDN_CODES/pkdgrav3`). make check (fast tier, `-n 2`), check-codes (1 passed) and check-gpu (3 passed).
- Not taken: more Rockstar writers change the catalogue; threshold spectra from bins save about 100 s per output of the reference box; `ErrTolForceAcc` 0.005 was costed by the feasibility (17.6% saved, M200m −0.4%).

**Next.**
- The user's go: deploy this hash to a new copy on both frontends, certify, rebuild PKDGRAV3 with the patch on kraken-gpu (its build hash changes) and continue the PKDGRAV3 runs from it; read `phases_s` of a few outputs of `c00_L2713_N1875` to find the rest of its 3 600–5 180 s per output.
- Proposed: `--chunk 10` for the small boxes; the numba cache on the node's disk, to cut the launch of the analysis ranks (12–60 s per output on Kraken).

## 2026-12-19 — the GPU parts of 17 December; part 4 of the reference box at one rank per node

**Done.**
- OAR killed 230070 (pkd006, kraken-g3), 230072 (pkd030, kraken-g6) and 230074 (pkd000, kraken-g5) at 11:25:50 on 17 December (`CPUSET_CLEAN_ERROR`, nodes suspected); 230071, 230073 and 230331 took over on kraken-g2 at 12:33. Nothing was lost: 230070 and 230072 had reached checkpoint 29 (output 21), 230074 had finished outputs 79–89.
- The three jobs on kraken-g2 ended on PKDGRAV3's stop file with every output of their segments analysed, one attempt each, empty stderr:
  pkd000 at 112 of 132 (230331: outputs 90–111 in two segments of 40 152 and 40 295 s, then 2 750–2 970 s of analysis per output; growth 0.971–0.972, hmf 0.984–0.991 over outputs 92–111);
  pkd006 and pkd030 at 55 of 132 (230071, 230073: outputs 22–54 in three segments of about 39 800 s; 1 450–1 830 s of analysis per output at outputs 43–54; growth 0.981–0.983 and 1.003–1.004, hmf from 1.12 and 1.15 at output 35 down to 1.04 and 1.05 at output 54).
- The last checkpoints match the last outputs done (119 is output 111 of pkd000, 62 is output 54 of pkd006 and pkd030), so no output waits on a node and the next parts may run on any GPU node. No GPU job waits.
- `c00_L2713_N1875` part 4 (OAR 2044425, 8555bee, from 18 December 06:32, first node kraken-f1): output 68 started at one rank per node (`ranks_per_node` 1, no `ranks_killed_per_node`), as R26 intended; outputs 68–87 done at 3 620–5 180 s each against 8 730 s for output 67; growth 0.995–0.996, hmf 0.974–0.991; output 88 running at 15:00 on 19 December. Part 5 (OAR 2044426) waits.
- The peak per rank grows faster than the haloes: 377 GiB at output 68 (20.6 million haloes) to 472 GiB at output 87 (22.8 million), 4.6 GiB per output over outputs 79–87. It barely depends on the rank count (346–378 GiB at 6 ranks over outputs 60–65, 366–373 GiB at 3 ranks over 66–67), so every rank holds the same large structure; it is not the halo spectra (one mesh at a time) nor `Profiles` (shell sums only), and `ru_maxrss` does not say which phase. At this slope it reaches the 626 GiB (672 GB) of a node near output 121, and at one rank per node an OOM fails the output with no fallback.

- R27, the cause of the growth: `bnl.measure` (every rank, four mass definitions) calls `linear.sigma_r` on every halo above 50 particles, which built arrays of (haloes × 2 000 k), 16 kB per halo each.
  The growth is 16–17 GiB per million distinct haloes per rank in both `c00_L2713_N1875` (104 → 482 GiB at 22.9 million) and `c00_L1060_N1008_pkd000` (69 → 125 GiB at 3.5 million).
  Fixed in 9adf6a0: `sigma_r` takes the radii 4 096 at a time, bit-identical (tests of identity and of the traced peak). make check: 340 passed, 1 skipped; make check-codes: 1 passed.
- Node memory (oarnodes): kraken-c* 768 GB, kraken-f1–f12 and kraken-g* 1 536 GB; the 672 GB of `NODE_BYTES` is conservative. Part 5 at 8555bee should end near output 120 at about 640 GiB per rank, below the 715 GiB of a c-node.
- On e0eacec (no R26) every GPU output was first killed at 16 and 8 ranks (and 4 for pkd000): output 111 of pkd000 took 2 912 s against 1 523 s of products.
- 9adf6a0 deployed to `~/software/prod_dmo_nbody_r27` on kraken-cpu (analysis ranks 8 and 4 per node, as `prod_dmo_nbody_ref`) and on kraken-gpu; certificates OAR 2049659 (one node), 2049660 (two nodes), 230885 (GPU), waiting.
- With the user's go: `~/software/pkd_2026-12-19.sh` (kraken-gpu, nohup, pid 1704008) waits for the CPU and GPU certificates of 9adf6a0, then submits pkd000 (one part) and pkd006, pkd030 (two parts each) from `prod_dmo_nbody_r27`; log `$PDN_DATA/logs/pkd_2026-12-19.log`; it gives up after 48 h.
- dahu surveyed (32-core 192 GB and 48-core 256 GB nodes, Omni-Path, /bettik but no /hoyt); no boxes yet (the user), S5 in the Tracker.

**Next.**
- Read `pkd_2026-12-19.log`: five submissions. If a certificate failed, read its log; nothing was submitted.
- On the first GPU outputs from r27: `peak_rss_gib.max_rank` near 70 GiB at 4 ranks, `ranks_killed` absent after the first output.
- `c00_L2713_N1875`: 2044425 ends near output 96 on 20 December at 06:32, then 2044426 (8555bee). Part 6 from `prod_dmo_nbody_r27` only with the user's go.
- dahu (S5) when the user says so.

## 2026-12-17 — part 3 of the reference box; the PKDGRAV3 jobs of 16 December

**Done.**
- `c00_L2713_N1875` part 3 (OAR 1965028, kraken-c18, 15 December 00:12 to 16 December 22:36, exit 0, empty stderr): outputs 48–67 done, 68 of 132, one attempt each; growth 0.996–0.998 and hmf 0.990–1.046 over outputs 44–67.
- GADGET-4 stopped at a = 0.601635 (output 67, restart files of 16 December 17:43), so output 68 was never written and nothing waits on the nodes. No next part is queued.
- The analysis runs 3.6 times longer than GADGET-4 (131 023 s against about 36 000 s in the part), and the time per output rose from 5 240 s (output 44) to 8 730 s (output 67).
  The peak per rank grew from 111 GiB (output 20, 4.6 million haloes) to 373 GiB (output 67, 20.5 million haloes); the ranks were halved after kills for memory to 6 from output 40 and to 3 (one per node) from output 66.
  `Nbody.products` starts every output at `PDN_ANALYSIS_RANKS_PER_NODE` (4) again, so each output is first killed at 4 and 2 ranks per node: about 5 700 of the 8 730 s of output 67.
- kraken-gpu (`pkd_2026-12-16.sh` submitted all five jobs at 10:36 on 16 December): OAR 230070 (pkd006, kraken-g3), 230072 (pkd030, kraken-g6), 230074 (pkd000, kraken-g5) run; 230071 and 230073 wait.
- pkd000 at 88 of 132: segments of 11 outputs (PKDGRAV3 10.8 h, then about 2 700 s of analysis per output); growth 0.973–0.974 and hmf 0.989–1.010 over outputs 70–87.
- pkd006 and pkd030 wrote snapshots 0–29 again without analysing outputs 0–21 again, and reached checkpoint 29 (output 21) at 09:00 and 08:22 on 17 December; a snapshot takes about 51 min to write; pkd030 is in its third segment.
- R26 (the user's go): an output starts its analysis at the ranks the last output done ended with (`previous_ranks`, `start_ranks`; `ranks_per_node` and `analysis_ranks` in the records, half the last of `ranks_killed_per_node` in the older ones). make check: 338 passed, 1 skipped; make check-codes: 1 passed.
- 8555bee deployed to `~/software/prod_dmo_nbody_ref` on kraken-cpu, its `PDN_ANALYSIS_RANKS=8` and `PDN_ANALYSIS_RANKS_PER_NODE=4` set again in `sites/site.local.sh`; certificates OAR 2043138 (one node) and 2043139 (two nodes) waiting. The run's spec is the same in the suite of 21a2152 and of D44; its products from output 68 record the suite hash of D44.
- With the user's go, the next part of pkd000 submitted from `prod_dmo_nbody_r21` (`submit --next`): OAR 230331, after 230074.
- Certificates of 8555bee passed: OAR 2043138 (one node, 335 tests, 0 failures) and 2043139 (two nodes, 337 tests, 0 failures). With the user's go, two parts of `c00_L2713_N1875` submitted from `prod_dmo_nbody_ref` (`--chunk 2`, 48 h on 3 nodes each): OAR 2044425 and 2044426, waiting at 21:33.

**Next.**
- `c00_L2713_N1875` (OAR 2044425, then 2044426): check that output 68 starts at one rank per node (`ranks_per_node` 1 in its record, no `ranks_killed_per_node`).
- At one rank per node no further halving exists: watch the peak per rank (373 GiB against 672 GB per node).
- pkd000: OAR 230074 ends on 18 December at 15:52 short of 132; OAR 230331 follows it.
- pkd006 and pkd030: at about 11 outputs per 19 h, the two parts reach about output 60; two or three more parts each.

## 2026-12-16 — pkd006 and pkd030 from their initial conditions; one PKDGRAV3 writer (D45)

**Done.**
- State at 09:00: `c00_L2713_N1875` part 3 (OAR 1965028, kraken-c18, from 15 December 00:12) at 62 of 132; `c00_L1060_N1008_pkd000` (OAR 229728, kraken-g2, from 14 December 22:44) at 72 of 132.
- GPU certificate of e0eacec passed (OAR 229733, 333 passed).
- Benchmark 229734: one writer 184 and 223 s per output at 405³, 47 files 181 and 221 s, 8 files 181 and 222 s; one writer kept (D45).
- Probes: kraken-g1 (229783) holds only empty `snapdir_*` of pkd006, kraken-g3 (229784) nothing; outputs 22–32 of pkd006 and pkd030 are lost.
- With the user's go: checkpoints, maps, `run.par`, `restart.py`, the part logs and the records `nbody` and `output_033` of both runs moved to `$PDN_DATA/attic/2026-12-16_pkd_from_ics` (122 GB); outputs 0–21 and their Rockstar files kept.
- `submit` refused: a PKDGRAV3 run needs the CPU certificate of its hash as well as the GPU one. e0eacec deployed to `~/software/prod_dmo_nbody_e0e` on kraken-cpu, certificate OAR 2025087 waiting.
- `~/software/pkd_2026-12-16.sh` (kraken-gpu, nohup) waits for that certificate, then submits pkd006 and pkd030 (two parts each) and `pkd000 --next` from `prod_dmo_nbody_r21`; log `$PDN_DATA/logs/pkd_2026-12-16.log`.

**Next.**
- Read `pkd_2026-12-16.log`: three submissions. If OAR 229728 ended before the certificate, `--next` finds no running job; submit pkd000 without `--next`.
- Check that pkd006 and pkd030 write output 0 again and skip the analysis of outputs 0–21.
- `c00_L2713_N1875`: the next part after OAR 1965028 (about 70 of 132 by its walltime).

## 2026-12-15 — probe of the node-local snapshots of pkd006 and pkd030

**Done.**
- With the user's go, a probe (`~/software/probe_pkd_2026-12-15.sh` on kraken-gpu) lists `/var/tmp/<user>/pdn/<run>` of the three `L1060_N1008` runs and opens every `snap.*` with h5py.
- kraken-g2, through the allocation of OAR 229728 (`oarsh`) at 08:43: nothing of pkd006 or pkd030 (outputs 33–43 are gone); pkd000 holds `snap.00063`–`00072` (outputs 55–64, 20.4 GB each, every one complete, 1 024 192 512 particles) and was writing `snap.00073`.
- OAR refuses a job without a GPU on the GPU nodes (admission rule); probes on kraken-g1 (OAR 229783) and kraken-g3 (OAR 229784) wait, planned 16 December 00:34 and 01:14; output in `$PDN_DATA/logs/probe_pkd_kraken-g{1,3}.<job>.out`.

**Next.**
- Read the probes of g1 and g3. If `snap.000NN` of outputs 22–32 are there and complete, a part of pkd006 and pkd030 pinned to that node analyses them; otherwise start again from the initial conditions keeping outputs 0–21 (the user's go).

## 2026-12-14 — the reference box at 48 outputs; next part of L1060_N1008_pkd000

**Done.**
- `c00_L2713_N1875`: part 2 (OAR 1965027, 12 December 15:47 to 14 December 14:17, exit 0) resumed from `bak-restart.*` (a = 0.300457), wrote output 20 again and finished outputs 20–47, about one output per 100 min: 48 of 132. Part 3 (OAR 1965028) waits, start planned on 15 December at 02:25.
- `c00_L2034_N0405_pkd000` done (132/132, OAR 229329, exit 0); the accretion groups of c21 and c22 added (OAR 1964932, exit 0).
- `c00_L1060_N1008_pkd000` stopped at its walltime with 55 of 132 (OAR 228969). Its checkpoint 62 is output 54 (`nSteps` starts with 9), the last done, so no output waits on kraken-g2. With the user's go the next part submitted from `~/software/prod_dmo_nbody` (1c947c8): OAR 229728, waiting.
- `jobs/fetch.sh --no-catalogues` of `c00_L2713_N1875`, `c00_L1060_N1008_pkd000` and `c00_L2034_N0405_pkd000` (6 min 46 s; 48, 55 and 132 product files on the laptop).
- Pages written again: `status` (from `prod_dmo_nbody_d44`, the C8 suites of `$PDN_DATA/c8/`; files in `/tmp/pdn_dmo_xfer/status_2026-12-14`; 46 of 74 C8 runs done) and `simulations` (80 runs, 76 done, 4 461 product files).

- With the user's go on the to-do list: e0eacec deployed to `~/software/prod_dmo_nbody_r21` on kraken-gpu (deploy refused on `~/software/prod_dmo_nbody` while OAR 229728 waits there); GPU certificate OAR 229733 waiting (planned 15 December 11:26). OAR 229728 (planned 05:38) is left on 1c947c8: its checkpoint is output 54, the last done, so R21 cannot hit it.
- `tools/bench_pkd_write.sh`: PKDGRAV3 from a production run.par to output 1, one HDF5 writer against `bParaWrite = True` with one writer per thread and with 8 (`achIoPath` ending in `.{i}`, as `MSR::BuildIoName` and `pstWrite` name the files), each file set read back with h5py. Submitted on the run.par of `c00_L2034_N0405_pkd000` (405³, serial write 184–250 s): OAR 229734 waiting (planned 12:27), output `$PDN_DATA/tests/bench_pkd_write_2026-12-14/`.
- c21 and c22 fetched; `universality_stats` and `campaign` written again with the 27 runs of the c(M) set to z = 0: the corners predicted to 1.87 per cent on c (largest c15 3.42), 1.51 on f(ν); explorations index updated. CHK14 done.  make check: 333 passed, 1 skipped.

**Next.**
- `c00_L2713_N1875` (OAR 1965028): check that it resumes at output 48.
- Once certificate 229733 passes: the next part of `c00_L1060_N1008_pkd000` from `~/software/prod_dmo_nbody_r21` (`submit --next`), and later parts from there.
- Benchmark 229734: if several writers are much faster, the reader of `snap.<step>.<i>` in `prod_dmo_nbody.io.pkdgrav` (`raw_outputs`, `to_gadget`, `PKD_WRITING` in `codes.py`), then `bParaWrite = True` and `achIoPath` with `.{i}` in `config/pkdgrav.py` for new runs (a decision for `PLAN.md`); the running runs keep the parameters of their checkpoints.
- pkd006 and pkd030 (22 of 132): the probe of the node-local snapshots, or a start again from the initial conditions keeping outputs 0–21 (the user's go).

## 2026-12-12 — the jobs after the incident of 11 December on Kraken

**Done.**
- Found on Kraken, not logged before: 29fc066 (D44) deployed to `~/software/prod_dmo_nbody_d44` on 10 December and certified on one node (OAR 1959760, 329 passed), two nodes (1959761, 331 passed) and the GPU (229011, 332 passed).
- c21 and c22 `L0240_N0752` done (OAR 1957430, 1956684): the c(M) set holds 27 of 27 runs to z = 0.
- At 12:37–12:39 on 11 December an incident on Kraken killed every job of ours (OAR `CPUSET_CLEAN_ERROR` on kraken-g1, g2, g3 and kraken-c7, c21, c42; kraken-c7 still Absent on 12 December).
- `c00_L2713_N1875`: part 1 (OAR 1957840) did outputs 0–19 in 46.5 h (a = 0.300), 12 ranks, peak 103–112 GiB per rank, 2 000–2 450 s of analysis per output.
  Part 2 (OAR 1957842) ran GADGET-4 from 10:10 to 11:22 (a = 0.3128, stop file), then was killed while it analysed output 20 (ledger `running`).
  `restart.*` (11:22) lie past output 20 (a = 0.306629); `bak-restart.*` hold a = 0.300457, before it.
- `c00_L2034_N0405_pkd000` (OAR 228957) stopped at its 12 h walltime with 121 of 132 outputs; 2.4 h of the 10.6 h was analysis.
- `c00_L1060_N1008_pkd000`: the second part (OAR 228969) runs on kraken-g2, the node of the first, and found outputs 22–32 there; 33 of 132 done at a = 0.387 at 04:52.
- `pkd006` and `pkd030`: the second parts (OAR 228971, 228973) started on kraken-g2, ran PKDGRAV3 from checkpoint 40 to 51 for 11 h, then failed on R21: outputs 22–32 were written on the local disks of kraken-g1 and kraken-g3 by the first parts. Only checkpoint 51 is kept.
- PKDGRAV3 writes each snapshot through one HDF5 writer (`bParaWrite = False`, `prod_dmo_nbody/config/pkdgrav.py`): 3 270 s per output at 1008³, 250 s at 405³, 112 s at 315³, about 10 MB/s in each case. At 1008³ that is 120 h of the run's 132 outputs, against 30 H100-h predicted for the run.

- With the user's go: `c00_L2034_N0405_pkd000` resumed from `~/software/prod_dmo_nbody` on kraken-gpu (1c947c8; the D44 suite has no `L2034_N0405`), one part of 3 h (OAR 229329); its checkpoint 128 is output 120, the last done, so nothing waits on kraken-g3.
- With the user's go: `prod-dmo-nbody accretion --force` on c21 and c22 (OAR 1964932, `~/software/accretion_backfill_2026-12-12_c21c22.txt`, from `prod_dmo_nbody` at 1c947c8).
- `c00_L2713_N1875`: the user moved `restart.*` (a = 0.3128) to `$PDN_DATA/attic/2026-12-12_L2713_restart_past_020/` and renamed the 567 `bak-restart.*` (a = 0.300457) to `restart.*`, and submitted two parts from `prod_dmo_nbody_ref` (21a2152), `--chunk 2`, off kraken-c7, c21 and c42 (OAR 1965027, then 1965028); the permission check of the session refused both steps from here.
- R21 fixed (the user's go): `Nbody.behind_restart`, `Nbody.lost_at_start`, `Pkdgrav.behind_restart`; a job fails before PKDGRAV3 runs when outputs behind the last checkpoint are neither done nor on its node; test in `tests/test_pkdgrav.py`.  make check: 333 passed, 1 skipped.

**Next.**
- `c00_L2713_N1875` (OAR 1965027): check that GADGET-4 resumes at a = 0.300457 and writes output 20 again, and that output 20 is analysed.
- The user's go on the next submissions (proposed on 12 December): finish `c00_L2034_N0405_pkd000` (one GPU part of 3 h); `prod-dmo-nbody accretion --force` on c21 and c22, then a fetch and the c(M) page (CHK14).
- `c00_L2713_N1875` (only with the user's go): move `restart.*` to the attic, rename `bak-restart.*` to `restart.*`, settle the `running` records of `nbody` and output 20, submit from `prod_dmo_nbody_ref`.
- PKDGRAV3 writes: a benchmark of `bParaWrite = True` (and of the reader of its several files in `pkd_io`) on one GPU node before the `L1060_N1008` runs go on.
- pkd006 and pkd030: a probe of `/var/tmp/<user>/pdn/<run>/pkd` on kraken-g1 and g3 (and of outputs 33–43 on g2); without the snapshots, start again from the initial conditions keeping outputs 0–21.
- R21: a part should check for lost outputs before it starts the N-body code, not after its first segment (11 H100-h lost twice).

## 2026-12-09 — results of the jobs on aff8739; pages written again

**Done.**
- The 23 jobs of 8 December ran: c00–c19 `L0240_N0752` done (9 outputs each, no error in their logs), so 24 of 27 runs of the c(M) set; c20 (8 outputs), c21 and c22 (4 outputs) still run.
  1956683 (c21) ended in Error ("one or several nodes are not responding correctly"); OAR started 1957430 in its place.
- c06, c13 and c15 `L1334_N0315` closed their nbody stage and ran finalise (1956686–1956688, 15 s each): the D38 set is done, 27 of 27.
- `~/software/products_survey_2026-12-08.py` on Kraken (output `~/software/products_survey_2026-12-09.txt`): each of the 56 outputs written at aff8739 passes `store.check`, equals its ledger record in sha256 and size, and holds the four `accretion/<mdef>`.
- `jobs/fetch.sh --no-catalogues` (5 min 48 s). The four product files it reports unreadable on Kraken are the accepted gaps c04 out_032, c13 out_023, c15 out_013 and c17 out_008.
- Pages written again: `simulations` (72 of 76 runs done), `status` and `d38_L1334` (files from both frontends in `/tmp/pdn_dmo_xfer/status_2026-12-09`), `universality_stats` and `campaign` with the c(M) set down to z = 0.
- At z ≥ 0, `campaign.md` gives the eight corners removed predicted to 1.91 per cent on c (largest c26 3.85), against 0.59 at z ≥ 1. The Ω_b and n_s runs are still predicted to 0.35 per cent on c and 0.22 on f(ν).
- Fixed in `tools/campaign_page.py`: the frozen cost after D39; z and the tolerance verdict are now read from the data. Fixed in `tools/universality_stats_page.py`: three fixed sentences that the new data contradict. Hand-written numbers in `docs/explorations/index.md` updated.
- With the user's go, the accretion groups added to c00–c19 `L0240_N0752` (job 1957585 at aff8739, `--force`, 35–80 s per run): 95 outputs added or replaced, 45 found equal; the 180 outputs pass `store.check` and equal ledger and manifest (`~/software/accretion_check_2026-12-09.txt` on Kraken); fetched, and the 140 files of outputs 2–8 on the laptop hold the four `accretion/<mdef>`.
- `c00_L1334_N0315_pkd030` had no job because the GPU certificate of 3f493ac failed on a timing test (OAR 226113), not because of the gate (fixed and output 127 recorded done on 27 November).
  With the user's go: 1c947c8 deployed to kraken-gpu with `PDN_DATA=/bettik/...` in its `sites/site.local.sh` (the PKDGRAV3 runs and the 21 GB checkpoint 135 never moved to /hoyt), certified (OAR 228724, 317 passed); deployed from a worktree at 1c947c8 to `~/software/prod_dmo_nbody` on kraken-cpu, certified (1957657, 314 passed), the certificate copied to /bettik, where `submit` looks for both; the run submitted (OAR 228748).
- A certify job submitted by mistake on the old copy (1957647) was deleted.
- The status page lists no PKDGRAV3 run: the CPU frontend reads the ledger on /hoyt, and theirs is on /bettik.

- pkd030 finished (OAR 228748): 132/132, output 131 growth 1.003 and hmf 0.843; finalise took 3 709 s, hashing 20 GB of light-cone on /bettik.
- The analysis on several nodes would not fit a node for the reference boxes (69 GB of matter meshes per rank at 1024³, 16 ranks per node): `PDN_ANALYSIS_RANKS_PER_NODE` and the halving after a kill for memory (21a2152, make check 320 passed). Deployed to `~/software/prod_dmo_nbody_ref` with `PDN_ANALYSIS_RANKS_PER_NODE=4` and `PDN_ANALYSIS_RANKS=8`, certified on one and two nodes; with the user's go `c00_L2713_N1875` submitted (1957840 running, 1957842 waiting, `--chunk 2`).
- c20 `L0240_N0752` done (25 of 27 of the c(M) set).
- The PKDGRAV3 runs move to /hoyt: `~/software/pkd_to_hoyt_2026-12-09.sh` in OAR 1957946 copies runs, ledgers, job logs and GPU certificates and checks every manifest file by sha256 (about 8 MB/s from /bettik).

- D41 decided by the user (R1, proposals 1–3): `docs/validation/r1_cut.md` (`tools/r1_cut_page.py`, new functions of `prod_dmo_nbody.cancellation`) measures D on the product files: the C8 pairs agree within the tolerance plus 2σ at every cosmology from 100 particles (c15 −11.9 ± 2.3 per cent at 50–100), but no window resolves the tolerance, so the cut is 200 particles; two boxes of different volume differ by 1.2 per cent rms at 400–1000 particles (2.8 times the error).
- c20 `L0240_N0752`: the accretion groups added (job 1958149, 4 added, 3 equal; `~/software/accretion_check_2026-12-09_c20.txt`).
- The copy of the PKDGRAV3 runs to /hoyt (OAR 1957946, 12:03–14:20) checked the 6 665 manifest files of each of the three runs with 0 mismatches.
  The two `PDN_DATA` lines removed from `sites/site.local.sh` of the GPU copy, which now resolves /hoyt; `status` (files in `/tmp/pdn_dmo_xfer/status_2026-12-09b`) lists the three PKDGRAV3 runs done, 30 of 246 runs of the suite; status and D38 pages written again.
  c21 and c22 `L0240_N0752` at 6 of 9 outputs; `c00_L2713_N1875` at 0 of 132 at 15:00.
- At 19:45: `c00_L2713_N1875` at sync-point 75 (z = 14.9) after 8 h 20 min, about 6.5 min per step; snapshot 0 written (201 GB), restart files of 578 GB every 2 h; nothing is analysed before output 1 (z = 5), expected near 03:00 on 10 December. c21 at a = 0.740 (6 outputs), c22 8 of 9.
- A probe on kraken-g3 (OAR 228956) wrote 2 GB to /hoyt at 1.8 GB/s. `c00_L2034_N0405_pkd000` submitted (OAR 228957, 12 h), running from 20:01, past z = 5 after 16 min.
- D43 (the user's go): the three `L1060_N1008` PKDGRAV3 runs submitted, two parts of 48 h each (OAR 228968–228973). Under the cut of D41 the dn/dM windows of `L1334_N0315`, `L2034_N0405` and `L3103_N0512` lie below 200 particles.

- D42 decided by the user: the 16 corners stay.
- R1 proposal 4 done with the user's go: `docs/validation/error_budget.md` (`tools/error_budget_page.py`, `prod_dmo_nbody.suite.errors`, ported from the feasibility's scripts/70, 4 tests). At 20 particles the frozen geometries give the feasibility's 0.17, 0.11, 0.53 and 0.59 per cent. At 200 particles the suite misses the lower edge of the tolerance on b (0.38 against 0.193 per cent) and on the clusters' dn/dM (1.61 against 0.615), and no ratio box serves 10^10.5–10^10.95; every resolved window stays within the upper edge.
- The tolerance of `tools/r1_cut_page.py` was interpolated in mass between the edges of ranges that span k_max: corrected to the lower edge, 0.157 per cent below 10^13 Msun/h and 0.615 above (over √2); the cut stays at 200 particles (c21 now also fails at 50–100).
- Option 2 explored at the user's request: `docs/validation/ratio_variants.md` (`tools/ratio_variants_page.py`). Cluster boxes at 10^(1/3) times their N: clusters' dn/dM 0.53 per cent for 1.12e6 core-h and 50 H100-h. Galaxy ratio boxes with ten times lighter particles in a side 2.15 times smaller: every window resolved, dn/dM within the tolerance, b 0.46 per cent, 3.88e6 core-h with the clusters. b within the tolerance needs the full volume, 1.37e8 core-h.
- `c00_L2034_N0405_pkd000` on kraken-g3: outputs 0–3 done by 20:53 (about one per minute), growth gate 0.983 at output 1.
- D44 decided by the user (clusters at more particles, galaxy boxes at v = 0.1): `prod_dmo_nbody/suite/geometry.py` (`D44`, `D44_KEPT`, `RATIO_CUT`, `law_core_hours`, `geometries(d30=True)`), `spec.build` costs the new runs by the law; `suite/suite.yaml` generated again: 272 runs, 4.86e7 core-h, 5 485 H100-h. The budget page shows D30 at 20, 100, 200 particles and D44 at 200; the variants page reads the geometries of D30.
- The light-cone of a galaxy ratio box of D44 is shallower: GADGET-4's limit on box replicas stops `L0228_N1568` at z = 0.43, against 1.11 for `L0492_N1568`. make check: 332 passed, 1 skipped.

**Next.**
- Deploy the suite of D44 (`make check-codes`, `jobs/deploy.sh`, certificates on one node, two nodes and the GPU) before any ratio run of the new geometries; the copies running now (`prod_dmo_nbody_ref` at 21a2152, the default copies at 1c947c8) keep their suite until their runs end.
- Then the ratio boxes of D44: their release from D22 is the user's call.
- `prod_dmo_nbody.load.load_training_set` still takes `min_particles=20` by default; the ratio boxes now enter from 200 (D41).
- `c00_L2034_N0405_pkd000`: its first products, gates and wall time against the 0.55 H100-h of the cost model; then the `L1060_N1008` runs (30 H100-h each predicted).
- The user's decision on the shortfall of the error budget at 200 particles (`docs/validation/error_budget.md`): accept it, or change the ratio boxes; until then the ratio boxes stay under D22 (except the PKDGRAV3 runs of D43).
- The copies of the PKDGRAV3 runs on /bettik stay until the user decides to delete them (the mirror never deletes there).
- `c00_L2713_N1875`: the ranks per node, peak memory and wall time of the analysis of its first outputs (`ranks_killed_per_node`, `peak_rss_gib`), against the cost model.
- The user's review of the proposals for R1 and the corners.
- The user's decision on the eight corners (CHK15) now that the c(M) test reaches z = 0.
- c20–c22 `L0240_N0752` to z = 0, then the page of the c(M) set (CHK14) and the universality pages written again.
- `prod-dmo-nbody accretion ... --force` on c21 and c22 once they finish.

## 2026-12-08 — D40 on Kraken: a test run, and the first outputs of the c(M) set with the groups

**Done.**
- A test run on Kraken at aff8739, `c00_L0100_N0096` with 14 outputs (job 1956689, suite `$PDN_DATA/tests/accretion_L0100_N0096.yaml`): the three stages done, 14 of 14 outputs, none failed, no `accretion_history_reset`.
  `prod-dmo-nbody accretion --dry-run` reports 12 outputs the same as from the kept catalogues and one without group; 2 844 haloes are linked at z = 0.
- The c(M) set at 21:46 (`~/software/products_survey_2026-12-08.py` on Kraken, run on the frontend): 13 outputs written by the stage at aff8739 in seven runs, output 8 of c01, c05, c11, c12 and c15 (all five finished) and outputs 6 and 7 of c04 and c09.
  Each passes `store.check`, its sha256 and size equal the ledger record, and it holds every group of the outputs before and the four `accretion/<mdef>`; `accretion_dyn/200m` is in output 6 (from output 5, 338 035 and 342 561 haloes), the only pair of these within 0.25 crossing time of one.
  One `accretion_history_reset` per run, at its first output on the new code; the step takes 6.8 to 9.3 s after a reset and 2.2 s with the state.
- Fourteen N-body runs of the set are between a = 0.57 and 0.92, c19–c22 and the three `L1334_N0315` wait; no error in the job logs.

**Next.**
- Output 8 of c04 and c09: the first `accretion_dyn/200m` built from the state the stage carried (from output 6).
- The five finished runs c01, c05, c11, c12, c15 qualify for `prod-dmo-nbody accretion <run> --suite $PDN_DATA/c8/cm_L0240.yaml --force`, on the user's go.

## 2026-12-08 — D40 on Kraken: deploy, certificate, accretion groups of the finished runs

**Done.**
- With the user's go: cb45bd6 pushed to `origin/production-software`, deployed to `~/software/prod_dmo_nbody` on `kraken-cpu` after `make check-codes` (1 passed), and certified (job 1956649: 314 passed, none skipped).
- With the user's go: `prod-dmo-nbody accretion` on the 27 finished runs that held their catalogues on /hoyt, each with the suite of its product files (`~/software/accretion_backfill_2026-12-08.sh` and `.txt` on Kraken, logs in `$PDN_DATA/logs/accretion_backfill_2026-12-08/`).
  Job 1956653: the three test runs, the nine `L0480_N0188` runs and `c00_L1334_N0315` (129 outputs added, none at output 40, which Rockstar ran unlinked).
  Job 1956655: the 14 runs of 752³ particles (ten of the C8 pairs, c23–c26 of the c(M) set), 28 to 96 s each, 7 outputs added each.
  The files sampled pass `store.check`, and their sha256 equals the ledger record and the manifest.
- The first job refused the runs of 752³ particles: `Context.load` checked the 106.3 GB of their N-body against the 56 GB of a job on 16 cores. The second job gave that check the whole node; the command now loads its run without it (`Context.load(..., resources=False)`, aff8739).
- On the user's request, the 26 waiting jobs (all `Waiting`, one per run; their requests are in `/tmp/pdn_dmo_xfer/oarstat_before.json` on the laptop) were deleted and their runs submitted again on the latest code: aff8739 pushed, deployed to `prod_dmo_nbody`, `prod_dmo_nbody_cm` and `prod_dmo_nbody_hoyt` after `make check-codes` (1 passed), and certified (job 1956659: 314 passed).
  `PDN_ANALYSIS_RANKS=8` written again, with its comment, into `sites/site.local.sh` of the two job copies.
  The c(M) set, c00–c22 `L0240_N0752`: jobs 1956660–1956684 from `prod_dmo_nbody_cm` (one node, 48 h, `--chunk 2`); c00–c04 started at 15:52 on aff8739.
  c06, c13, c15 `L1334_N0315`: jobs 1956686–1956688 from `prod_dmo_nbody_hoyt` (one node, 8 h, `--chunk 2`).

**Next.**
- `jobs/fetch.sh` for the runs changed on Kraken, then `make -C docs simulations`.
- The c(M) set in progress: its outputs from now on hold the groups, the first of each run with `accretion_history_reset`; once a run is finished, `prod-dmo-nbody accretion <run> --suite $PDN_DATA/c8/cm_L0240.yaml --force` in a job completes the earlier outputs and the histories (the frontend allows 1 GiB).
- A job script `jobs/accretion.sh` in place of the one-off scripts on Kraken.
- The default copy `prod_dmo_nbody` holds no job, so it can be deployed again; the two job copies cannot while their jobs wait or run.

## 2026-12-08 — accretion rates of the haloes as a product (D40)

**Done.**
- D40, decided with the user: every output keeps `accretion/<mdef>` (the growth since the output before, in bins of the midpoint mass) and `accretion_dyn/200m` (Γ_dyn over one crossing time, the statistic of Bera & Diemer 2026), and `prod-dmo-nbody accretion` adds them to a finished run that kept its catalogues.
- `prod_dmo_nbody/analysis/accretion.py`, the two schemas, the state of the main branches in the nbody stage (`rockstar/mainbranch_<NNN>.h5`), the release families, `Ledger.annotate`; tests of tiers 0–2 (`tests/test_accretion.py` and the pipeline, release, ledger and real-code tests).
- CHK16 (`docs/validation/accretion.md`, `tools/accretion_page.py`, `make -C docs accretion`): on the 131 kept catalogues of `c00_L0200_N0256` and on a new laptop run, `c00_L0100_N0128` with every output and the real codes (`~/data/prod_dmo_nbody_validation/accretion_L0100_N0128`, 1 h 46 min).
  The groups of the stage equal those of the kept catalogues at 131 of 131 outputs; the median Γ_dyn follows Colossus `bera26` to −0.9 ± 0.7 per cent at 50–100 particles in the larger box.
- The cut of 50 particles that Bera & Diemer put on the progenitor lowers the median by 62 per cent at 50–100 particles, so the percentiles keep every distinct progenitor and `counts_min` holds the cut histogram.
- The documentation (products, stages, releases, testing, references, glossary, suite, scripts, explorations) and `PLAN.md` (D40, P7, CHK16, R25).
- `~/data/prod_dmo_nbody_validation/check_validation.py` stops on `KeyError: 'b0'` at the end of a validation run: it reads a dataset that `bias/<mdef>` no longer has. It lies outside this repository and was left as it is.

**Next.**
- The user's go for the deploy: `make check-codes`, `jobs/deploy.sh`, `prod-dmo-nbody certify --submit`. The runs in progress then write the groups from their next output, with `accretion_history_reset` once.
- The user's go for `prod-dmo-nbody accretion` on the finished runs of Kraken that kept their catalogues (c00, the C8 pairs, the c(M) set), then a fetch.
- R25: the finished `L1334_N0315` runs away from c00 have no catalogue, so they lack the product unless they run again; the memory of the state on a box above 752³ particles.
- The 16³ run of `make check-codes` forms its haloes at the last output, so it does not test Rockstar's links; a real-code test with links needs a box of 64³ particles or more.

## 2026-12-07 — page of the simulations run; first build on Read the Docs

**Done.**
- The references of `docs/references.md` checked against ADS (27 of 28 have a record) and the project links fetched; the link of CLASS replaced.
- The first build on Read the Docs (36451466, `latest` from `main`) stopped in `docs/_ext/pdn_tables.py`: the installed package has no `suite/suite.yaml` beside it. `docs/conf.py` now imports the package from the checkout.
- New page `docs/simulations.md` (`tools/simulations_page.py`, `prod_dmo_nbody/inventory.py`, `tests/test_inventory.py`): 76 runs under `$PDN_DATA/kraken-cpu`, 49 done, 4 298 product files, with the last ledger record of 6 December 2026 15:55.

**Next.**
- The user: in the Read the Docs project, set the default branch to `production-software` and build again.
- `c04_L1334_N0315` and `c17_L1334_N0315` each lack one product file on the laptop that the manifest lists on Kraken: fetch them again.
- `make -C docs simulations` after each fetch.

## 2026-12-07 — D39: four cosmologies leave the ratio boxes

**Done.**
- D39 decided by the user: c03, c04, c07 and c08 (the axial points in Ω_b and n_s) keep only `L1334_N0315`; `spec.DROPPED`, `suite/suite.yaml` regenerated (246 runs, 4.46e7 core-h, sha256 c725d7d2…), tests and pages brought to the new counts.
- 45b48d4 deployed to `~/software/prod_dmo_nbody` on `kraken-cpu` after `make check-codes` (1 passed), from a clean worktree; the copy now resolves /hoyt; its certificate is written (job 1953616); the status there gives 24 of 246 runs done.
- The waiting jobs of the c(M) set run from `prod_dmo_nbody_cm`, which is not redeployed.

**Next.**
- The eight corners (15 cosmologies, 3.91e7 core-h) when c00 `L0240_N0752` reaches z = 0.

## 2026-12-06 — documentation review for Read the Docs

**Done.**
- The site has five parts (Getting started, The suite and its runs, Products, Explorations, Reference); eleven new pages, among them `tutorial` (the laptop test run with its real outputs), `recovery` (each state of a run and what the operator does) and `explorations/index` (the ten validation pages with their question and result).
- `cli.md` is written from the argument parser at build time (`docs/_ext/pdn_tables.py`, tested in `tests/test_cli.py`).
- `suite`, `stages`, `runbook`, `sites`, `testing`, `products`, `configuration`, `using_outputs`, the README and `nbody/README.md` brought up to the code; `conf.py` links to `production-software`.
- R24: a release stops on an output with `gap` and on fetched product files without their modes.
- 7 December: "power spectrum" and "power spectra" written in full in the pages, the page scripts of `tools/`, the docstrings and the descriptions of the product datasets (`io/schema.py`, `analysis/bias.py`, `analysis/bnl.py`); the hand-written pages revised against `STYLE.md`; new page `references` and a *References* section in the README.

**Next.**
- The user: commit (the new pages and six figures are untracked), push, and set `production-software` as default branch and version of the Read the Docs project.
- R24 in `prod_dmo_nbody/release.py`.
- A page for CHK14 (the c(M) set) when c00 reaches z = 0.

## 2026-12-06 — state on Kraken; CHK13 on every tabulated product

**Done.**
- State on Kraken at 20:52: 24 of 27 `L1334_N0315` done (c06, c13, c15 have 132/132 outputs and wait for their last jobs 1920172, 1920434, 1920436), the 10 `L0480_N0752` done, 4 of 27 `L0240_N0752` done (c23–c26); 26 jobs waiting, none running, for more than 24 h; `docs/status.md` and `docs/validation/d38_L1334.md` refreshed.
- Products of every run fetched from /hoyt without catalogues (`PDN_REMOTE_REPO=software/prod_dmo_nbody_cm jobs/fetch.sh --no-catalogues`; the default copy `~/software/prod_dmo_nbody` on Kraken still resolves `PDN_DATA` to /bettik); 30 GB on the laptop.
- CHK13 third iteration (`docs/validation/universality_stats.md`): every tabulated product against c00, regression on the five parameters, splits in redshift and ν; CHK12 page rebuilt on the same runs.
- R23: the median X_off / R_vir of the products is not physical.
- CHK15 (`docs/validation/campaign.md`): Ω_b and n_s act through n_eff; D39 proposed (23 cosmologies now, 15 to decide), `suite/suite.yaml` unchanged.
- B2 of the proposal (`~/software/erc-cog-prop`, on the user's request): the WP1 paragraph rewritten from CHK13, in purple.

**Next.**
- D39: the user's decision; if taken, `suite generate`, deploy, certify.
- CHK15 again at z < 1 when c00 `L0240_N0752` reaches z = 0; f(ν) at fixed ν against the particle number (R1).
- Why the queue of kraken-cpu does not start our jobs (karma 0.12, no scheduled start).
- R23: read Rockstar's `Xoff` in one catalogue against `Rvir` (units, bound or all particles).
- CHK13 and CHK14 again when c00 `L0240_N0752` reaches z = 0.
- The analysis ranks from the particles and haloes of the output, not a constant of 16 (still open from 2026-12-05).

## 2026-12-05 — analysis memory; C8 restarts; c(M) set

**Done.**
- The 752³ analyses with 16 ranks ran out of memory (exit 137) at 1.3–1.5 million haloes: c04 (output 8), c06 (6), c07 (8), c21 (5), c26 (5) `L0480_N0752`; `PDN_ANALYSIS_RANKS=8` in `sites/site.local.sh` of `prod_dmo_nbody_hoyt` and `prod_dmo_nbody_cm` on Kraken (git-ignored; lost on the next deploy).
- With the user's go, the five started again from their initial conditions from `prod_dmo_nbody_cm` (records in `$PDN_DATA/attic/2026-12-05_from_ics{,_2}`).
- The c(M) set (CHK14): 23 of 27 running at 10:10, 13 at z = 1 after 5–8 h, no output failed, 4–8 min of analysis per output, up to 1.19 million haloes at z = 1.
- With the user's go, `~/software/stop16_2026-12-05.sh` sends OAR's checkpoint signal to each c(M) job started before 06:40 (16 ranks) once its GADGET-4 part runs and has written no snapshot; the queued next part continues with 8 ranks (log `$PDN_DATA/logs/stop16_2026-12-05.log`); c00 and c03 stopped cleanly at 10:24.
- c(M) at z = 3–5, haloes of at least 100 particles (scratch script, not in `docs/`): c at fixed ν follows σ8 (−13.7 to +16.6 per cent at z = 3), Diemer & Joyce (2019) give the sign and 30–60 per cent of the size; at fixed mass, Ω_m = 0.309, c06 +10.5 ± 0.2, c10 +2.1 ± 0.2 per cent.
- `jobs/fetch.sh` runs Python on the frontend with `OMP_NUM_THREADS=1` (1 GiB per user on kraken-cpu).

**Next.**
- A code fix: the analysis ranks from the particles and haloes of the output, not a constant of 16.
- CHK14: the c(M) page once the set reaches z = 0, with the 2 000-particle cut.
- c06, c13, c15 `L1334`: their last jobs are still waiting.

## 2026-12-04 — data moved to /hoyt; restarts and accepted gaps

**Done.**
- `PDN_DATA` on Kraken is `/hoyt/PROJECTS/pr-cosmo/<user>/prod_dmo_nbody` (c1b4fa0, deployed to `~/software/prod_dmo_nbody_hoyt`, certificate job 1911973); the test runs `c00_L0100_N0016`, `N0032` and `N0064` wrote their 6 products on /hoyt.
- Every run copied from /bettik to /hoyt by `~/software/hoyt_move.sh` and `hoyt_resume.sh` (log `$PDN_DATA/logs/hoyt_move_2026-12-04.log`); the first script deleted held jobs and submitted at once, which OAR refused while the deleted job was still listed, so 19 runs were left without a job for an hour; the second waits for the deletion.
- Daily mirror from /hoyt to /bettik at 03:30 in the crontab of kraken-cpu (`~/software/hoyt_mirror.sh`), against the 60-day purge of /hoyt.
- `L1334_N0315` done: c01–c05, c07, c09–c12, c14, c18–c26.
- With the user's go: c00, c08, c16, c17 `L1334_N0315` and c21 `L0480_N0752` start again from their initial conditions (their failed outputs had used their three attempts on the empty halo files and their snapshots are gone; c21 had no halo files of output 2 and lost output 3): restart files, part logs and failed records in `$PDN_DATA/attic/2026-12-04_from_ics`; two parts each, OAR 1921472–1921570.
- With the user's go: gaps accepted and recorded done with `gap` in the ledger: c06 out_031 (snapshot lost), c13 out_023 and c15 out_013 (products damaged); their waiting jobs (1920172, 1920434, 1920436) finish the runs.

- Evening: c16, c17 `L1334_N0315` and c07, c26 `L0480_N0752` failed on products not yet copied to /hoyt (or, for c26, the missing halo files of output 2) and start again from their initial conditions (`~/software/redo_2026-12-04.sh`, records in `$PDN_DATA/attic/2026-12-04_from_ics_2`).
- 20 of 27 `L1334_N0315` runs done and fetched with c00 to output 121; status, D38 and universality pages refreshed (62ac820).
- CHK13 second iteration with the `L1334` runs (`docs/validation/universality_stats.md`); the page now summarises each geometry apart (its 752³ conclusions had quoted ranges over the `L1334` runs too).

- Merger trees start at the last output whose Rockstar ran unlinked (c255d7e, pushed); deployed to `~/software/prod_dmo_nbody_cm` with the c(M) set CHK14 (certificate job 1931805); c00 `L1334_N0315` finalises from it.
- /hoyt against /bettik, median analysis wall time per `L1334` output: 82–105 s against 104–162 s, Rockstar 20–22 s against 24–37 s.

**Next.**
- CHK14: check the submission of the 27 runs and of c00 `L1334` finalise in `$PDN_DATA/logs/cm_2026-12-04.log`.
- CHK13: is the f(ν) departure at low σ8 the interpolation of c00 in the tail? Rerun when c00 `L1334` reaches z = 0.
- c04 `L0480_N0752`: the analysis of output 8 was killed by memory (exit 137); OAR 1920559 retries it; if it fails again, the memory of the analysis.
- The first mirror on 5 December 03:30: check it.
- Refresh `docs/status.md` and the D38 page when the `L1334` runs end; then CHK13.

## 2026-12-04 — c04, c09, c11 from their gaps; R21 deployed

**Done.**
- The gaps of c04 out_032 and c17 out_008 are accepted.
- `Nbody.rockstar` runs an output unlinked (`STARTING_SNAP = k`) when the binary haloes of the output before it are gone while that output is done (`rockstar_linked` False in the ledger); read in `fun_times.c` and `server.c` of rockstar-galaxies that a snapshot equal to STARTING_SNAP loads no previous haloes.
- c04, c09, c11 `L1334_N0315`: waiting part 2 jobs deleted (1876214, 1876346, 1876360); restart files, part logs and the records from output 33 (c04) and 29 (c09) on moved to `$PDN_DATA/attic/2026-12-04_gaps`.
- 35879df deployed to `~/software/prod_dmo_nbody_r21`; certificate job 1904520; `~/software/gaps_2026-12-04.sh` submits the three runs when the certificate exists (log `$PDN_DATA/logs/gaps_2026-12-04.log`).

- The restarts failed at snapshot 000 (`my_H5Fcreate`, links of outputs done to another node's disk); fixed in 7125c2b, deployed to `prod_dmo_nbody_r21`, certificate job 1904651; `~/software/ics_2026-12-04.sh` submits the 14 runs from their initial conditions when it exists (log `$PDN_DATA/logs/ics_2026-12-04.log`); 14 waiting jobs on the old code deleted.
- `docs/status.md` and `docs/validation/d38_L1334.md` refreshed at 2026-12-04 06:58; the fetch mirrors the ledger.

**Next.**
- Check the certificate and the submission; the other runs still run from `prod_dmo_nbody_c8` without R21: their next parts should go from `prod_dmo_nbody_r21`.

## 2026-12-03 (night) — fetch of products only

**Done.**
- `jobs/fetch.sh` brings the products without their stored Fourier modes (staged on the cluster in `$PDN_DATA/fetch_stage`) and leaves out light-cone shells and the validation directory unless asked; the laptop copy went from 156 GB to 17 GB with the 27 `L1334_N0315` runs.
- Six products are unreadable on Kraken: c04 out_032 and c17 out_008 recorded done (damaged after their write, R22), c03 out_036, c09 out_029, c13 out_023, c15 out_013 recorded failed.
- `docs/validation/universality.md` regenerated: the 27 `L1334_N0315` runs reach z = 0 but contribute no bin (47–56 particles in the lowest bin, cut at 100).

**Next.**
- Decide what to do with the two damaged done outputs (c04, c17) and with c04, c09, c11.
- Deploy and certify R21 in a new directory.

## 2026-12-03 (evening) — D38 read, 11 runs from their initial conditions, R21 in code

**Done.**
- Read at 17:40: 10 `L1334_N0315` runs done (c14, c18–c26); c06, c13, c15 running; 14 failed: Rockstar stopped on the halo files of an output never analysed after a resume (R21), truncated restart files (`my_fread`), and a /bettik window at 16:24–16:33 on three nodes (R22); c07 752³ failed in part 1 on `my_H5Fcreate`.
- With the user's go: c00, c01, c02, c03, c05, c07, c08, c10, c12, c16, c17 started again from their initial conditions, keeping their outputs done and Rockstar files: restart files, GADGET-4 part logs and failed records moved to `$PDN_DATA/attic/2026-12-03_from_ics`; their waiting part 2 (and two new jobs for c00, OAR 1887717, 1887782) run them.
- R21 in code: `Nbody.lost_before`; an output after one lost fails before Rockstar with the reason; not deployed.
- `tools/d38_page.py` writes `docs/validation/d38_L1334.md`: the analysis of a run done takes 958–1250 core-h of node time, 1.8–2.3 times the prediction for the whole run.
- `docs/status.md` refreshed (inputs `~/data/prod_dmo_nbody/kraken-cpu/status/2026-12-03/`); fetch of the 27 runs to the laptop running.

**Next.**
- c04, c09, c11 `L1334`: outputs missing between outputs done (33, 29, 30); analyse again from the first of them (move the later records, start from the initial conditions); the user's go.
- When the fetch ends: `tools/universality_stats_page.py`, `tools/universality_page.py`; commit the pages.
- Deploy and certify R21 when no job waits in `prod_dmo_nbody_c8` (or in a new directory); correct the cost model of the analysis.

## 2026-12-03 — second wave of D38 and the C8 dimension tests

**Done.**
- Certificate of 7a409ed issued (OAR 1872454); `~/software/wave_2026-12-02.sh` on kraken-cpu submitted from 10:51 until GRICAD's cap of 50 waiting jobs per user refused the rest (log `$PDN_DATA/logs/wave_2026-12-02.log`).
- With the user's go: part 2 of c18–c23 `L1334_N0315` deleted (they need 10–20 outputs, one 8 h part); c06 (h = 0.8), c07 (n_s = 0.92) and the new c04 (Ω_b = 0.06, suite `$PDN_DATA/c8/c8_L0480_omb.yaml`) at 752³ in 480 Mpc/h queued, OAR 1876588–1876594: the dimension tests of CHK13.
- `~/software/fill_2026-12-03.sh` on the frontend queues, as the cap allows, c25 `L1334` part 1, c21 and c26 752³, c26 `L1334`, then the next parts of c24 and c25 (log `$PDN_DATA/logs/fill_2026-12-03.log`).
- CHK13 corrected: c at fixed ν depends on A_s as well as Ω_m (c10 +4.1 per cent); matching σ8(z) to a c00 output overshoots (c01 −3.5 at the same z, +29.8 at the same σ8). B2 of erc-cog-prop has a paragraph on what σ(M) carries (uncommitted there, 8 pages against 7).

**Next.**
- Check both logs; a restart of the frontend kills the fill script (start it again with `setsid nohup`).
- Fetch c24 and c26 `L1334_N0315` again (cut on 2 December).
- When c06, c07, c04 752³ end: `tools/universality_stats_page.py`; drop a dimension from c or dn/dM where the offset at fixed ν is zero.

## 2026-12-02 — D38 jobs ended, resubmission prepared, universality of every halo statistic (CHK13)

**Done.**
- Read at 06:54: the 27 `L1334_N0315` jobs ended at their 8 h walltime; none done; c18–c26 at 112–122 of 132 outputs, c14 88, c16 96, c01 46, c02 38; 12 failed on the /bettik window of 17:40–17:58 (R22), c04 and c11 stale; `docs/status.md` refreshed (inputs in `~/data/prod_dmo_nbody/kraken-cpu/status/2026-12-02/`).
- `jobs/fetch.sh` of the 27 runs started (products, about 100 GB on Kraken; 30 GB on the laptop at the time of writing).
- With the user's go: the ten failed output records (c00 040, c03 036, c05 032, c06 031, c08 030, c09 029, c12 026, c13 023, c15 013, c17 010; /bettik read errors such as "bad object header version number") moved to `$PDN_DATA/attic/2026-12-02_failed_outputs`; their restart files are complete and older than the failed output.
- c07 `L1334_N0315`: 53 of 192 `restart.*` (cut by /bettik); the partial set moved to `$PDN_DATA/attic/2026-12-02_partial_restart`, the 192 `bak-restart.*` renamed `restart.*`.
- With the user's go: the four waiting C8 752³ parts (OAR 1842487, 1842491, 1842582, 1842585) deleted; 7a409ed deployed to `~/software/prod_dmo_nbody_c8`; `make check-codes` passed; certificate OAR 1872454 queued.
- CHK13: `ratio_rows`, `conc_rows`, `hmf_rows`, `multiplicity`, `ref_at`, `offset_at` in `prod_dmo_nbody/analysis/universality.py`; `tools/universality_stats_page.py` writes `docs/validation/universality_stats.{md,json}` and figures; predictions of Tinker10, Tinker08, Diemer & Joyce 19 and Bhattacharya13 through colossus on the same bins; literature statements checked against the abstracts (arXiv 1001.3162, 0803.2706, 1112.5479, 1809.07326, 2011.08858).
- The c00 reference of the precise statistics is interpolated between its bins: a quadratic in ln ν left a false drop of f(ν) above ν = 2.4 in every cosmology.
- `make check`: 282 passed.

**Next.**
- When the certificate of 7a409ed is issued: submit the 27 `L1334_N0315` runs (8 h, `--chunk 2`, two parts) and the four C8 752³ runs c06, c07, c21, c26 (two parts) from `~/software/prod_dmo_nbody_c8`; record the OAR ids in D38.
- When the fetch ends and again when the D38 runs reach z = 0: `python tools/universality_stats_page.py` and `tools/universality_page.py`.
- Decide whether c and β^NL are emulated with an Ω_m dependence at fixed ν.

## 2026-12-01 (evening) — /bettik faults, waits and new tries in the nbody stage (R22)

**Done.**
- Read at 18:55: no L1334_N0315 run done; 13 running (c01, c02, c14, c16, c18–c26), 11 failed on /bettik I/O (c00, c03, c07, c08, c09, c10, c12, c13, c15, c17, c11 with an empty ledger record); c06 and c07 752³ stopped at output 2 (`my_H5Fcreate`), c26 and c21 752³ ended at 17:40 by a Remote I/O error on the close of GADGET-4's log; their next parts queued (OAR 1842487, 1842491, 1842582, 1842585).
- c06, c07, c26 188³ fetched to `~/data/prod_dmo_nbody_validation/c8_L0480/data/runs/`.
- Two empty ledger records deleted with the user's go (`c04_L1334_N0315/output_033.json`, `c11_L1334_N0315/output_030.json`); `status` reads again.
- The faults of /bettik come in windows of minutes on every node at once (R22); our runs hold 834 GB of its 3.3 PB.
- R22 in code: `Pace.io_wait_s` (300 s, 900 s) before a new try of a failed output and of a part whose log shows an I/O error; `codes.wait` survives a failed close of the log; four tests. `make suite-check test`: 271 passed (lint fails on the uncommitted `analysis/universality.py` of another session).

**Next.**
- `make check-codes`, deploy and certify, with the user's go; then resubmit the 11 failed L1334 runs.
- A ticket to GRICAD with the five windows of R22.

## 2026-12-01 — universality of the halo bias in ν (CHK12)

**Done.**
- `prod_dmo_nbody/analysis/universality.py` (cut at 100 particles, σ(M) from the `bnl/sigma` table of each output, reference b(ν) and offsets, β^NL comparison) and `tests/test_universality.py`.
- `tools/universality_page.py` writes `docs/validation/universality.{md,json}` and its figures from the C8 runs at 480 Mpc/h (c00, c01, c02, c10, c15 at 752³; c00, c01, c02, c06, c07, c10, c21, c26 at 188³); L0120 has no bin above 100 particles.
- At fixed ν, b of every 752³ cosmology agrees with c00 within 0.6 per cent (`mean_hm`), against −29 to +182 per cent at fixed mass; at 188³ the high-σ8 corners c21 and c26 sit +3.1 ± 0.9 and +2.5 ± 0.9 per cent high.
- β^NL is not universal in ν: it changes with Ω_m (c02) and not with A_s (c10).
- The latest product of each L1334_N0315 run (D38) was being copied to `$PDN_DATA/kraken-cpu/runs/`; stopped after 3 runs, since at z ≥ 1.1 none has a bin above 100 particles.

**Next.**
- Rerun `tools/universality_page.py` when the D38 runs reach z ≤ 0.5 (fetch their products only).
- Decide whether β^NL is to be modelled with an Ω_m (or k/k_NL) dependence.

## 2026-12-01 — c01 fetched, the blind test of the particle cut fails (CHK11)

**Done.**
- c01 188³ and 752³ copied from Kraken to `~/data/prod_dmo_nbody_validation/c8_L0480/data/runs/` (rsync of the two runs; `jobs/fetch.sh` spent its 50 min on the shared logs and ledger first).
- `tools/c8_cancellation.py` and `tools/particle_cut.py` over c00, c01, c02, c10, c15 (`c8_cancellation_L0480_c01.json`, `particle_cut_L0480_c01.json`, jackknife of 64 cells).
- `tools/c8_blind_page.py` writes `docs/validation/c8_blind.{md,json}`: at 20–50 particles c01 gives D_c = 1.134 ± 0.008 with the quantisation removed against 0.988 ± 0.004 predicted (+16σ), raw 1.023 ± 0.007; 0.961 ± 0.014 at 50–100 particles; the refit has χ² = 227 for 2 degrees of freedom.
- The quantisation correction at 20–50 particles is about +11 and +12 per cent at c01 and c15 (Ω_m = 0.24, same particle mass), +2.2 and +0.2 per cent at c02 and c10.
- Kraken at 07:08: c26 752³ at z = 0.41, c21 752³ at z = 2.2, c06 and c07 752³ still queued.
- Pushed `production-software` to 4c68069 at the user's request.
- 10:00: a /bettik Remote I/O error killed the job wrappers of c26 and c21 752³ (`codes.wait`, closing GADGET-4's log); their restart files were complete, but the outputs written in the part (2–7 for c26, 2–4 for c21) were on the nodes' /var/tmp and never analysed (R21); both moved to `$PDN_DATA/attic/2026-12-01_lost_snapshots` and resubmitted from the initial conditions.
- The four fine runs resubmitted with `--run-options "--chunk 2"`: c06 OAR 1842486/87 (running), c07 1842489/91, c26 1842492/582, c21 1842583/85.
- `tools/status_page.py` writes `docs/status.{md,json}` from `status --json` of the frozen suite and the C8 suites and the OAR queues (inputs in `~/data/prod_dmo_nbody/kraken-cpu/status/2026-12-01T11/`).

**Next.**
- The user's call on R1: the 20–50 particle window cannot carry the design (correction of 11 per cent at Ω_m = 0.24); a direct test at 50–400 particles needs errors below 1 per cent there, which the 480 Mpc/h pairs do not give (1.4–15 per cent): larger boxes, more pairs per cosmology, or a cut set at a level measured directly.
- Read c26, c21, c06, c07 when they end, and run `tools/c8_blind_page.py --cosmologies c01,c26,...`; refresh `docs/status.md`.
- R21 in code: fail a resumed part at once when its restart time is past an output not done.
- L1334_N0315 at the 27 cosmologies (D38), submitted 2026-12-01 from `~/software/prod_dmo_nbody_c8` (c28b5ad), 8 h, `--chunk 2`, OAR 1843104–1843530: read them as a production test (gates, ledger, cost against `costmodel`), refresh `docs/status.md`; their dn/dM above 100 particles is a cross-check of C8 in a larger volume.

## 2026-11-30 — C8 across the cosmology space planned (CHK11)

**Done.**
- Read what exists: complete C8 pairs at c00, c02, c10 and c15 on the laptop (`~/data/prod_dmo_nbody_validation/c8_L0480/data/runs/`), c21 at 188³ only; no job queued on kraken-cpu.
- These runs do not show the cut works across cosmologies: the gradient fit has 1 degree of freedom (χ² 2.16) and none of the four cosmologies varies h or n_s.
- The predictions of `particle_cut_L0480_c15.json` frozen as `c8_predictions_frozen_2026-11-30.json` (sha256 72379495919d…), the blind reference of CHK11.
- R20 done (26e3691): a part whose GADGET-4 log stays unchanged for `Pace.silent_s` (3600 s) is stopped, retried once from the restart files, then left stopped for the next job.
- The certificate of 26e3691 failed on `test_chain_of_jobs_by_deadline` (OAR 1808180: the early part outran the 6 s deadline on the node); the deadline now counts from the end of the early part (c28b5ad), certified (OAR 1809128, 263 passed).
- Submitted from `~/software/prod_dmo_nbody_c8`, suite `$PDN_DATA/c8/c8_L0480_ext.yaml`: 188³ OAR 1809530, 1809540, 1809550, 1809555 (c01, c06, c07, c26; running); 752³ OAR 1809537/38, 1809541/42, 1809551/54, 1809622/23; c21 752³ resumed, OAR 1809624/25.
- Read at 22:15: the four 188³ runs done (9/9); c01 and c26 752³ in part 2; c06 and c07 752³ stopped at output 1 on a /bettik `my_fwrite` Remote I/O error, at 14:44:58 on both nodes (their second parts OAR 1809542, 1809554 start them again).
- c21 752³: the restart files of 24 November are truncated (`restart.67` 133 MB, `bak-restart.5` 17 MB, against 200–235 MB per rank), so part 4 stopped on `my_fread` end of file; the entry of 27 November ("intact") was wrong; run, restart files and ledger moved to `$PDN_DATA/attic/2026-11-30_c21_fine_bad_restart` with the user's go; resubmitted from the initial conditions, OAR 1827241, 1827270.
- c06 and c07 752³: the /bettik error struck while they wrote their restart files at output 1 (59 and 122 of 192 `restart.*`); the partial sets moved to `$PDN_DATA/attic/2026-11-30_partial_restart/`, the complete `bak-restart.*` sets of 13:18–13:25 renamed `restart.*`, so their queued parts (OAR 1809542, 1809554) resume before output 1 and write it again; a tier-1 test asserts that a resume from an older restart writes the done outputs again and finishes.
- A size check of the restart files is not possible: healthy sets hold files from 16 MB to 256 MB (c01, c26).

**Next.**
- When they end: fetch, `tools/c8_cancellation.py`, `tools/particle_cut.py` over nine cosmologies, compare with the frozen predictions, update `docs/validation/c8_L0480.md` and R1; freeze the cut with the user (D22).

## 2026-11-27 — Kraken results read, products fetched, page kraken_L1334

**Done.**
- Fetched to `~/data/prod_dmo_nbody/kraken-cpu/` the ledger, logs, certificates and, without light-cones, config, products, manifest and logs of `c00_L1334_N0315`, its three PKDGRAV3 runs and `c21_L0480_N0752`.
- `tools/kraken_l1334_page.py` writes `docs/validation/kraken_L1334.{md,json}`: PKDGRAV3 0 and 0.06 eV 132/132 (hmf 0.865, 0.788; growth 0.971, 0.977); 0.3 eV 128/132.
- Pilot (OAR 1748221): part 4 aborted on a /bettik read of its restart files, 22/132; restart files intact; OAR 1748222 deleted by the user.
- c21 752³ (OAR 1748571): part 3 hung after loading its restart files from /bettik (2026-11-24 21:51) until the 30 h walltime, at z = 4.98; restart files intact (73 GB read in 247 s).
- 3f493ac deployed to kraken-gpu; GPU certificate OAR 226113 running. Output 127 of the 0.3 eV run evaluated again from its product with the cb σ8 and Ω (hmf 0.865) and recorded done on Kraken (a one-off script, not committed).

**Next.**
- When OAR 226113 has issued the certificate: `prod-dmo-nbody submit c00_L1334_N0315_pkd030` on kraken-gpu (it resumes from checkpoint 135).
- Pilot: resubmit from its restart files when the user says so.
- c21 752³: resubmit when the user says so; consider a watchdog in `Nbody.run_part` that kills a part whose log stays silent after a restart load.

## 2026-11-25 — C8 at c15 measured, gradients fitted over three cosmologies, checks read

**Done.**
- The nine finished Kraken runs and the three finished corner runs (c15 188³ and 752³, c21 188³) fetched to `~/data/prod_dmo_nbody_validation/` (`c8_L0480/data/runs/`, `kraken_L0100/runs/`).
- C8 at c15: D_c at 20–50 particles over z ≤ 0.5 is 0.9011 ± 0.0125 raw; with the quantisation removed over z ≤ 1, 0.9674 ± 0.0310 (`c8_cancellation_L0480_c15.json`, `particle_cut_L0480_c15.json`).
- `tools/particle_cut.py` fits the gradients by weighted least squares over every C8 cosmology: g_s = 0.143, g_m = -0.176, χ² = 2.16 for 1 degree of freedom; c15 needs 377 particles (652 extrapolated before); cut per cosmology 1.46e8 core-h for the suite.
- Read from Kraken (other session): CHK7 and CHK8 passed; PKDGRAV3 0 and 0.06 eV finished; 0.3 eV stopped at output 127 on the mass-function gate, fixed to the cb σ8 and Ω (1bedf4d).
- ruff errors of `campaigns/s8pair` fixed (06b5807); `make check`: 266 passed.

**Next.**
- c21 752³ (OAR 1748571): fetch, run `tools/c8_cancellation.py` and `tools/particle_cut.py` with a suite file of c00, c02, c10, c15, c21; then freeze the cut with the user (D22) and update `docs/validation/c8_L0480.md`.
- Deploy and certify 1bedf4d on kraken-gpu; reset output 127 of the 0.3 eV run and resubmit.
- The pilot (CHK10): read once OAR 1748222 has run; ask the user before submitting `c00_L2713_N1875`.

## 2026-11-24 — one-node analysis on 16 ranks, certificates, pilot, PKDGRAV3 and checks submitted

**Done.**
- One-node analysis on 16 ranks through `PDN_MPIRUN` (`PDN_ANALYSIS_RANKS`, default 16); pushed `production-software` to 1ff84fa.
- Fixes found on the way: GADGET-4 builds of one configuration serialised by a lock (two C8 corner jobs broke a shared build); one numba cache per job and per rank (concurrent compilation corrupted the shared cache and failed every MPI test of a certificate); `status` reads the run lock's heartbeat (the false STALE flag); the GPU test of the twin's output 0 (positions identical, velocities to 1.6e-7 of the rms).
- A /bettik "Remote I/O error" killed the two fine C8 corner jobs and the twin job at the same moment; resubmitted (C8 fine OAR 1748174/75, 1748177/79 from `~/software/prod_dmo_nbody_c8`; twin OAR 225188).
- Certificates of b6abdea: one node (257 passed) and GPU issued; the two-node one failed on a stale test expectation, fixed in c8b5ec9 and resubmitted from `~/software/prod_dmo_nbody_mn` (OAR 1748223, 1748224).
- Submitted from `~/software/prod_dmo_nbody_prod` (b6abdea): the pilot `c00_L1334_N0315` (OAR 1748221, 1748222) and `c00_L1334_N0315_pkd000/006/030` (OAR 225191-225193). CHK7 (OAR 1748225, checks copy) and CHK8 (in OAR 1748082).

**Next.**
- Read the pilot (CHK10: gates, products against the even neighbours, the analysis time against `costmodel`), then submit `c00_L2713_N1875` (3 nodes) from the multi-node copy once its certificates are issued.
- Read C8 at c15 and c21; rerun `tools/particle_cut.py` with four cosmologies.
- Read the twin at L1334_N0315 (P5), CHK7 and CHK8.
- Several deployed copies on kraken-cpu (`prod_dmo_nbody`, `_c8`, `_prod`, `_mn`, `_chk`, `_next`): fold them back into one once their jobs end.

## 2026-11-24 — C8 at the corners submitted, halo meshes distributed

**Done.**
- C8 at c15 and c21 (480 Mpc/h, 188³ and 752³) submitted on kraken-cpu after deploying the main copy: OAR 1748062, 1748063 (coarse, 32 cores, 6 h), 1748064-1748067 (fine, one node, two parts of 30 h); suite `$PDN_DATA/c8/c8_L0480_corners.yaml`.
- Halo meshes distributed over the analysis ranks (halo spectra and β^NL); 16 ranks per node on several nodes; identity test on three ranks; `make check`: 258 passed.

**Next.**
- When the corner runs end: `tools/c8_cancellation.py` and `tools/particle_cut.py` with c15 and c21 (the gradients from four cosmologies), then the cut frozen with the user (D22).
- The one-node analysis through mpirun with 16 ranks; then measure one output on Kraken against `costmodel`.
- Redeploy after these; push when asked.

## 2026-11-20 — particle cut designed (R1), analysis cost predicted (R19), page c8_L0480

**Done.**
- Mass quantisation found: coarse-box masses are integer multiples of m_p; corrected, D_c at 20-50 particles is 1.0104 ± 0.0070 (c02) and 1.0206 ± 0.0069 (c10).
- Particle cut (`tools/particle_cut.py`): the extrapolated corners need up to 650 particles; uniform cut 50/100/653 gives 7.0e7/1.05e8/5.1e8 core-h, per cosmology 2.2e8.
- Kraken benchmark OAR 1724181 (second copy at c0ab728); `costmodel` checked against the C8 outputs (0.99-1.19); suite analysis 5.0e7 serial, 6.3e6 threads, 4.0e6 distributed.
- `docs/validation/c8_L0480.md` with 16 figures; `make docs` passes.

**Next.**
- The user's go: C8 pairs at the corners c15 and c21 (about 4.7e3 core-h each) before freezing the cut.
- Implement the distributed halo meshes (`analysis.output.products`, `bias.halo_spectra`, `bnl.measure`; analysis with 16 ranks per node also on one node).
- Redeploy the main kraken-cpu copy; push when asked.

## 2026-11-19 — joint D_c of C8 (R1), analysis cost against the model (R19)

**Done.**
- C8 catalogues of outputs 5–8 and the run records fetched to `~/data/prod_dmo_nbody_validation/c8_L0480/`.
- `cancellation.joint`: D_c over z ≤ 0.5 is 0.9870 ± 0.0070 (c02) and 1.0214 ± 0.0061 (c10) with 64 cells; χ² of D_c = 1 gives p = 0.074 and 0.0035; c10 fails the 1 per cent cancellation at 1.9σ beyond the band.
- R19: analysis is 14–16 times the model, projected 11.5–12.1 times GADGET-4 per 752³ run (model 0.48); halo spectra on rank 0 with one-thread FFTs. Fixed: FFTs on every core (`parallel.cores`, both paths), threaded contrast in `Mesh.modes`; laptop output 8 from 974 s to 361 s at 24 threads before the contrast kernel.

**Next.**
- The user's choice for R1 and for R19 (fewer or smaller halo meshes, heavy products on part of the outputs, the halo bins spread over ranks on several nodes).
- Deploy and measure the analysis on Kraken (one output of a kept snapshot, or the next run).
- Redeploy kraken-cpu; push when asked.

## 2026-11-19 — GPU certificate issued, C8 fine runs finished

**Done.**
- GPU certificate of a0b14b5 issued on kraken-g3 (OAR 224092, 245 tests, 0 failures, 901 s), after consistent-trees was built on kraken-gpu.
- C8 fine runs c02 and c10 (752³) finalised; their idle follow-up jobs 1722007 and 1722009 deleted. D_c in PLAN R1 (069acb5): 0.9857±0.0059 (c02) and 1.0212±0.0063 (c10) at z ≤ 0.5, so the 1 per cent cancellation is not shown.

**Next.**
- The user's call on R1: joint error over correlated outputs, a higher particle cut for the ratio boxes, or a measured correction.
- Redeploy the main kraken-cpu copy (no job runs from it now).
- Tier-2 assertion of the twin's output 0 in `tests/test_pkdgrav_codes.py`; CHK7, CHK8 when the laptop is free; CHK10; the STALE flag of `status`.

## 2026-11-19 — N-GenIC patched for odd N (CHK1–CHK4), P5 merged, twins, CLASS tables, CHK9 submitted

**Done.**
- D33–D36 with the user; R11 closed by `nbody/gadget4/ngenic_odd_n.patch`, applied to a copy of the source in every build and part of the build's hash; `tools/check_ngenic.py`: CHK1–CHK4 passed on the laptop (`~/data/prod_dmo_nbody_validation/ngenic_odd_n_laptop/ngenic_campaign.json`).
- `p5-pkdgrav3` merged into `production-software` (06251ee); the P5 branch's R13 became R15, closed by D34–D36 and R14.
- Twins (D36): `<cosmo>_<geom>_twin000` with `ics_from`, GADGET-4 without N-GenIC from output 0 of the PKDGRAV3 run, which its nbody stage keeps in `runs/<id>/snapshots/`; `run --keep-outputs`; `tools/check_twin.py` (CHK9).
- CLASS tables at 0, 0.06 and 0.3 eV (`tools/make_class_tables.py`, CONCEPT on the laptop at nice 19, 1–22 min each): Ω_cb today 0.308900, 0.307496, 0.301881 as D33 sets; copied to `$PDN_DATA/linear/c00/` on Kraken, sha256 equal.
- R16: `jobs/deploy.sh` let `sites/site.local.sh` override `PDN_SSH_HOST`; fixed (846debe), deployed to kraken-gpu.
- CHK9 submitted on kraken-gpu: OAR 224026 (one H100, 48 cores, 8 h), `$PDN_DATA/validation/chk9_twin_L0250_N0128`.
- `make check`: 245 passed; `test_chain_of_jobs_by_deadline` fails under laptop load (53–114 from another session), also on bf10857.

**Next.**
- Read CHK9; then a tier-2 assertion of the twin's output 0 in `tests/test_pkdgrav_codes.py` with the measured numbers.
- The GPU certificate on kraken-gpu (`certify --submit`), with the feasibility PKDGRAV3 build checked against dcce745f.
- After the C8 fine runs: D_c, deploy to kraken-cpu, CHK5, CHK6; then CHK7, CHK8 when the laptop is free; CHK10.

## 2026-11-18 — R11 found (odd N in N-GenIC), bias by every method, C8 resubmitted

**Done.**
- R11: GADGET-4's N-GenIC leaves column N/2 of the phases and of the seed table unset on an odd grid; on Kraken the uninitialised values were NaN (187³: `Maximum displacement: 0` on 16 and 32 ranks, rebuilt binary too), on the laptop finite. Config.sh now refuses an odd N; C8 at 188³ and 752³ (`tools/make_c8_suite.py` default). R13: 151 of the 278 runs of the frozen suite have an odd N.
- D32: `bias/<mdef>` holds five methods under their names (`analysis.bias.METHODS`, `mean_bias`, schema `BIAS_METHODS`); `tools/validation_page.py` reads `b_fit_hm`.
- 94c8b75 committed on `production-software`, deployed, certification job 1721869; the three C8 coarse runs are submitted once it is certified (background watcher).
- The invalid zero-displacement C8 directories moved to `$PDN_DATA/attic/2026-11-18_c8_old_suite` (`*_zero_ics`); the misplaced test restart directories to `$PDN_DATA/r11/data/restart_misplaced`.
- P5 started in parallel on branch `p5-pkdgrav3` (laptop only).

**Next.**
- Read the three coarse runs; submit the three fine runs (752³, one node, two parts of 30 h).
- R13: regenerate `suite.yaml` with even N on the user's go (D33), then the pilot.
- Review and merge the P5 branch.

## 2026-11-18 — P5: the PKDGRAV3 stage, on branch `p5-pkdgrav3`

**Done.**
- Branch `p5-pkdgrav3` from `production-software` (fcd9585), in a worktree; nothing deployed, nothing pushed.
- `prod_dmo_nbody/config/pkdgrav.py`: `run.par` of a PKDGRAV3 run, ported from the feasibility study (`scripts/05_make_gpu_runs.py`, `scripts/58_make_nu_runs.py`): PKDGRAV3's own 2LPT initial conditions (seed 7272, fixed amplitudes, z = 49, written as output 0), a CAMB transfer function at 0 eV or a CLASS table above, one stage per output time (139 base steps), checkpoints on a stop only, snapshots on the scratch disk, HEALPix maps to z = 2; golden file `tests/data/c00_L1334_N0315_pkd000.run.par`.
- `config/run.py` hands PKDGRAV3 runs to it (the only change there); `stages/context.py` takes PKDGRAV3's memory, 134 B per particle (feasibility `results/16_pkdgrav3_scale_L500_N512_pkd.json`).
- `prod_dmo_nbody/stages/pkdgrav.py` (subclass of `Nbody`): parts ended by `STOP` or `iWallRunTime`, restart from the last checkpoint through `restart.py`, outputs at known steps rewritten in GADGET-4's layout (`prod_dmo_nbody/io/pkdgrav.py`) so that Rockstar, the products and the gates run unchanged; stray outputs and old checkpoints deleted; finalise keeps the maps in `lightcone/healpix/`.
- Checked on the laptop GPU with the existing build (`$PDN_CODES/pkdgrav3/build/pkdgrav3`, feasibility build of 2 November): `STOP` writes a checkpoint and an output at the step reached and exits 0; `msr.restore(<chk>, iWallRunTime=...)` resumes; odd N = 33 works; velocities converted over Zel'dovich 1.0001; particle mass times N³ = dOmega0.
- Tier 1 (`tests/fakes/fake_pkdgrav.py`, `tests/test_pkdgrav.py`): to the end and again, a chain by wall time, a crash and its recovery, a run ending early, the CLASS table refused when missing, the CLI, the GPU certificate.
- Tier 2 (`make check-gpu`, `tests/test_pkdgrav_codes.py`, 3 min): 33³ initial conditions; 32³ run through every stage, gates passed; its first shell (k < 0.1 h/Mpc) within 0.6 per cent of linear theory from z = 5 to 0 (0.984 at z = 49); the GADGET-4 twin (same fixed amplitudes, other phases) 0.994 to 0.913.
- `certify` on kraken-gpu adds the tests marked `gpu` and writes `<hash>.gpu.json`; `submit` requires it for a PKDGRAV3 run; `nbody/pkdgrav3/build.sh` (+ patch) and `nbody/fftw/build.sh` ported, not run here (the build exists).
- PLAN: P5 running, R4 with the numbers of both conventions, R13 (IC route, memory of the 1701³ boxes, radiation of m000, light-cone maps per step).

**Next.**
- The user's decisions on R4 and R13 (IC route, m000 with or without radiation), then the CLASS tables of 0.06 and 0.3 eV.
- Merge `p5-pkdgrav3`; on kraken-gpu: build FFTW and PKDGRAV3 with `PDN_CUDA_ARCH=90` in `$PDN_CODES` (or reuse the feasibility build after checking dcce745f), deploy, `certify --submit`; then `c00_L1334_N0315_pkd000` against `c00_L1334_N0315`.
- A shared-phase twin: GADGET-4 started from PKDGRAV3's output 0 (the feasibility's C7 twins), to compare halo by halo.
- OAR resources of a GPU job (`/nodes=1/gpu=1` rather than a whole node).

## 2026-11-18 — cancellation test C8: laptop run, its page, the first Kraken runs

**Done.**
- Laptop C8 test (`make check-c8`, six runs of 120 Mpc/h, 32³ and 128³ at c00, c02, c10, 2 h 30 min): T3 and T4 passed; T1 and T2 failed on the estimator, not on the initial conditions (the modes of output 0 painted on a mesh of the lattice's size alias with k / k_lattice; a synthetic lattice gives the same scatter), so T1 stops at k = 0.15 h/Mpc and T2 uses the fine box; checked on the run's products, the test not rerun.
- Page `docs/validation/c8_L0120.md` (`tools/c8_page.py`, `make -C docs c8`): initial modes, mass functions, deficit per particle number, D_c against 1 per cent with the error expected at 480 Mpc/h, cosmology ratios; data copied to `~/data/prod_dmo_nbody_validation/c8_L0120`.
- 5819792 committed on `amended-merge` (C8 module and tools, caches out of the home, absolute `PDN_REMOTE_REPO`), deployed, certified on one node (job 1721424).
- Kraken: the three 187³ coarse runs submitted; c00 and c02 failed at once on stale `snapdir_NNN` links of the jobs deleted in the morning (R12, fixed in `Nbody.prepare`, uncommitted); their old-suite setups (no catalogues) and the old c00 fine and c01 directories moved to `$PDN_DATA/attic/2026-11-18_c8_old_suite`; c10 ran and was stopped by the growth gate at output 1, as the initial conditions of all three runs have zero displacement (R11); c00 and c02 resubmitted, then deleted at the same diagnosis.
- `~/.ssh/config`: one master connection per host (`ControlMaster auto` under `Host *`); a user-level hook and rules keep remote machines free of any mention of the assistant.

**Next.**
- R11: initial conditions only on Kraken at N = 32, 33 and 187 (a few core-minutes) to tell odd N from the Kraken build; then fix, commit the R12 fix with it, deploy, certify.
- C8 stays at 480 Mpc/h (user, D31): once R11 is fixed, the three coarse runs, then the three fine ones.
- df82f01 deployed (amended locally to 27629ad, docs only: a line of this entry); certification job 1721553 and the R11 job 1721554 (`$PDN_DATA/r11_ics.sh`, initial conditions at N = 32, 33, 187, the 187³ build moved to `$PDN_CODES/builds_attic` so that it is rebuilt) queued; redeploy and certify 27629ad or later before production.
- `amended-merge` merged into `production-software` and `main` on the laptop; push on the user's go.

## 2026-11-18 — validation page of the 369 Mpc/h laptop run

**Done.**
- `c00_L0369_N0256` (369 Mpc/h, 256^3, particles of 2.57e11 Msun/h, 132 outputs, 24 ranks) stopped at output 101: Rockstar's NFW fit gave Rs = NaN for one halo (1.3e14 Msun/h, 483 particles, X_off = 0.57 R_vir), which the schema of `halotable/table` refused.
- 5705360: the halo table and the profiles keep such a halo with `rs` NaN; resumed from output 101, finished at 11:25 (outputs 0-100 by 2616c9e, 101-111 by 5705360, 112-131 by 35f56c1, whose package code is that of 5705360; the dirty flag is docs and tools only).
- Gates all passed (growth largest departure 0.018); 62 694 distinct haloes at z = 0; b0 fitted at 128 of 131 outputs (the box is above 314 Mpc/h).
- `docs/validation/c00_L0369_N0256.md`, 23 figures and the JSON, compared with the 200 and 500 Mpc/h runs; measured over formula 1.12 for dn/dM and 3.50 for b (median of 4 windows, 2.50-4.54); CSST ratio at 200m, z = 0, >= 100 particles 0.946.

**Next.**
- The error of b0 is 2.5-4.5 times the design formula in both boxes where it is fitted: check the formula against the scatter between boxes.

## 2026-11-18 — certificate of 506fd06 failed; Kraken /home full

**Done.**
- Certification job 1720506 (kraken-c1, 16 cores) failed 2 of 211 tests, so no certificate of 506fd06 was written and `~/pdn_pilot_after_cert.sh` submitted nothing (22:02 on 2026-11-17).
- `test_a_run_with_the_real_codes`: `NGENIC_FIX_MODE_AMPLITUDES` gives the 16^3 test run a new Config.sh, so the test builds GADGET-4 (`builds/gadget4-d6441777bff9`); the autouse fixture of `tests/conftest.py` had removed `PDN_CONDA` and `PDN_ENV`, so `nbody/_activate.sh` looked for the laptop's conda and the build stopped at its first line.
- `test_chain_of_jobs_by_deadline` failed too; the whole suite took 1 427 s against 211 s for the earlier certificates, so kraken-c1 was probably loaded.
- Fix c24346c on `amended-merge`: the tests keep `PDN_CONDA` and `PDN_ENV`, and the real-code test prints the stderr of a failed run; `make check` (215 passed) and `make check-codes` (1 passed, 53 s) on the laptop.
- Deploy of c24346c refused twice: the shared `/home` of Kraken (`sum-ciment-nas.u-ga.fr:/HOME_KRAKEN`, 19 TB) is full; the deployed copy is still 506fd06.

**Next.**
- e51b853 deployed once `/home` had room; certification job 1721118 queued (it builds the GADGET-4 configuration of the test run itself, which checks the fix); `~/pdn_pilot_after_cert.sh` restarted for e51b853 (log `~/pdn_pilot_after_cert.log`; that of 506fd06 kept as `~/pdn_pilot_after_cert.506fd06.log`).
- Read the log and the ledger of `c00_L1334_N0315` on Kraken.
- The laptop run `c00_L0369_N0256` and the merges of the previous entry.

## 2026-11-17 — first box of the amended plan on Kraken; L369 validation on the laptop

**Done.**
- `suite-amended` merged with `production-software` on branch `amended-merge` (506fd06; its suite decision renumbered D30); deployed to kraken-cpu.
- Kraken: certification job 1720506 (one node, 16 cores) queued; `~/pdn_pilot_after_cert.sh` on the frontend waits at most 4 h for the certificate of 506fd06, then runs `submit c00_L1334_N0315 --walltime-h 12` (529 core-h predicted); its log is `~/pdn_pilot_after_cert.log`.
- Laptop: `c00_L0369_N0256` started at 17:44 (`~/data/prod_dmo_nbody_validation/L0369_N0256.log`).

**Next.**
- Read `~/pdn_pilot_after_cert.log` and the run's ledger on Kraken; fetch and compare with the plan's cost.
- Validation page of `c00_L0369_N0256` (`make -C docs validation` with its arguments): b0 fit at 4 shells.
- Merge `amended-merge` into `production-software` and `main` once the laptop run ends; push on the user's go.

## 2026-11-17 — validation page of the 200 Mpc/h laptop run

**Done.**
- `c00_L0200_N0256` (200 Mpc/h, 256^3, 132 outputs, 24 ranks, code 90901bd) ran on the laptop in 9 h 55 min: all gates passed; haloes above 500 particles from 2.0e13 Msun/h.
- `tools/validation_page.py` writes `docs/validation/c00_L0200_N0256.md`, its 23 figures and `docs/validation/c00_L0200_N0256.json` (every number quoted); `docs/Makefile` (`make html`, `make validation`, `make clean`).
- Precision against the requirement (`results/70_suite_errors.json` of the feasibility study): measured errors over the design formulas 1.01 for dn/dM, 0.89 for c, 3.2 for b (the 500 Mpc/h run).
- The fit b0 + b2 k^2 to k <= 0.08 h/Mpc needs 4 shells, so boxes below 314 Mpc/h have no b0 (the 262 Mpc/h pilot box and the 261 Mpc/h absolute box included); the page shows instead the large-scale bias from P_hm / P_mm over k <= 0.1 h/Mpc, and from P_hh, whose error is 1.13-2.11 times larger (median 1.29).
- Mass function against Tinker08, Comparat17, Despali16, Seppi20 and the CSST emulator at four mass definitions; concentration against the relations of ggah_mod and the c distribution of Seppi21; profiles against NFW and Einasto; beta^NL against Mead & Verde (2021); literature curves on the other products.

**Next.**
- Adapt the bias fit to boxes below 314 Mpc/h before the pilot.
- Check the error of b0 (3.2 times the design formula) against the scatter between boxes.

## 2026-11-17 — the laptop validation run

**Done.**
- `c00_L0500_N0256` (500 Mpc/h, 256^3, 132 outputs, 24 ranks, the real codes, code 318451a) went through setup, nbody and finalise in 7 h 20 min (19:30 to 02:50): 14 parts of GADGET-4, 119 core-hours of GADGET-4 CPU; Rockstar 16 s and the products 45 s per output (medians), 2 098 s and 5 167 s in all; 63 662 distinct haloes at z = 0; 3.3 GB of products and 2.2 GB of catalogues kept (`~/data/prod_dmo_nbody_validation/L0500_N0256/summary.json`).
- Gates: growth on 131 outputs, largest departure 0.025, all passed; the HMF gate applied on 88 outputs (z <= 1.16, 3 to 9 bins), medians against Tinker08 at 200m from 0.934 to 1.067, all passed.
- Folds: P_mm with folds 1, 4, 16 to 6.24 h/Mpc of the 6.43 targeted (4 k_Nyq); the halo spectra with folds 1, 4 to 1.56 of 1.61 h/Mpc.
- Release v0.1 of that run: 34 files from 132 product files; `pk_mm` 131 rows with 99 of the 411 nodes of emu_pk's grid filled; `pk_hm_200m` and `pk_hh_200m` 1 413 rows with 64 nodes.
- P_mm at k <= 0.05 h/Mpc against the linear P_cb of emu_pk (z <= 5): ratio 1.0016 to 1.0069, median 1.0055.
- f(σ) at 200m (bins of >= 100 haloes above 100 particles) against emu_hmf: median ratio 0.930 at z = 0, 0.916 over z <= 1.5, falling to 0.78–0.85 at z > 1.25 with one or two bins; against Tinker08 the medians are 0.95–0.99 at z < 0.5. The bins hold 108 to 698 particles (6.39e11 Msun/h each), where SO masses are not converged; the absolute boxes (500 particles at M_min) will tell whether the offset to emu_hmf is resolution.
- The products keep each fold on its own k range, so the overlap of folds 1 and 4 is not in the files (the check of `check_validation.py` found none).
- `ghost-ranks` merged into `production-software` and `main` (c191c19); `make check` 214 passed on the idle laptop; not pushed.

**Next.**
- Push `main` and `production-software` on the user's go.
- Release v0.1 of the Planck runs, after the suite is settled (D22).

## 2026-11-16 — certification on Kraken, GADGET-4's listener ranks, an overnight run on the laptop

**Done.**
- Committed 286feef (P4, P6, gates, folds) and pushed `main` and `production-software`; deployed; certificate of 286feef on one node (job 1718866, 208 tests, kraken-c12).
- The 2-node certification (job 1718867) hung in Rockstar until its walltime: GADGET-4 sets aside the last rank of each node for communication on several nodes (`main.cc`) and lowered `NumFilesPerSnapshot` from 32 to 30, so Rockstar's readers 30 and 31 found no file, reader 15 found its file on the other node, and the server waited for ever after `Network IO Failure`.
- D29 (branch `ghost-ranks`, e98c02a): files per node over the compute ranks, `NUMBER_OF_MPI_LISTENERS_PER_NODE` = ⌈cores/64⌉ in Config.sh above 1 (3 on 192 cores, which one listener would have stopped at start), the inventory refuses a file count or a file place Rockstar cannot read, and Rockstar is stopped on a client gone or `[Error]`. The fake GADGET-4 plays the listeners.
- Certificates of e98c02a: one node (job 1719136, 210 tests, kraken-c1) and two nodes (job 1719137, 212 tests, kraken-c12 and kraken-c24, the real-code run through Rockstar on both).
- Releases: a halo spectrum of an output without haloes rebinned to a wrong shape (found by a 32^3 dry run of the laptop validation); fixed in 318451a.
- Laptop validation started at 19:30: `c00_L0500_N0256` (500 Mpc/h, 256^3, all 132 outputs, 24 ranks) with the real codes, then release v0.1 and a comparison with emu_hmf and emu_pk; driver and summary in `~/data/prod_dmo_nbody_validation/` (`run_validation.sh`, `check_validation.py`, `L0500_N0256.log`, `L0500_N0256/summary.json`). GADGET-4 took 29.5 s per step at z = 30.
- `test_chain_of_jobs_by_deadline` fails while the laptop is loaded by that run (also on the unchanged tree): its 6 s deadline.

**Next.**
- Read `~/data/prod_dmo_nbody_validation/L0500_N0256/summary.json`; then merge `ghost-ranks` into `production-software` and `main` (kept apart while the run imports the working tree), `make check` on an idle laptop, push on the user's go.
- Release v0.1 of the Planck runs, after the suite is settled (D22).
- `/var/tmp/<user>/pdn_*` of job 1718867 may remain on kraken-c1 and kraken-c12.

## 2026-11-16 — runs on several nodes (P4), releases (P6) and gates

**Done.**
- Rockstar's server sorts its readers by the text of their IP address and gives reader r block r (`server.c`); GADGET-4 writes file i on the node of its first writing rank. A hostfile sorted by address makes both agree (D23), checked over 2–7 nodes of 1–192 cores; no Rockstar patch.
- `prod_dmo_nbody.nodes` (node file, order, hostfile, launcher), `prod_dmo_nbody.nodeops` (mkdir, inventory with Rockstar's header, delete, remove; one rank per node), `prod_dmo_nbody.stages.analyse` (products from each node's disk); the nbody stage runs them on several nodes, Rockstar's clients on every node (D24).
- Tests on the laptop with two fake nodes (one process per node, its own scratch): node operations under `mpirun`, and a 16^3 run on two nodes whose products equal the run on one at every output (`tests/test_nodes.py`).
- `certify --nodes 2` and the tests marked `cluster` (`tests/test_cluster.py`: products of files on both nodes against one rank; a 32^3 run on both nodes with the real codes); `submit` requires `<hash>.multinode.json` for a run on several nodes (D26); OAR `/nodes=N/core=C`.
- Releases: `prod-dmo-nbody release build|list`, `prod_dmo_nbody.load`; the table of the mass function feeds `emu_hmf.HmfCorrection().fsigma` (marker `emu`); two builds of the same products give the same bytes (D25).
- Documentation: *Using the outputs*, *On several nodes*, the multi-node certificate and releases in *Running on Kraken*.
- Gates (tier 4, D27): disk before GADGET-4; growth of the largest scales and the HMF against Tinker08 on every output; `failed-gate` kept until a decision. Calibrated on three feasibility runs (`tools/calibrate_gates.py`): growth within 0.65% (first three shells) and 1.2% (the gate's ratio), HMF medians 0.902–1.078. The real-code 16^3 run gives growth ratios 0.995–1.018.
- Spectra to large k (D28, the user's choice): folds per geometry, P_mm to min(300, 4 k_Nyq) h/Mpc (folds to 64 in the boxes of 261–1 317 Mpc/h), the halo spectra folded too, to min(10, k_Nyq); the suite's folds are a generated table of *Product files*. One halo bin on a 512^3 mesh takes 1.6 s on the laptop with 8 threads at every fold, so each halo fold adds the halo spectra's cost again: to be timed on the first 1 024^3 run (`products_wall_s` in the ledger).
- Releases put the spectra on emu_pk's k grid; `load.load_spectra`; contract tests with `emu_pk.grid` and `emu_hmf.box` (marker `emu`).
- `make check`: 212 tests, coverage 97.7%; `make check-codes` passes; docs build with `-W`. Nothing committed, deployed or submitted.

**Next.**
- With the user's go: commit, deploy, and the 2-node certification job (`certify --submit --nodes 2 --cores 16`, two nodes of 16 cores for at most 1 h). Open MPI 5's `--prtemca plm_ssh_agent oarsh` and `--prefix` are first tried there.
- Release v0.1 of the Planck runs, once the suite is settled (D22).
## 2026-11-16 — the suite revised to the amended design (D30), branch `suite-amended`

**Done.**
- Worked in the worktree `../prod_dmo_nbody_wt_suite`, branch `suite-amended` from e4af588, so that the uncommitted multi-node work on `main` is untouched.
- The feasibility study adopted the amended suite (its `docs/24_suite_errors.md`, scripts 70, 72 and 73): the ten planned geometries missed the tolerance on b (0.52 against 0.19 per cent).
- `tools/import_feasibility.py` reads `results/73_suite_amended_tables.json` (block `production`) and `09_kraken_suite.json` (σ8); `feasibility.json` and `suite/suite.yaml` regenerated:
  - 17 geometries (eight reference, nine ratio), each geometry's windows served for dn/dM, b and c in `masses`;
  - 278 runs: Planck 17 ($2.76\times10^{7}$ core-h), axial 90 ($6.93\times10^{6}$), corners 144 ($1.11\times10^{7}$), neutrinos 27 ($1.80\times10^{6}$ and 5 434 H100-h); $4.74\times10^{7}$ in all;
  - largest run `c00_L0574_N5760` on 72 nodes; first run `c00_L1334_N0315`, 529 core-h.
- Fixed amplitudes: suite policy `initial_conditions`, `NGENIC_FIX_MODE_AMPLITUDES` in Config.sh.
- Tests moved to the new runs (pilot `c00_L1334_N0315`, two-node `c13_L0252_N1701`, largest `c00_L0574_N5760`) and the paper table of the 17 geometries; 187 passed with the worktree on `PYTHONPATH`; lint and `suite check` pass.
- README, DESIGN, `docs/suite.md`, PLAN (D30, P3, P4, S1–S4) and CHANGELOG updated.

**Next.**
- Merge `suite-amended` into `main` after the multi-node work there is committed (the two touch different lines of `suite/spec.py` and of `tests/test_config.py` and `tests/test_oar.py`, where `c00_L2896_N0420` became `c00_L1334_N0315`).
- The new pilot has no feasibility twin: either compare `c00_L1334_N0315` with a feasibility box rerun at fixed amplitudes, or keep a one-off pilot at the old geometry outside the suite.
- Deploy and certify again on Kraken. Done on the laptop: `make check-codes` passes on the branch (1 test, 61 s), and the GADGET-4 build with `NGENIC_FIX_MODE_AMPLITUDES` is `gadget4-d6441777bff9`.
- The PKDGRAV3 stage (P5) needs the fixed amplitudes too.

## 2026-11-16 — suite on hold, documentation, merge into main

**Done.**
- The user is revising which boxes are run: no job of the suite, the pilot included, is submitted until the WP1 feasibility study has settled the set of simulations (D22). The pilot `c00_L2896_N0420` was not submitted.
- Documentation:
  - new page *Running on Kraken* (`docs/runbook.md`): deploy, certify, submit, monitor, fetch;
  - *Testing*: tier 3 as built (suite check and tiers 0–2; the two-node run moves to P4);
  - *The suite*: a revised suite is deployed and certified again; the set of runs is under revision;
  - README: what version 0.1.0 provides, and the Kraken commands.
- `production-software` merged into `main` (fast-forward).

**Next.**
- When the feasibility study has settled the set of runs: revise `suite/design.py` and the geometries, `prod-dmo-nbody suite generate`, record the decision in `PLAN.md`, deploy, certify, then the first run of the revised suite.
- Meanwhile, work that does not depend on the set of runs: the two-node certification and multi-node analysis (P4), the release builder and loaders (P6).

## 2026-11-16 — Kraken set-up and a first test run (P3)

**Done.**
- Halo profiles committed and pushed (befaabd).
- What was on Kraken already, and is reused (D21):
  - the env `dev-full` on both frontends (camb 1.6.6, mpi4py 4.1.2, pytest-cov, gcc 15.3, Open MPI 5.0.11, FFTW, GSL, HDF5, CHEALPix, cfitsio); no env `pdn` is built;
  - GADGET-4, rockstar-galaxies and consistent-trees in `~/software/nbody_codes`, with sources identical to the laptop's commits (md5 of the tracked files); the Rockstar build links the HDF5 of the feasibility env `wp1feas`, which stays.
- New: `sched.oar` (OAR adapter), `submit` (`prod-dmo-nbody submit`), `jobs/deploy.sh`, `jobs/fetch.sh`; `jobs/_env.sh` puts the deployed copy on `PYTHONPATH`; `jobs/run_part.sh` takes the cores of the cpuset; the Kraken sites default to `dev-full`.
- Bug: `run --stage all` read `Config.sh` before setup wrote it (the real-code test ran setup apart and hid it). The executables are now found when nbody starts, and the real-code test goes through `run --stage all` alone.
- Kraken, `c00_L0100_N0016` (16^3 particles, 100 Mpc/h, 6 outputs) on 8 cores of `kraken-c1`, job 1714379, code 01bdf7d:
  - setup 18 s (CAMB and the GADGET-4 build `gadget4-8094e9e4b26c`), the six outputs analysed in 4–10 s each, finalise 0.9 s;
  - 109 s from start to stop after 40 s in the queue: 0.24 core-hours (the first job, 1714377, stopped at once on the bug above);
  - 6 product files valid against their schemas, 5 gzipped catalogues, the light-cone shells, 19 MB in all; no restart files left.
- All pushed (f2508b8) and deployed; the two other test runs on 8 cores of `kraken-c1` each:
  - `c00_L0100_N0032`, job 1714382: 158 s, 0.35 core-hours; 115 distinct haloes at z = 0; 23 MB kept;
  - `c00_L0100_N0064`, job 1714383: 449 s, 1.00 core-hours; 955 distinct haloes at z = 0, 4 of them profiled (above 1 000 particles); 31 MB kept;
  - in both, 6 product files valid against their schemas, 5 catalogues, 10 light-cone shell directories, no restart files left;
  - the three test runs took 1.6 core-hours in all.
- `make check`: 181 tests, coverage 97.9%; `make check-codes` passes; docs build with `-W`.

- Certification (`prod_dmo_nbody.certify`, `jobs/certify.sh`, `prod-dmo-nbody certify [--submit]`):
  - rehearsed on the laptop: 184 tests in 2 min 15 s, certificate of 33a89e8;
  - first Kraken job (1714926) refused: 3 failures and 1 skip, all from the cluster environment: the job's `PDN_*` variables reached the tests (Kraken's scratch in the real-code test; the real GADGET-4 build of the morning's test run found by the pipeline test), `test_provenance` did not accept `-deployed`, and the paper-table test skips without the paper;
  - fixed (autouse fixture `laptop_site`, the `tiny` fixture's own `PDN_CODES`, marker `paper`) and checked on the laptop under Kraken-like variables (183 passed);
  - second job (1714943) on 16 cores of kraken-c29: 183 passed, 0 skipped, 211 s; certificate `$PDN_DATA/certificates/9096b3987c7dd772c37d5e95ecefaa0e95fa878f.json` (dev-full: Python 3.12.15, numpy 2.4.6, camb 1.6.6, mpi4py 4.1.2, Open MPI 5.0.11).
- The pilot submission (`submit c00_L2896_N0420 --walltime-h 12 --parts 2`, 1 136 core-hours predicted) waits for the user's explicit go.

**Next.**
- The pilot `c00_L2896_N0420` (1 node, 1 136 core-hours predicted), compared with the feasibility products of the same seed.

## 2026-11-16 — halo profiles (P1b done)

**Done.**
- Halo statistics committed and pushed (98d62b8).
- `analysis.profiles`, ported from `wp1feas/profiles.py`: particle counts and velocity sums in 40 shells of r/R200m from 0.01 to 5 for up to 1 000 distinct haloes per 0.1 dex above 1 000 particles (group `profiles/200m`, D20).
  - Accumulated chunk by chunk in the pass over the particles and summed over the ranks; rank 0 reads the catalogue before the pass, sends the sample, and reuses the catalogue for the other halo products.
  - Velocities read only in the blocks of 2^20 rows that hold a particle near a sampled halo (`io.snapshots.Rows`, `iter_chunks(..., lazy=...)`).
  - A sparse cell list over the particles kept replaces the feasibility's dense one (8 GB at 1 024 cells per side).
- Comparison with the feasibility on `res_L25_N256`, output 58 (`tools/compare_profiles.py`, `$PDN_DATA/validation/profiles_res_L25_N256_058.json`):
  - the same 735 haloes sampled from the catalogue with the same seed;
  - every count, every inner count and the float32 velocity sums identical; median M(<R200m)/M200m 1.0155 and σ_3D inside R200m 109.43 km/s in both;
  - with the float32 centres the feasibility stores, 518 of 29 400 shells differ by up to 5 particles, hence the float64 centres (D20);
  - 77% of the particles of that 25 Mpc/h box lie in a cell near a sampled halo; 2.3–3.4 s on 8 threads.
- Tests: shell counts and velocity sums exact, chunk invariance over 2, 7 and 16 pieces, two MPI ranks equal to one, the kernels as plain Python, the profiles in the products of an output against a brute-force count.
- `make check`: 176 tests, coverage 97.8%; `make check-codes` passes; docs build with `-W`.
- P1b done.
- Not committed yet.

**Next.**
- Commit the profiles once the user agrees.
- P3: the Kraken env (`jobs/build_env.sh`), deploy and fetch, the OAR adapter, `prod-dmo-nbody certify`, then the pilot `c00_L2896_N0420` (disk of `halostats/modes`, R9, and of the profiles measured there).

## 2026-11-15 — halo statistics, subhaloes and alignments (P1b)

**Done.**
- β^NL and the halo tables committed and pushed (573a730).
- `analysis.halostats`, ported from `wp1feas/halostats.py`: quadratic and tidal bias with the halo modes kept, secondary bias of five properties, subhalo counts, alignments with the tidal field; in the products of every output with haloes (groups `halostats/bias2`, `halostats/modes`, `halostats/secondary`, `subhalos`, `alignments`); bins of `bias/200m` and of at least 800 haloes for the quartiles (D19).
- `io.rockstar.ultimate_hosts` and `analysis.output.read_catalogue` (subhaloes and their distinct halo).
- Bug in the committed `bias.adaptive_edges`: an empty bottom bin when no halo lies between the last full bin and 50 particles; fixed and tested.
- The deadline test of the pipeline ran the setup inside its 3 s; setup now runs first and the deadline is 6 s.
- Comparison with the feasibility on `bias_L500_N256_fp`, output 1 (`tools/compare_halostats.py`, `$PDN_DATA/validation/halostats_bias_L500_N256_fp.json`), with its 0.25-dex bins:
  - matter, initial and halo modes equal to those it kept to $1.2\times10^{-7}$; haloes per bin, shapes per bin (194 in all) and the 308 subhalo counts identical;
  - b_K at 5 Mpc/h $-0.6186$ and $-0.8256$ and ⟨(a·v₁)²⟩ 0.549 and 0.610, equal to $10^{-6}$;
  - b1, b2, bs2 and the secondary bias differ from `halostats_001.npz` because that file (2026-10-26) predates the modes remade to 1 h/Mpc (2026-10-28): redone from its own halo modes and the current modes, b1 at 5 Mpc/h is 1.960, 2.305, 2.733, 3.476 and 4.292, against 1.961, 2.310, 2.736, 3.471 and 4.287 here (the rest is 24 modes at the edge of $k = 0.12$ h/Mpc that the feasibility left out).
- `make check`: 168 tests, coverage 97.7%; `make check-codes` passes; docs build with `-W` (the API page now lists bias, conc, bnl, halotable and halostats).
- Not committed yet.

**Next.**
- Commit the halo statistics once the user agrees.
- P1b, the last kernel: the stacked density and velocity profiles (`wp1feas/profiles.py`), which need the particles in the products pass.
- Then P3 (Kraken env, OAR adapter, certify, pilot `c00_L2896_N0420`).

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

**Added 1 Dec 2026.** The questions of the ERC panel review are in `PLAN.md`, section "Questions from the ERC panel review" (source: `~/software/erc-cog-prop/review2/06_feasibility_questions.md`). Start with the P1 rows.
