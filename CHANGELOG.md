# Changelog

## 0.1.0 (unreleased)

- The suite specification: the 27 cosmologies of the face-centred central composite design, the ten box geometries and the 132 output times, frozen in `suite/suite.yaml` (155 runs, $2.66\times10^{7}$ core-hours and 3 480 H100 hours predicted).
- `prod-dmo-nbody suite generate`, `check` and `show`.
- Site profiles for the laptop, Kraken CPU, Kraken GPU and a generic machine, from `PDN_*` environment variables; `prod-dmo-nbody site`.
- `prod_dmo_nbody.cosmology`: the growth factor (closed form) and the comoving distance of the runs.
- `prod_dmo_nbody.linear`: P_lin at $z=0$ from CAMB with the cosmology's $A_{\rm s}$, its $\sigma_8$ checked against `suite/suite.yaml` to $10^{-3}$, and the N-GenIC table.
- `prod_dmo_nbody.config`: Config.sh, the GADGET-4 parameters, the output lists, rockstar.cfg and run.json of a GADGET-4 run, with 16 snapshot files per node and the HEALPix mass shells.
- The light-cone settings of the suite: shells of 50 Mpc/h at $N_{\rm side}=1024$ out to $z=2$, or less where GADGET-4's limit of 1 000 box replicas stops a smaller box; `suite/suite.yaml` regenerated.
- `prod_dmo_nbody.io`: atomic writes, the HDF5 product store with its schemas, and the multi-file snapshot reader with GADGET-4's file-to-node map.
- `prod_dmo_nbody.analysis`: interlaced CIC meshes with folding, accumulated by chunk and summed over MPI ranks; shell-averaged spectra; the halo mass function.
- The stages of a run (`prod_dmo_nbody.stages`): setup (P_lin, `config/`, the GADGET-4 build per Config.sh), nbody (GADGET-4 in parts, each output analysed in order and then deleted, through a deadline and from job to job) and finalise (last catalogue, mass shells, clean-up, manifest).
- The ledger (`$PDN_DATA/ledger`), the run lock with its heartbeat, the end of every code on SIGTERM or SIGUSR2, `prod-dmo-nbody setup`, `run`, `status`, `next` and `ledger`, and the local scheduler with `jobs/run_part.sh`.
- `prod_dmo_nbody.io.rockstar`: Rockstar's `out_<k>.list` and the distinct haloes; `prod_dmo_nbody.analysis.output`: the products of one output (P_mm, the matter modes, the HMF at four mass definitions).
- Build scripts of GADGET-4 (with CHEALPix), Rockstar and consistent-trees in `nbody/`; `prod-dmo-nbody suite tests` writes a suite of three 100 Mpc/h test runs.
- The light-cone depth follows GADGET-4's own count of box replicas (shells to $z=0.53$ in the 262 Mpc/h boxes at Planck, 1.15 in the 483 Mpc/h box, 2 in boxes of 828 Mpc/h and more); the sphere-volume estimate let GADGET-4 refuse the light-cone of a 100 Mpc/h box.
- Rockstar's writers per node are 64, or the cores of a smaller machine (8 at least), lowered until Rockstar's own split of the total into three factors has none equal to 1, which it requires with periodic boundaries.
- Halo spectra and bias (`prod_dmo_nbody.analysis.bias`): P_hm and P_hh of the distinct haloes at the four mass definitions, in mass bins of at least 200 haloes built from slices of 0.05 dex down to 50 particles (the feasibility's adaptive bins), on the unfolded mesh, and b0 + b2 k² fitted to P_hm/P_mm over $k\le0.08$ h/Mpc with Gaussian errors per shell.
- Concentrations (`prod_dmo_nbody.analysis.conc`): c = R_Δ/r_s in the same mass bins at the four mass definitions (mean, error and scatter of ln c, percentiles); `prod_dmo_nbody.cosmology.radius` and `delta_vir`.
- β^NL (`prod_dmo_nbody.analysis.bnl`, Mead & Verde 2021, eq. 23–24): halo cross spectra in 24 fixed bins of peak height from 0.3 to 5.1, the bias three ways (auto, against the grown initial field, against the final matter) and β^NL, at the four mass definitions, with σ(R) of the output; the initial field comes from the products of output 0.
- Halo property tables (`prod_dmo_nbody.analysis.halotable`, for the models of Seppi et al. 2021): a weighted random table of the distinct haloes, N(M, c) at four mass definitions and N(M, X_off/R_vir, λ) at 200m and vir; lengths in comoving Mpc/h.
- Halo statistics (`prod_dmo_nbody.analysis.halostats`, ported from the feasibility study): the quadratic and tidal bias by regression of the halo modes on the matter modes and on δ_L² and s_L² of the grown initial field smoothed at 2.5, 5 and 10 Mpc/h, with the halo modes of every bin kept; the bias of the lower and upper quartiles of five halo properties; subhalo counts in M_vir,sub/M_200m,host and r/R_200m,host; the alignment of the major axes with the tidal field. They use the bins of `bias/200m`, and bins of at least 800 haloes for the quartiles.
- `prod_dmo_nbody.io.rockstar.ultimate_hosts` gives each subhalo its distinct halo; `prod_dmo_nbody.analysis.output.read_catalogue` returns the distinct haloes and the subhaloes of a catalogue.
- `tools/compare_halostats.py` runs the halo statistics on a box of the feasibility study and writes the comparison to `$PDN_DATA/validation/`.
- Halo profiles (`prod_dmo_nbody.analysis.profiles`, ported from the feasibility study): particle counts and radial and tangential velocity sums in 40 shells of r/R_200m from 0.01 to 5, for up to 1 000 distinct haloes per 0.1 dex above 1 000 particles, accumulated chunk by chunk in the pass over the particles and summed over the MPI ranks; rank 0 reads the catalogue before that pass.
- `prod_dmo_nbody.io.snapshots.Rows`: a dataset of a chunk read on demand, in blocks of 2^20 rows, for the velocities of the particles near a profiled halo.
- `tools/compare_profiles.py` runs the profiles on an output of the feasibility study and writes the comparison to `$PDN_DATA/validation/`.
- The OAR scheduler (`prod_dmo_nbody.sched.oar`): `oarsub` with the project, the CPU or GPU constraint, `--checkpoint 300` and the job's variables on its command line, a share of the node's memory for a job on part of a node, and `oarstat`.
- `prod-dmo-nbody submit` (`prod_dmo_nbody.submit`): one or two chained parts of a run; refused for a run of the frozen suite without a certificate of the deployed hash, and beside a job of the same run that waits or runs, except with `--next`.
- `jobs/deploy.sh` and `jobs/fetch.sh`: the committed tree to `~/software/prod_dmo_nbody` on the frontend, and the ledger, logs and what the runs keep back to the laptop.
- On Kraken the jobs use the existing env `dev-full` and run this package from its deployed copy through `PYTHONPATH`; `jobs/run_part.sh` takes the cores of the job's cpuset.
- `prod-dmo-nbody certify` (`prod_dmo_nbody.certify`, `jobs/certify.sh`): the suite check and the tests of tiers 0–2 in a job, then `$PDN_DATA/certificates/<hash>.json` with the host, the versions of the env and the checksums of Rockstar and consistent-trees; refused for a tree with changes, a failed test or a skipped one; `--submit` queues the job from the frontend.
- The tests run as on a laptop whatever `PDN_*` variables the caller exports (a job on Kraken exports all of them), except `PDN_CODES` and `PDN_PAPER_REPO`; the comparison with the tables of paper I is marked `paper` and left out of the certificate, since `suite/suite.yaml` carries those tables.
- `run --stage all` finds the GADGET-4 and Rockstar executables when the nbody stage starts, after setup has written `Config.sh`; before, a job that began with setup stopped on the missing file.
- The adaptive mass bins no longer leave an empty bin at the bottom when no halo lies between the last full bin and 50 particles.
- Merger trees: finalise runs consistent-trees on the kept catalogues of a run (`prod_dmo_nbody.config.ctrees`, a port of Rockstar's `gen_merger_cfg.pl`) and keeps the trees and hlists, gzipped.
- Finalise moves GADGET-4's diagnostics (`cpu.txt`, `info.txt`, `powerspecs/`) to `logs/gadget/` and removes `OutputDir`.
- Rockstar's `OUTBASE` moves to `$PDN_RESTART/<run>/rockstar`, shared by the nodes, and its output format is `BINARY` in every run: Rockstar writes `out_<k>.list` in every format.
