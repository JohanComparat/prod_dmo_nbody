# Configuration of a run

`prod_dmo_nbody.config` takes one run of `suite/suite.yaml` and a resolved site, and writes every input file of the external codes into the run's `config/` directory.
This page gives where a run's files go, how its resources follow from its nodes, and what each input file holds.

## Directories

A run uses three places, each from a site variable.

| Directory | Holds | Lifetime |
|---|---|---|
| `$PDN_DATA/runs/<id>/` | `config/`, `products/`, `lightcone/`, `catalogues/`, `logs/` | kept |
| `$PDN_RESTART/<id>/` | GADGET-4's `OutputDir`: restart files, mass shells, power spectra; Rockstar's `OUTBASE` in `rockstar/` | until the run is final |
| `$PDN_SCRATCH/<id>/` | the snapshot files | one output |

GADGET-4 writes everything under `OutputDir`, so `OutputDir` is on persistent storage, where the restart files outlive a job.
Each `snapdir_NNN` in it is a symbolic link to the same path on `$PDN_SCRATCH`, which is the node-local disk on Kraken: every node writes its snapshot files to its own disk, through a link with the same name on every node.
Every Rockstar writer opens the same `out_<k>.list`, so Rockstar's `OUTBASE` is on the shared `$PDN_RESTART` as well.
The N-GenIC table of a cosmology is `$PDN_DATA/linear/<cosmology>/ngenic_pk.txt`, shared by its runs.

## Resources

The ranks are the run's nodes times the cores of a node, and `MaxMemSize` is the node memory divided by its cores (3 500 MB on a Kraken node).
A run whose particles need more than its nodes hold, at 250 B per particle, is refused with the memory it needs and the memory it has.
On several nodes, GADGET-4 sets aside the last rank of each shared-memory island to serve the communication of the others, one island per node up to 64 ranks (`main.cc`; *Running the code* in its documentation); `prod_dmo_nbody.config.run.listeners` gives their number, 3 on a node of 192 cores, which `Config.sh` sets as `NUMBER_OF_MPI_LISTENERS_PER_NODE` above 1.
The other ranks, the compute ranks, write the files: GADGET-4 lowers `NumFilesPerSnapshot` to their number.
Each node writes 16 files of every snapshot, or one per compute rank on a smaller node, and GADGET-4 gives file $i$ to a block of consecutive compute ranks (`IO_Def::distribute_file`); with the ranks placed on the nodes in order and the same number of files on every node, files $16k$ to $16k+15$ are on node $k$, and the analysis reads them there (`prod_dmo_nbody.io.snapshots.writer_node`).
Rockstar forks 64 writers per node; on several nodes its server is the first node of the job, whose address the job writes in place of `@HEAD_NODE@`.

## Input files

| File | Content |
|---|---|
| `Config.sh` | compile-time options: the feasibility set, `PMGRID` $=2N$, N-GenIC 2LPT, `LIGHTCONE` and `LIGHTCONE_MASSMAPS`; its sha256 names the build |
| `param.txt` | GADGET-4 parameters: cosmology, box, softening $L/(40N)$, `ErrTolForceAcc` $=0.002$, seed 7272, files per snapshot, mass shells |
| `outputs.txt` | the 132 output times |
| `outputs_early.txt` | the outputs at least the early `MaxSizeTimestep` (0.025 in $\ln a$) apart, for the part of the run above $z=5$ |
| `snapnames.txt` | the snapshot numbers `000` to `131`, for Rockstar |
| `rockstar.cfg` | Rockstar on the multi-file snapshots, at vir, with 200m, 200c and 500c (`MASS_DEFINITION2` to `4`); binary haloes, which the temporal linking needs, and the merger catalogue `out_<k>.list` that Rockstar writes in every format |
| `run.json` | the run, its cosmology and geometry, the site, the directories, the resources, the light-cone settings, the package version and the sha256 of `suite/suite.yaml` |

N-GenIC renormalises the table to `Sigma8`, which is the $\sigma_8$ of the same CAMB spectrum (`prod_dmo_nbody.linear`), so the initial conditions follow $A_{\rm s}$; the setup stage refuses a cosmology whose CAMB $\sigma_8$ differs from the frozen value by more than $10^{-3}$.

## Light-cone mass shells

Every run writes HEALPix maps of the mass in shells of 50 comoving Mpc/h, at $N_{\rm side}=1024$ (single precision, 50 MB per shell), out to $z=2$.
GADGET-4 refuses shells whose outer sphere exceeds 1 000 box volumes (`LIGHTCONE_MAX_BOXREPLICAS`), so the smaller boxes stop earlier.
These settings are provisional until the pilot run measures their disk.

```{include} _generated/suite_lightcone.md
```
