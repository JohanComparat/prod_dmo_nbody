```{include} ../nbody/README.md
```

## Checkouts

The build scripts expect each source as a git checkout in `$PDN_CODES`, at the commit of the table.
The table below gives the upstream repository and the paper of the four codes of the suite.
[References](references.md) lists the others.

| Code | Upstream | Paper |
|---|---|---|
| GADGET-4 | `https://gitlab.mpcdf.mpg.de/vrs/gadget4` | Springel et al. (2021) |
| rockstar-galaxies | `https://bitbucket.org/pbehroozi/rockstar-galaxies` | Behroozi, Wechsler & Wu (2013) |
| consistent-trees | `https://bitbucket.org/pbehroozi/consistent-trees` | Behroozi et al. (2013) |
| PKDGRAV3 | `https://bitbucket.org/dpotter/pkdgrav3` | Potter, Stadel & Teyssier (2017) |

## Order of the builds

```bash
nbody/rockstar/build.sh
nbody/consistent_trees/build.sh
# kraken-gpu, or a laptop with a CUDA GPU
nbody/fftw/build.sh
nbody/pkdgrav3/build.sh
```

GADGET-4 sets its options at compile time.
`prod-dmo-nbody setup <run>` therefore builds it for the `Config.sh` of the run into `$PDN_CODES/builds/gadget4-<hash>`.
The runs with the same `Config.sh` and patches share that build.
On Kraken the builds run on a compute node of the kind the jobs use, since they compile with `-march=native`.
`PDN_MAKE_JOBS` sets the parallel jobs of `make`.

## Patch of N-GenIC for odd grids

Six geometries of the suite have an odd $N$, 135 of the 272 runs.
On an odd grid, the N-GenIC of GADGET-4 leaves column $N/2$ of the phases and of the seed table unset, which gives NaN displacements.
Every GADGET-4 build copies the source into its directory and applies `nbody/gadget4/ngenic_odd_n.patch` to the copy.
The patch leaves an even grid bit-identical.
It enters the hash that names the build.
The checks of the patch are CHK1 to CHK10 of `PLAN.md`.
