# External codes

The codes are checked out in `$PDN_CODES` (default `~/software/nbody_codes`) at the commits below and built by the scripts of this directory.
Their source stays outside this repository.

| Code | Directory in `$PDN_CODES` | Commit | Build |
|---|---|---|---|
| GADGET-4 | `gadget4` | 6fb393b | `gadget4/build.sh <dir>`, one build per Config.sh in `builds/gadget4-<hash>` (`prod-dmo-nbody setup`) |
| rockstar-galaxies | `rockstar-galaxies` | 18ac0a8 | `rockstar/build.sh` |
| consistent-trees | `consistent-trees` | 7c20add | `consistent_trees/build.sh` |
| PKDGRAV3 | `pkdgrav3` | dcce745f | `pkdgrav3/build.sh` (with `PDN_ENV=dev-full` on the laptop), one build in `pkdgrav3/build`, CUDA architecture `PDN_CUDA_ARCH` |
| FFTW 3.3.10, single precision, MPI and threads | `fftw3f-mpi` (from `src_tarballs/fftw-3.3.10.tar.gz`) | 3.3.10 | `fftw/build.sh`, for PKDGRAV3 only |
| monofonIC | `monofonic` | a48a4f2 | `monofonic/build.sh`, into `builds/monofonic-a48a4f2`, with CLASS, without MPI; campaign `campaigns/s8pair` |
| SWIFT | `swift` | 4893386 (CAMELS), v2026.04 (FLAMINGO) | `swift/build.sh camels` or `swift/build.sh flamingo`, into `builds/swift-<model>-<commit>`, without MPI; campaign `campaigns/s8pair` |
| MP-Gadget | `mpgadget` | 3fe3ed4d | `mpgadget/build.sh`, into `builds/mpgadget-3fe3ed4d`, with its bundled bigfile and PFFT; campaign `campaigns/s8pair` |

Every script activates the env of the site (`PDN_CONDA`, `PDN_ENV`) through `_activate.sh`.
GADGET-4 links CHEALPix and cfitsio for the light-cone mass shells (`LIGHTCONE_MASSMAPS`).
Rockstar is built without its TIPSY and N-Chilada readers (`rockstar/io_notipsy.c`), which need SunRPC.
PKDGRAV3 takes two patches and links the private FFTW first in its rpath, since the envs keep conda-forge's serial FFTW for GADGET-4.
`pkdgrav3/measurelinpk_nbins.patch` fixes a crash of `MSR::MeasureLinPk` with `bDoLinPkOutput`.
`pkdgrav3/hdf5_nofilter.patch` writes the datasets of a snapshot without the shuffle, deflate (level 9) and fletcher32 filters that `newSet` in `io/fio.c` sets, which held one writer to about 10 MB/s (R28).
