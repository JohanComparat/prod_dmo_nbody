# External codes

The codes are checked out in `$PDN_CODES` (default `~/software/nbody_codes`) at the commits below and built by the scripts of this directory; their source is never committed here.

| Code | Directory in `$PDN_CODES` | Commit | Build |
|---|---|---|---|
| GADGET-4 | `gadget4` | 6fb393b | `gadget4/build.sh <dir>`, one build per Config.sh in `builds/gadget4-<hash>` (`prod-dmo-nbody build`) |
| rockstar-galaxies | `rockstar-galaxies` | 18ac0a8 | `rockstar/build.sh` |
| consistent-trees | `consistent-trees` | 7c20add | `consistent_trees/build.sh` |

Every script activates the env of the site (`PDN_CONDA`, `PDN_ENV`) through `_activate.sh`.
GADGET-4 links CHEALPix and cfitsio for the light-cone mass shells (`LIGHTCONE_MASSMAPS`).
Rockstar is built without its TIPSY and N-Chilada readers (`rockstar/io_notipsy.c`), which need SunRPC.
