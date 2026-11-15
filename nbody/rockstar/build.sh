#!/usr/bin/env bash
# Build rockstar-galaxies in $PDN_CODES/rockstar-galaxies with the env's compilers and its serial HDF5,
# the TIPSY and N-Chilada readers compiled out (io_notipsy.c: they need SunRPC, absent from the env).
# Ported from the feasibility study (nbody/rockstar/build.sh).
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/../_activate.sh"
SRC="${ROCKSTAR_SRC:-$PDN_CODES/rockstar-galaxies}"
cd "$SRC"
CFILES="$(make -s -p -n reg 2>/dev/null | sed -n 's/^CFILES = //p' | head -1)"
CFILES="$(echo "$CFILES" | sed 's# io/io_tipsy.c##; s# io/io_nchilada.c##') $HERE/io_notipsy.c"
make reg CC="$CC" CFILES="$CFILES" \
  EXTRA_FLAGS="-lm -O3 -march=native -std=gnu99 -fcommon -I$SRC -I$HERE/stub_include -DH5_USE_16_API -DENABLE_HDF5 -I$CONDA_PREFIX/include -L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib -lhdf5"
ls -la "$SRC/rockstar-galaxies"
