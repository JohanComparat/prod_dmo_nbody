#!/usr/bin/env bash
# Build GADGET-4 for one Config.sh into a build directory; the executable is <dir>/Gadget4.
#
#   nbody/gadget4/build.sh <dir>        # <dir>/Config.sh must exist
#
# prod_dmo_nbody.build calls it with <dir> = $PDN_CODES/builds/gadget4-<config hash>.
# The source is $PDN_CODES/gadget4 at the commit of nbody/README.md; nothing here edits it: it is copied into
# <dir>/src, the patches of this directory (nbody/gadget4/*.patch) are applied to the copy, and the copy is built.
# The patches enter the name of the build (prod_dmo_nbody.config.gadget.config_hash).
# It compiles with the env's compilers, Open MPI, FFTW, GSL, HDF5, and CHEALPix and cfitsio for the
# light-cone mass shells.  Variables given to make on the command line replace the Makefile's own,
# its "MAPS_LIBS += -lchealpix" included, so the full link flags are passed here.
set -euo pipefail
DIR="$(realpath "$1")"
[[ -f "$DIR/Config.sh" ]] || { echo "build.sh: $DIR/Config.sh is missing" >&2; exit 2; }
source "$(dirname "${BASH_SOURCE[0]}")/../_activate.sh"
SRC="${GADGET4_SRC:-$PDN_CODES/gadget4}"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
P="$CONDA_PREFIX"
rm -rf "$DIR/src"
mkdir -p "$DIR/src"
(cd "$SRC" && tar --exclude=.git --exclude=examples -cf - .) | tar -xf - -C "$DIR/src"
for p in "$HERE"/*.patch; do
  [[ -e "$p" ]] || continue
  echo "patch: $(basename "$p")"
  patch -d "$DIR/src" -p1 --forward --batch < "$p"
  cp "$p" "$DIR/"
done
cd "$DIR/src"
[[ -f Makefile.systype ]] || echo 'SYSTYPE="Generic-gcc"' > Makefile.systype
unset SYSTYPE
make -j "${PDN_MAKE_JOBS:-12}" DIR="$DIR" CONFIG="$DIR/Config.sh" EXEC="$DIR/Gadget4" BUILD_DIR="$DIR/build" PYTHON=python \
  GSL_INCL="-I$P/include" GSL_LIBS="-L$P/lib -Wl,-rpath,$P/lib -lgsl -lgslcblas" \
  FFTW_INCL="-I$P/include" FFTW_LIBS="-L$P/lib -lfftw3f -lfftw3" \
  HDF5_INCL="-I$P/include" HDF5_LIBS="-L$P/lib -lhdf5 -lz" \
  HWLOC_INCL="-I$P/include" HWLOC_LIBS="-L$P/lib" \
  MAPS_INCL="-I$P/include" MAPS_LIBS="-L$P/lib -lchealpix -lcfitsio"
ls -la "$DIR/Gadget4"
