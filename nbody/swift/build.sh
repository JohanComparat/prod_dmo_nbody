#!/usr/bin/env bash
# Build SWIFT (Schaller et al. 2024) for one subgrid model into $PDN_CODES/builds/swift-<model>-<commit>;
# the executable is <dir>/swift.
#
#   nbody/swift/build.sh camels      # EAGLE-XL subgrid at 4893386 (v1.0.0-124), the revision of CAMELS SWIFT-EAGLE
#   nbody/swift/build.sh flamingo    # FLAMINGO subgrid at the tag v2026.04
#
# The configuration of CAMELS is the one its timesteps.txt records ('--with-subgrid=EAGLE-XL --with-hydro=sphenix
# --with-kernel=wendland-C2', CV_0); that of FLAMINGO is examples/FLAMINGO/README of SWIFT, without the light-cone.
# The source is the checkout $PDN_CODES/swift (https://github.com/SWIFTSIM/SWIFT); the commit is exported into the
# build directory, so the checkout is never edited.  Built without MPI (the env's HDF5 is serial): one node, threads.
set -euo pipefail
MODEL="${1:?usage: build.sh camels|flamingo}"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/../_activate.sh"
SRC="${SWIFT_SRC:-$PDN_CODES/swift}"
case "$MODEL" in
  camels)   COMMIT=4893386; SUBGRID=EAGLE-XL ;;
  flamingo) COMMIT=v2026.04; SUBGRID=FLAMINGO ;;
  *) echo "build.sh: unknown model $MODEL" >&2; exit 2 ;;
esac
DIR="${2:-$PDN_CODES/builds/swift-$MODEL-$COMMIT}"
P="$CONDA_PREFIX"
rm -rf "$DIR"; mkdir -p "$DIR/src"
git -C "$SRC" archive "$COMMIT" | tar -x -C "$DIR/src"
cd "$DIR/src"
./autogen.sh > autogen.log 2>&1
extra=()
[[ -e "$P/lib/libtcmalloc.so" ]] && extra+=("--with-tcmalloc=$P")
./configure --with-subgrid="$SUBGRID" --with-hydro=sphenix --with-kernel=wendland-C2 --disable-mpi \
  --with-hdf5="$P/bin/h5cc" --with-gsl="$P" --with-fftw="$P" --with-numa="$P" "${extra[@]}" \
  --disable-doxygen-doc CC="$CC" CFLAGS="-O3 -march=native" > configure.log
make -j "${PDN_MAKE_JOBS:-12}" > make.log 2>&1
cp swift "$DIR/swift"
echo "$COMMIT $SUBGRID" > "$DIR/COMMIT"
ls -la "$DIR/swift"
