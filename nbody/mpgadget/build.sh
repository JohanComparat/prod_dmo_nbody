#!/usr/bin/env bash
# Build MP-Gadget (the code of Astrid; Feng et al., Bird et al. 2022, Ni et al. 2022) into
# $PDN_CODES/builds/mpgadget-<commit>; the executable is <dir>/MP-Gadget, with the bundled bigfile and PFFT.
#
#   nbody/mpgadget/build.sh                  # the commit of nbody/README.md
#
# The source is the checkout $PDN_CODES/mpgadget (https://github.com/MP-Gadget/MP-Gadget); the commit is exported
# into the build directory, so the checkout is never edited.  The build downloads PFFT (depends/install_pfft.sh).
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/../_activate.sh"
SRC="${MPGADGET_SRC:-$PDN_CODES/mpgadget}"
COMMIT="${MPGADGET_COMMIT:-3fe3ed4d}"
DIR="${1:-$PDN_CODES/builds/mpgadget-$COMMIT}"
P="$CONDA_PREFIX"
rm -rf "$DIR"; mkdir -p "$DIR/src"
git -C "$SRC" archive "$COMMIT" | tar -x -C "$DIR/src"
# the bigfile submodule is a plain directory in the archive (depends/bigfile); check it came with it
[[ -f "$DIR/src/depends/bigfile/src/bigfile.c" ]] || { echo "build.sh: depends/bigfile missing" >&2; exit 2; }
cd "$DIR/src"
cat > Options.mk <<OPT
MPICC = $P/bin/mpicc
OPTIMIZE = -fopenmp -O3 -g -Wall -march=native
GSL_INCL = -I$P/include
GSL_LIBS = -L$P/lib -Wl,-rpath,$P/lib -lgsl -lgslcblas
OPT
make -j "${PDN_MAKE_JOBS:-12}" > make.log 2>&1
cp gadget/MP-GenIC "$DIR/" 2>/dev/null || cp genic/MP-GenIC "$DIR/" 2>/dev/null || true
cp gadget/MP-Gadget "$DIR/MP-Gadget"
echo "$COMMIT" > "$DIR/COMMIT"
ls -la "$DIR/MP-Gadget"
