#!/usr/bin/env bash
# Build monofonIC (MUSIC2, Michaux et al. 2021) with its CLASS plugin into $PDN_CODES/builds/monofonic-<commit>;
# the executable is <dir>/monofonIC.
#
#   nbody/monofonic/build.sh                 # the commit of nbody/README.md
#   MONOFONIC_COMMIT=<sha> nbody/monofonic/build.sh
#
# The source is the checkout $PDN_CODES/monofonic (https://bitbucket.org/ohahn/monofonic); nothing here edits it:
# the commit is exported into the build directory and built there.  CLASS is fetched by monofonIC's CMake
# (external/class.cmake) at configure time.  Built with MPI (the code does not compile without it); the jobs run it
# as one rank with threads, since one 256^3 field fits one node and the env's HDF5 is serial.  The env has no MPI
# FFTW, so it is built against a private double-precision FFTW 3.3.10 with MPI and threads ($PDN_CODES/fftw3-mpi,
# built here when missing from the tarball of nbody/fftw/build.sh); its single-precision build does not compile at
# a48a4f2 (ic_generator.cc:453).
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/../_activate.sh"
SRC="${MONOFONIC_SRC:-$PDN_CODES/monofonic}"
COMMIT="${MONOFONIC_COMMIT:-a48a4f2}"
DIR="${1:-$PDN_CODES/builds/monofonic-$COMMIT}"
P="$CONDA_PREFIX"
F="${FFTW_PREFIX:-$PDN_CODES/fftw3-mpi}"
if [[ ! -e "$F/lib/libfftw3_mpi.so" ]]; then
  T="$PDN_CODES/src_tarballs/fftw-3.3.10.tar.gz"
  echo "56c932549852cddcfafdab3820b0200c7742675be92179e59e6215b340e26467  $T" | sha256sum -c -
  B="$(mktemp -d)"
  tar -xzf "$T" -C "$B"
  (cd "$B/fftw-3.3.10" && ./configure --prefix="$F" --enable-mpi --enable-threads --enable-openmp --enable-shared \
     --enable-sse2 --enable-avx --enable-avx2 CC="$CC" MPICC="$P/bin/mpicc" > configure.log \
     && make -j "${PDN_MAKE_JOBS:-12}" > make.log && make install > install.log)
  rm -rf "$B"
fi
rm -rf "$DIR"; mkdir -p "$DIR/src" "$DIR/build"
git -C "$SRC" archive "$COMMIT" | tar -x -C "$DIR/src"
cd "$DIR/build"
cmake ../src -DCMAKE_BUILD_TYPE=Release -DENABLE_MPI=ON -DENABLE_CLASS=ON -DENABLE_PANPHASIA=OFF \
  -DCODE_PRECISION=DOUBLE -DFFTW3_DIRECTORY="$F" -DCMAKE_BUILD_RPATH="$F/lib;$P/lib" \
  -DCMAKE_PREFIX_PATH="$F;$P" -DGSL_ROOT_DIR="$P" -DHDF5_ROOT="$P" > cmake.log
make -j "${PDN_MAKE_JOBS:-12}" monofonIC > make.log
cp monofonIC "$DIR/monofonIC"
echo "$COMMIT" > "$DIR/COMMIT"
ls -la "$DIR/monofonIC"
