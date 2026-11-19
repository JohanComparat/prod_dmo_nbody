#!/usr/bin/env bash
# Build a private single-precision FFTW 3.3.10 with MPI and threads for PKDGRAV3 (fftw3f_mpi, fftw3f_threads)
# into $PDN_CODES/fftw3f-mpi, with the env's compilers and Open MPI.
#
#   PDN_ENV=dev-full nbody/fftw/build.sh          # on the laptop, the env of nbody/pkdgrav3/build.sh
#
# The envs keep conda-forge's serial FFTW (fftw=*=nompi*), which GADGET-4 uses; PKDGRAV3 needs the MPI one.
# The tarball is $PDN_CODES/src_tarballs/fftw-3.3.10.tar.gz, checked against its sha256.
# Ported from the feasibility study (nbody/fftw/build.sh).
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/../_activate.sh"
TARBALL="$PDN_CODES/src_tarballs/fftw-3.3.10.tar.gz"
SHA=56c932549852cddcfafdab3820b0200c7742675be92179e59e6215b340e26467
PREFIX="${FFTW_PREFIX:-$PDN_CODES/fftw3f-mpi}"
echo "$SHA  $TARBALL" | sha256sum -c -
BUILD="$(mktemp -d)"; trap 'rm -rf "$BUILD"' EXIT
tar -xzf "$TARBALL" -C "$BUILD"
cd "$BUILD/fftw-3.3.10"
./configure --prefix="$PREFIX" --enable-float --enable-mpi --enable-threads \
  --enable-shared --enable-sse2 --enable-avx --enable-avx2 \
  CC="$CC" MPICC="$CONDA_PREFIX/bin/mpicc" > configure.log
make -j "${PDN_MAKE_JOBS:-8}" > make.log
make install > install.log
ls "$PREFIX/lib" | grep -E 'fftw3f_(mpi|threads)\.so$'
