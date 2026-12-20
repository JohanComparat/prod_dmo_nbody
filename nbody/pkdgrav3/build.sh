#!/usr/bin/env bash
# Build PKDGRAV3 with CUDA in $PDN_CODES/pkdgrav3/build; the executable is $PDN_CODES/pkdgrav3/build/pkdgrav3.
#
#   PDN_ENV=dev-full nbody/pkdgrav3/build.sh      # on the laptop: dev has no nvcc nor Boost
#   nbody/pkdgrav3/build.sh                       # on kraken-gpu (PDN_ENV is dev-full there)
#
# One executable serves every run: nothing is set at compile time per run.
# The source is $PDN_CODES/pkdgrav3 at the commit of nbody/README.md (a git checkout or not), with the patches of
# this directory applied once (patch -p1 -F 0; skipped when already applied, refused when neither applied nor
# applicable):
#   measurelinpk_nbins.patch  MSR::MeasureLinPk sized its vectors with an unset member nBins instead of in.nBins
#                             (SIGNAL 11 with bDoLinPkOutput; feasibility study, 2026-11-02)
#   hdf5_nofilter.patch       newSet in io/fio.c gave every dataset of a snapshot the shuffle, deflate 9 and
#                             fletcher32 filters, so that one writer reached about 10 MB/s (R28); the datasets
#                             stay chunked, without filters
# It compiles with the env's compilers, nvcc, Open MPI, Boost, GSL and HDF5, for the CUDA architecture
# PDN_CUDA_ARCH (120 on the laptop's RTX PRO 4000 Blackwell, 90 on the H100 of kraken-gpu), and links the private
# single-precision FFTW with MPI and threads of nbody/fftw/build.sh ($PDN_CODES/fftw3f-mpi), first in the rpath.
# Ported from the feasibility study (nbody/pkdgrav3/build.sh).
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/../_activate.sh"
SRC="${PKDGRAV3_SRC:-$PDN_CODES/pkdgrav3}"
FFTW="${FFTW_PREFIX:-$PDN_CODES/fftw3f-mpi}"
P="$CONDA_PREFIX"
[[ -x "$P/bin/nvcc" ]] || { echo "build.sh: no nvcc in the env $P (set PDN_ENV=dev-full)" >&2; exit 2; }
[[ -f "$FFTW/lib/libfftw3f_mpi.so" ]] || { echo "build.sh: $FFTW has no fftw3f_mpi: run nbody/fftw/build.sh" >&2; exit 2; }
for p in "$HERE"/*.patch; do
  if (cd "$SRC" && patch -p1 -F 0 -R --dry-run -s -f < "$p" > /dev/null 2>&1); then continue; fi
  (cd "$SRC" && patch -p1 -F 0 --dry-run -s -f < "$p" > /dev/null) \
    || { echo "build.sh: $(basename "$p") neither applied nor applicable to $SRC" >&2; exit 2; }
  (cd "$SRC" && patch -p1 -F 0 -s < "$p")
done
export LDFLAGS="-Wl,-rpath,$FFTW/lib -L$FFTW/lib ${LDFLAGS:-}"
cmake -S "$SRC" -B "$SRC/build" -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_C_COMPILER="$CC" -DCMAKE_CXX_COMPILER="$CXX" \
  -DCMAKE_CUDA_COMPILER="$P/bin/nvcc" -DCMAKE_CUDA_HOST_COMPILER="$CXX" \
  -DCMAKE_CUDA_ARCHITECTURES="${PDN_CUDA_ARCH:-120}" \
  -DFFTW_ROOT="$FFTW" -DBOOST_ROOT="$P" -DGSL_ROOT_DIR="$P" -DHDF5_ROOT="$P" \
  -DPython3_EXECUTABLE="$P/bin/python" \
  -DCMAKE_PREFIX_PATH="$P" -DCMAKE_INSTALL_RPATH="$FFTW/lib;$P/lib" \
  -DCMAKE_BUILD_WITH_INSTALL_RPATH=ON
cmake --build "$SRC/build" -j "${PDN_MAKE_JOBS:-8}"
ls -la "$SRC/build/pkdgrav3"
