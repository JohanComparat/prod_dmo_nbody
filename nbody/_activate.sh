# Sourced by the build scripts: the conda env of the site (PDN_CONDA, PDN_ENV; the laptop's dev by default).
# Conda activation reads unset variables (and so does the cuda-nvcc activation script): not under set -u.
# PDN_CONDA by default: the laptop's ~/software/miniforge3, else ~/miniforge3 (Kraken)
_conda="$HOME/software/miniforge3"; [[ -r "$_conda/etc/profile.d/conda.sh" ]] || _conda="$HOME/miniforge3"
source "${PDN_CONDA:-$_conda}/etc/profile.d/conda.sh"
set +u; conda activate "${PDN_ENV:-dev}"; set -u
PDN_CODES="${PDN_CODES:-$HOME/software/nbody_codes}"
