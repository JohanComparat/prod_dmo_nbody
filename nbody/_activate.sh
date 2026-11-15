# Sourced by the build scripts: the conda env of the site (PDN_CONDA, PDN_ENV; the laptop's dev by default).
# Conda activation reads unset variables (and so does the cuda-nvcc activation script): not under set -u.
source "${PDN_CONDA:-$HOME/software/miniforge3}/etc/profile.d/conda.sh"
set +u; conda activate "${PDN_ENV:-dev}"; set -u
PDN_CODES="${PDN_CODES:-$HOME/software/nbody_codes}"
