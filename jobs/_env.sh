#!/usr/bin/env bash
# Shared environment of every job script.  Sourced, never executed.
#
#   1. sites/site.local.sh (git-ignored): the account settings;
#   2. sites/$PDN_SITE.sh: the conda bootstrap of the site;
#   3. pdn_activate: the conda env; pdn_export: every PDN_* variable resolved by prod_dmo_nbody/site.py.
# A variable already set in the environment wins over both files.

_PDN_JOBS="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# The checkout this file belongs to, not a fixed path: a second checkout must not drive the first.
PDN_REPO="${PDN_REPO:-$(dirname "${_PDN_JOBS}")}"
export PDN_REPO
# This checkout's package first: the deployed copy on Kraken is not installed in the env.
export PYTHONPATH="${PDN_REPO}${PYTHONPATH:+:${PYTHONPATH}}"

# The site, from the host name; prod_dmo_nbody.site.detect applies the same rule (tested).
pdn_detect_site () {
    case "${PDN_HOSTNAME:-$(hostname)}" in
        kraken-g*) echo kraken-gpu ;;
        kraken*)   echo kraken-cpu ;;
        dahu*)     echo dahu ;;
        *)         echo laptop ;;
    esac
}

if [ -r "${PDN_REPO}/sites/site.local.sh" ]; then
    # shellcheck disable=SC1091
    source "${PDN_REPO}/sites/site.local.sh"
fi
PDN_SITE="${PDN_SITE:-$(pdn_detect_site)}"
export PDN_SITE
# shellcheck disable=SC1090
source "${PDN_REPO}/sites/${PDN_SITE}.sh"

# Single-threaded numerical libraries unless a stage asks for more.
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
# No byte-code next to the code: the deployed copy may sit on a full file system (the Kraken /home was full on
# 18 November 2026, which failed a certificate and a run on numba's cache).
export PYTHONDONTWRITEBYTECODE=1

# Cores of this node: nproc honours OMP_NUM_THREADS, so it is unset for the count.
pdn_cores () {
    env -u OMP_NUM_THREADS -u OMP_THREAD_LIMIT nproc
}

# Conda activation reads unset variables (and so does the cuda-nvcc activation script): not under set -u.
pdn_activate () {
    local had_u=0
    case $- in *u*) had_u=1 ;; esac
    set +u
    # shellcheck disable=SC1091
    source "${PDN_CONDA}/etc/profile.d/conda.sh"
    conda activate "${PDN_ENV}"
    [ "${had_u}" = 1 ] && set -u
    return 0
}

# Every PDN_* variable, resolved and validated by Python.
pdn_export () {
    eval "$(python -m prod_dmo_nbody.cli site --shell)"
    pdn_caches
}

# The caches of the codes in $PDN_CACHE (default $PDN_DATA/cache), never in the home: numba's compiled kernels,
# matplotlib's configuration, and the shared directories of the tests on several nodes.
pdn_caches () {
    export PDN_CACHE="${PDN_CACHE:-${PDN_DATA:?pdn_caches needs PDN_DATA}/cache}"
    # one numba cache per job: concurrent jobs writing one cache left a truncated index that every later load
    # failed on (the certificates of 17fe66e, OAR 1748140 and 1748141); the ranks of a job each take a subdirectory
    export NUMBA_CACHE_DIR="${PDN_CACHE}/numba${OAR_JOB_ID:+/job-${OAR_JOB_ID}}" MPLCONFIGDIR="${PDN_CACHE}/matplotlib"
    mkdir -p "${NUMBA_CACHE_DIR}" "${MPLCONFIGDIR}"
}
