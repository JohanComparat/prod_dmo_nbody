#!/usr/bin/env bash
# Shared environment of the s8pair job scripts.  Sourced, never executed.
# The repository's jobs/_env.sh gives the site, the conda env (dev-full on Kraken) and PYTHONPATH; this file adds
# the campaign's directories: S8P_DATA (outputs, default /bettik/PROJECTS/$PDN_PROJECT/$USER/prod_dmo_nbody_s8pair
# on Kraken), S8P_TABLES (cooling, yield, photometry and X-ray tables) and the campaign directory S8P.
S8P="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$S8P/../../jobs/_env.sh"
pdn_activate
: "${PDN_CODES:=$HOME/software/nbody_codes}"
case "$PDN_SITE" in
  kraken-*) : "${S8P_DATA:=/bettik/PROJECTS/${PDN_PROJECT:?}/$USER/prod_dmo_nbody_s8pair}" ;;
  *)        : "${S8P_DATA:=$HOME/data/prod_dmo_nbody_s8pair}" ;;
esac
: "${S8P_TABLES:=$S8P_DATA/tables}"
export S8P PDN_CODES S8P_DATA S8P_TABLES
export MPLCONFIGDIR="$S8P_DATA/cache/matplotlib"
mkdir -p "$S8P_DATA/logs" "$MPLCONFIGDIR"
s8p_cores () { env -u OMP_NUM_THREADS nproc; }
s8p_py () { python "$S8P/s8pair.py" "$@"; }
