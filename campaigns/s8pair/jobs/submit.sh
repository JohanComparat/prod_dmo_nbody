#!/usr/bin/env bash
# Submit the jobs of the campaign on Kraken (kraken-cpu frontend), one oarsub per job; DRY=1 prints them only.
#
#   bash submit.sh build   <root>                                   # the codes and tables (32 cores, 3 h)
#   bash submit.sh ics     <root> [after]                           # initial conditions and their check (32 cores, 2 h)
#   bash submit.sh run     <root> <run> <cores> <hours> [parts] [after]   # parts chained jobs of <hours> each
#   bash submit.sh analyse <root> [after] [runs...]                 # maps and P(k) (32 cores, 4 h)
#
# Jobs are named s8p_<what>, logs go to $S8P_DATA/logs, the project is $PDN_PROJECT and the nodes those the codes
# were built for (PDN_CPU_CONSTRAINT, AMD EPYC 9654).  S8P_MPI_RANKS sets the MPI ranks of an MP-Gadget job.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/_env.sh"
CONSTRAINT="${PDN_CPU_CONSTRAINT:-cpumodel='AMD EPYC 9654'}"
what="${1:?usage: submit.sh build|ics|run|analyse <root> ...}"; ROOT="${2:?}"; shift 2

sub () {  # name cores hours after script args...
  local name="$1" cores="$2" hours="$3" after="$4"; shift 4
  local wt; wt="$(python -c "m=-(-round($hours*60)//1); print(f'{m//60:02d}:{m%60:02d}:00')")"
  local cmd=(oarsub --project "$PDN_PROJECT" --name "$name" -l "/nodes=1/core=$cores,walltime=$wt" -p "$CONSTRAINT"
             --stdout "$S8P_DATA/logs/$name.%jobid%.out" --stderr "$S8P_DATA/logs/$name.%jobid%.err")
  [[ -n "$after" ]] && cmd+=(-a "$after")
  cmd+=("env S8P_WALLTIME_H=$hours S8P_MPI_RANKS=${S8P_MPI_RANKS:-8} bash $*")
  if [[ "${DRY:-0}" == 1 ]]; then printf '%q ' "${cmd[@]}" >&2; echo >&2; echo PREV; return; fi
  local out; out="$("${cmd[@]}" 2>&1)"
  printf '%s\n%s\n' "$(date '+%F %T') $name" "$out" >> "$S8P_DATA/logs/submitted.txt"
  echo "$out" >&2
  echo "$out" | sed -n 's/^OAR_JOB_ID=//p'
}

case "$what" in
  build)   sub s8p_build 32 3 "${1:-}" "$HERE/build_codes.sh" "$ROOT" | tail -1 ;;
  ics)     sub s8p_ics 32 2 "${1:-}" "$HERE/ics.sh" "$ROOT" | tail -1 ;;
  run)
    run="${1:?run}"; cores="${2:?cores}"; hours="${3:?hours}"; parts="${4:-1}"; after="${5:-}"
    for ((i = 1; i <= parts; i++)); do
      after="$(sub "s8p_${run}_p$i" "$cores" "$hours" "$after" "$HERE/run.sh" "$ROOT" "$run" | tail -1)"
      echo "s8p_${run}_p$i: $after"
    done ;;
  analyse) after="${1:-}"; shift || true
           sub s8p_analyse 32 4 "$after" "$HERE/analyse.sh" "$ROOT" "$@" | tail -1 ;;
  *) echo "submit.sh: unknown $what" >&2; exit 2 ;;
esac
