#!/usr/bin/env bash
# One job of one run of the campaign: start, or continue from the restart files, until the walltime.
#
#   bash run.sh <root> <run>            # <run> = dmo_s8m, eagle_s8p, flamingo_s8m, astrid_s8p, ...
#
# S8P_WALLTIME_H (set by submit.sh) is the job's walltime; each code stops 0.75 h before it and writes its restart
# files (SWIFT Restarts:max_run_time, GADGET-4 and MP-Gadget TimeLimitCPU).  A run is complete when its z = 0
# output exists; a later job then exits at once.  Wall time per step goes to the codes' own logs (SWIFT
# timesteps.txt, GADGET-4 and MP-Gadget cpu.txt), from which the cost is read.
set -uo pipefail
{
source "$(dirname "${BASH_SOURCE[0]}")/_env.sh"
ROOT="${1:?usage: run.sh <root> <run>}"; RUN="${2:?}"
read -r CODE DIR BUILD < <(python -c "import json; r=json.load(open('$ROOT/plan.json'))['runs']['$RUN']; print(r['code'], r['dir'], r['build'])")
NC="$(s8p_cores)"
LIMIT_H="$(python -c "print(max(0.25, ${S8P_WALLTIME_H:?} - 0.75))")"
LIMIT_S="$(python -c "print(int($LIMIT_H * 3600))")"
cd "$DIR"
s8p_py done "$ROOT" "$RUN" > /dev/null 2>&1 && { echo "$RUN complete"; exit 0; }
echo "$(date '+%F %T') $RUN ($CODE) on $(hostname), $NC cores, job ${OAR_JOB_ID:-none}, limit ${LIMIT_H} h"
case "$CODE" in
  gadget4)
    sed -i "s/^TimeLimitCPU .*/TimeLimitCPU                     $LIMIT_S/" param.txt
    flag=""; [[ -d output/restartfiles ]] && flag=1
    mpirun -np "$NC" --bind-to core "$BUILD/Gadget4" param.txt $flag > "gadget4.${OAR_JOB_ID:-local}.log" 2>&1
    ;;
  swift-*)
    flag=(); compgen -G "restart/*.rst" > /dev/null && flag=(--restart)
    model=--eagle; [[ "$CODE" == swift-flamingo ]] && model=--flamingo
    "$BUILD/swift" --cosmology "$model" --threads="$NC" --pin "${flag[@]}" \
      -P "Restarts:max_run_time:$LIMIT_H" params.yml > "swift.${OAR_JOB_ID:-local}.log" 2>&1
    ;;
  mpgadget)
    ranks="${S8P_MPI_RANKS:-8}"
    export OMP_NUM_THREADS=$(( NC / ranks ))
    sed -i "s/^TimeLimitCPU = .*/TimeLimitCPU = $LIMIT_S/" paramfile.gadget
    flag=""; [[ -s output/LastSnapNum.txt ]] && flag=1
    mpirun -np "$ranks" --map-by "slot:PE=$OMP_NUM_THREADS" --bind-to core "$BUILD/MP-Gadget" paramfile.gadget $flag \
      > "mpgadget.${OAR_JOB_ID:-local}.log" 2>&1
    ;;
esac
status=$?
echo "$(date '+%F %T') $RUN exit $status"
exit $status
}
