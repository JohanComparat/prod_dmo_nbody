#!/usr/bin/env bash
# One job of a run: every stage of the run not done yet, until the walltime.
#
#   jobs/run_part.sh <run_id> [<options of prod-dmo-nbody run>]
#
# The scheduler sets PDN_WALLTIME_H (prod_dmo_nbody.sched: the local and OAR adapters), and PDN_CORES_PER_NODE
# and PDN_MEM_PER_NODE_GB for a job on part of a node; otherwise the cores are those of the job's cpuset.
# Python holds the run's lock, ends the codes on SIGTERM or SIGUSR2 and records every stage in the ledger;
# exec hands it the signals of the scheduler directly.
set -uo pipefail
# read whole before it runs: a deploy may replace this file under a running job
{
source "$(dirname "${BASH_SOURCE[0]}")/_env.sh"
pdn_activate
: "${PDN_CORES_PER_NODE:=$(pdn_cores)}"
export PDN_CORES_PER_NODE
pdn_export
echo "$(date '+%F %T') host $(hostname), ${PDN_CORES_PER_NODE} cores, job ${OAR_JOB_ID:-none}, code $(python -c 'from prod_dmo_nbody import provenance; print(provenance.git_hash())')"
run="$1"; shift
exec python -m prod_dmo_nbody.cli run "$run" --stage all --walltime-h "${PDN_WALLTIME_H:?PDN_WALLTIME_H is not set}" "$@"
exit
}
