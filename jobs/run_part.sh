#!/usr/bin/env bash
# One job of a run: every stage of the run not done yet, until the walltime.
#
#   jobs/run_part.sh <run_id> [<options of prod-dmo-nbody run>]
#
# The scheduler sets PDN_WALLTIME_H (the local one does; the OAR adapter of P3 passes the job's walltime).
# Python holds the run's lock, ends the codes on SIGTERM or SIGUSR2 and records every stage in the ledger;
# exec hands it the signals of the scheduler directly.
set -uo pipefail
# read whole before it runs: a deploy may replace this file under a running job
{
source "$(dirname "${BASH_SOURCE[0]}")/_env.sh"
pdn_activate
pdn_export
run="$1"; shift
exec python -m prod_dmo_nbody.cli run "$run" --stage all --walltime-h "${PDN_WALLTIME_H:?PDN_WALLTIME_H is not set}" "$@"
exit
}
