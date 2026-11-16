#!/usr/bin/env bash
# The certification job: the suite check and the tests of tiers 0-2 on a compute node, then the certificate of the
# deployed hash in $PDN_DATA/certificates/ (prod_dmo_nbody.certify).
#
#   prod-dmo-nbody certify --submit [--nodes 2]   # from the frontend: queues this script through the scheduler
set -uo pipefail
# read whole before it runs: a deploy may replace this file under a running job
{
source "$(dirname "${BASH_SOURCE[0]}")/_env.sh"
pdn_activate
pdn_export
echo "$(date '+%F %T') host $(hostname), $(pdn_cores) cores, job ${OAR_JOB_ID:-none}"
cd "${PDN_REPO}"
exec python -m prod_dmo_nbody.cli certify "$@"
exit
}
