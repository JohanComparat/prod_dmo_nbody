#!/usr/bin/env bash
# From the laptop: bring back the light products of the campaign into ~/data/prod_dmo_nbody_s8pair/<tag>/:
# plan, configuration, the check of the initial conditions, each run's parameters, logs and cost files
# (SWIFT timesteps.txt, GADGET-4 and MP-Gadget cpu.txt) and its analysis/ (maps and P(k)); never snapshots,
# initial conditions or restart files.
#
#   bash campaigns/s8pair/jobs/fetch.sh <tag>            # <tag> = test128, full, ...
set -euo pipefail
TAG="${1:?usage: fetch.sh <tag>}"
HOST="${S8P_HOST:-kraken-cpu}"
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
[[ -r "$ROOT/sites/site.local.sh" ]] && source "$ROOT/sites/site.local.sh"
REMOTE="${S8P_REMOTE_DATA:-/bettik/PROJECTS/${PDN_PROJECT:?}/comparaj/prod_dmo_nbody_s8pair}"
DEST="${S8P_LOCAL_DATA:-$HOME/data/prod_dmo_nbody_s8pair}/$TAG"
mkdir -p "$DEST"
CM="$HOME/.ssh/cm-%r@%h:%p"
SSH="ssh -o ControlMaster=auto -o ControlPath=$CM -o ControlPersist=4h -o BatchMode=yes"
rsync -a -e "$SSH" --prune-empty-dirs \
  --include='*/' --include='plan.json' --include='config.yaml' --include='ics_check.json' \
  --include='monofonic.conf' --include='monofonic.log' \
  --include='params.yml' --include='param.txt' --include='paramfile.gadget' --include='Config.sh' \
  --include='used_parameters.yml' --include='unused_parameters.yml' --include='timesteps.txt' \
  --include='statistics.txt' --include='SFR.txt' --include='cpu.txt' --include='*.log' \
  --include='analysis/***' --exclude='*' "$HOST:$REMOTE/$TAG/" "$DEST/"
rsync -a -e "$SSH" "$HOST:$REMOTE/logs/" "$DEST/../logs/" 2>/dev/null || true
echo "fetched into $DEST"
