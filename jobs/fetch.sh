#!/usr/bin/env bash
# From the laptop: bring back from the cluster the ledger, the job logs and what the runs keep, through one ssh
# connection, into $PDN_DATA/<host>/ of the laptop (prod-dmo-nbody status reads it with PDN_DATA set there).
#
#   jobs/fetch.sh                  # every run
#   jobs/fetch.sh <run> [<run>]    # these runs only
#
# Snapshots, restart files and scratch never come back; the products, catalogues, trees, light-cone shells,
# configuration, provenance and manifest of each run do.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
[[ -r "$ROOT/sites/site.local.sh" ]] && source "$ROOT/sites/site.local.sh"
HOST="${PDN_SSH_HOST:?set PDN_SSH_HOST in sites/site.local.sh}"
DEST_REPO="${PDN_REMOTE_REPO:-software/prod_dmo_nbody}"
# relative to the remote home, or absolute (on Kraken /bettik when the /home is full)
[[ "$DEST_REPO" == /* ]] || DEST_REPO="~/$DEST_REPO"
CM="$HOME/.ssh/cm-%r@%h:%p"
SSH=(ssh -o ControlMaster=auto -o "ControlPath=$CM" -o ControlPersist=4h)
"${SSH[@]}" -O check "$HOST" 2>/dev/null || "${SSH[@]}" -fN "$HOST"
remote="$("${SSH[@]}" "$HOST" "cd $DEST_REPO && bash -c 'source jobs/_env.sh && pdn_activate && python -m prod_dmo_nbody.cli site --shell'" 2>/dev/null \
  | sed -n "s/^export PDN_DATA=//p" | tr -d "'")"
[[ -n "$remote" ]] || { echo "fetch: no PDN_DATA on $HOST" >&2; exit 1; }
local_data="$(cd "$ROOT" && python3 -m prod_dmo_nbody.cli site --shell | sed -n "s/^export PDN_DATA=//p" | tr -d "'")"
dest="$local_data/$HOST"
mkdir -p "$dest/runs"
for d in ledger logs certificates validation; do
  rsync -a -e "${SSH[*]}" "$HOST:$remote/$d" "$dest/" 2>/dev/null || true
done
runs=("$@")
[[ ${#runs[@]} -gt 0 ]] || runs=($("${SSH[@]}" "$HOST" "ls $remote/runs 2>/dev/null" 2>/dev/null || true))
for run in "${runs[@]}"; do
  rsync -a -e "${SSH[*]}" --exclude=scratch --exclude=restart "$HOST:$remote/runs/$run" "$dest/runs/" \
    || echo "fetch: $run not on $HOST" >&2
done
echo "fetched into $dest"
