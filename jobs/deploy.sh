#!/usr/bin/env bash
# From the laptop: send the committed tree of this repository to the cluster frontend, through one ssh connection.
#
#   jobs/deploy.sh                       # to $PDN_SSH_HOST (sites/site.local.sh), into ~/software/prod_dmo_nbody
#   PDN_SSH_HOST=kraken-gpu jobs/deploy.sh   # the GPU frontend, whose home is not that of kraken-cpu
#
# The tree goes as `git archive HEAD` into a new directory that then replaces the deployed one, with the hash in
# DEPLOYED_FROM (prod_dmo_nbody.provenance reads it) and, in sites/site.local.sh, the project PDN_PROJECT.
# Refused with uncommitted changes, and while a job of this package (pdn_*) that runs from the target directory
# waits or runs: on the NFS home of Kraken a replaced script becomes a stale file handle under the job reading it
# (feasibility, 25 October 2026).  Another directory (PDN_REMOTE_REPO) can be deployed beside running jobs.
# The env (dev-full) and the external codes ($PDN_CODES) are not sent: they are on the cluster already.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
# a host or project given on the command line wins over sites/site.local.sh
_host="${PDN_SSH_HOST:-}" _project="${PDN_PROJECT:-}" _dest="${PDN_REMOTE_REPO:-}"
[[ -r "$ROOT/sites/site.local.sh" ]] && source "$ROOT/sites/site.local.sh"
PDN_SSH_HOST="${_host:-${PDN_SSH_HOST:-}}" PDN_PROJECT="${_project:-${PDN_PROJECT:-}}"
PDN_REMOTE_REPO="${_dest:-${PDN_REMOTE_REPO:-}}"
HOST="${PDN_SSH_HOST:?set PDN_SSH_HOST in sites/site.local.sh}"
: "${PDN_PROJECT:?set PDN_PROJECT in sites/site.local.sh}"
DEST="${PDN_REMOTE_REPO:-software/prod_dmo_nbody}"
# relative to the remote home, or absolute (on Kraken /bettik when the /home is full)
[[ "$DEST" == /* ]] || DEST="~/$DEST"
CM="$HOME/.ssh/cm-%r@%h:%p"
SSH=(ssh -o ControlMaster=auto -o "ControlPath=$CM" -o ControlPersist=4h)
"${SSH[@]}" -O check "$HOST" 2>/dev/null || "${SSH[@]}" -fN "$HOST"

[[ -z "$(git -C "$ROOT" status --porcelain --untracked-files=no)" ]] || { echo "deploy: commit first" >&2; exit 1; }
# the live jobs of this package that run from $DEST (a job whose command is unknown counts as one of them)
live="$("${SSH[@]}" "$HOST" "echo $DEST; oarstat -u -f -J 2>/dev/null || echo '{}'" 2>/dev/null | python3 -c '
import json, sys
dest = sys.stdin.readline().strip().rstrip("/") + "/"
d = json.loads(sys.stdin.read() or "{}") or {}
print(" ".join(str(v["id"]) + ":" + v["name"] for v in d.values()
               if (v.get("name") or "").startswith("pdn_") and v.get("state") not in ("Terminated", "Error")
               and dest in (v.get("command") or dest)))')"
[[ -z "$live" ]] || { echo "deploy: jobs of this package on $HOST run from $DEST ($live): refused" >&2; exit 1; }

hash="$(git -C "$ROOT" rev-parse HEAD)"
git -C "$ROOT" archive --format=tar HEAD | "${SSH[@]}" "$HOST" "set -e
  rm -rf $DEST.new && mkdir -p $DEST.new && tar -x -C $DEST.new
  echo $hash > $DEST.new/DEPLOYED_FROM
  printf 'export PDN_PROJECT=%q\n' '$PDN_PROJECT' > $DEST.new/sites/site.local.sh
  rm -rf $DEST && mv $DEST.new $DEST"
echo "deployed $hash to $HOST:$DEST"
"${SSH[@]}" "$HOST" "cd $DEST && bash -c 'source jobs/_env.sh && pdn_activate && python -m prod_dmo_nbody.cli site && python -m prod_dmo_nbody.cli version'" 2>&1 \
  | grep -v -E '^\*|RESTRICTED|If you|you.ve accepted|perseus|^$' || true
