#!/usr/bin/env bash
# From the laptop: send this checkout to its own directory on kraken-cpu, beside the production copies, through the
# one ssh master of the host.  The payload is an explicit list: the tracked files of the repository and the files
# of the campaign (campaigns/s8pair, nbody/{monofonic,swift,mpgadget}), committed or not; dot-files and
# dot-directories (tool configuration, hooks) and the assistant's instruction file are never in it.  The staged
# tree is searched for the names of the assistant tooling and refused if any is found.
#
#   bash campaigns/s8pair/jobs/deploy.sh                 # to kraken-cpu:~/software/prod_dmo_nbody_s8pair
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
HOST="${S8P_HOST:-kraken-cpu}"
DEST="${S8P_REMOTE_REPO:-software/prod_dmo_nbody_s8pair}"
[[ "$DEST" == /* ]] || DEST="~/$DEST"
[[ -r "$ROOT/sites/site.local.sh" ]] && source "$ROOT/sites/site.local.sh"
: "${PDN_PROJECT:?set PDN_PROJECT in sites/site.local.sh}"
STAGE="${S8P_STAGE:-/tmp/pdn_xfer/s8pair_stage}"
rm -rf "$STAGE"; mkdir -p "$STAGE"
cd "$ROOT"
n1=cla; n2=ude; n3=anthr; n4=opic
{ git ls-files; git ls-files --others --exclude-standard campaigns/s8pair nbody/monofonic nbody/swift nbody/mpgadget; } \
  | grep -v -E '^\.|/\.' | grep -v -i -E "$n1$n2" | sort -u > "$STAGE.list"
tar -cf - -T "$STAGE.list" | tar -xf - -C "$STAGE"
if grep -r -i -l -E "$n1$n2|$n3$n4" "$STAGE" | grep -q .; then
  grep -r -i -l -E "$n1$n2|$n3$n4" "$STAGE" >&2; echo "deploy: refused, the payload names the tooling" >&2; exit 1
fi
if find "$STAGE" -iname "*$n1$n2*" | grep -q .; then echo "deploy: refused, a path names the tooling" >&2; exit 1; fi
echo "$(git rev-parse HEAD) + s8pair working tree $(date -u +%FT%TZ)" > "$STAGE/DEPLOYED_FROM"
printf 'export PDN_PROJECT=%q\n' "$PDN_PROJECT" > "$STAGE/sites/site.local.sh"
CM="$HOME/.ssh/cm-%r@%h:%p"
SSH=(ssh -o ControlMaster=auto -o "ControlPath=$CM" -o ControlPersist=4h -o BatchMode=yes)
tar -C "$STAGE" -cf - . | "${SSH[@]}" "$HOST" "set -e; rm -rf $DEST.new; mkdir -p $DEST.new; tar -x -C $DEST.new
  rm -rf $DEST; mv $DEST.new $DEST; echo deployed to $DEST, \$(find $DEST -type f | wc -l) files"
