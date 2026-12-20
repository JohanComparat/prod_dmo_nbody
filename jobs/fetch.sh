#!/usr/bin/env bash
# From the laptop: bring back from the cluster the ledger, the job logs and what the runs keep, through one ssh
# connection, into $PDN_DATA/<host>/ of the laptop (prod-dmo-nbody status reads it with PDN_DATA set there).
#
#   jobs/fetch.sh                  # every run
#   jobs/fetch.sh <run> [<run>]    # these runs only
#   jobs/fetch.sh --lightcone ...  # with the light-cone shells
#   jobs/fetch.sh --validation ... # with the validation directory of the cluster
#   jobs/fetch.sh --no-catalogues ... # without the halo catalogues and trees (1 GB or more per 752^3 run)
#   PDN_SSH_HOST=dahu PDN_REMOTE_REPO=software/prod_dmo_nbody_s5 jobs/fetch.sh   # dahu, into $PDN_DATA/dahu/
#
# PDN_REMOTE_REPO names the deployed copy whose site settings give the cluster's PDN_DATA.
#
# Snapshots, restart files and scratch never come back.  Each out_*.h5 comes back without its stored Fourier modes
# (spectra/modes, halostats/modes: about 54 of 58 MB at L1334_N0315), copied without them on the cluster into
# $PDN_DATA/fetch_stage first; the catalogues, trees, configuration, logs and manifest come back as they are.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
# a host or copy given on the command line wins over sites/site.local.sh (PDN_SSH_HOST=dahu jobs/fetch.sh)
_host="${PDN_SSH_HOST:-}" _repo="${PDN_REMOTE_REPO:-}"
[[ -r "$ROOT/sites/site.local.sh" ]] && source "$ROOT/sites/site.local.sh"
PDN_SSH_HOST="${_host:-${PDN_SSH_HOST:-}}" PDN_REMOTE_REPO="${_repo:-${PDN_REMOTE_REPO:-}}"
HOST="${PDN_SSH_HOST:?set PDN_SSH_HOST in sites/site.local.sh}"
DEST_REPO="${PDN_REMOTE_REPO:-software/prod_dmo_nbody}"
# relative to the remote home, or absolute (on Kraken /bettik when the /home is full)
[[ "$DEST_REPO" == /* ]] || DEST_REPO="~/$DEST_REPO"
CM="$HOME/.ssh/cm-%r@%h:%p"
SSH=(ssh -o ControlMaster=auto -o "ControlPath=$CM" -o ControlPersist=4h)
"${SSH[@]}" -O check "$HOST" 2>/dev/null || "${SSH[@]}" -fN "$HOST"
remote="$("${SSH[@]}" "$HOST" "cd $DEST_REPO && bash -c 'source jobs/_env.sh && pdn_activate && OMP_NUM_THREADS=1 python -m prod_dmo_nbody.cli site --shell'" 2>/dev/null \
  | sed -n "s/^export PDN_DATA=//p" | tr -d "'")"
[[ -n "$remote" ]] || { echo "fetch: no PDN_DATA on $HOST" >&2; exit 1; }
local_data="$(cd "$ROOT" && python3 -m prod_dmo_nbody.cli site --shell | sed -n "s/^export PDN_DATA=//p" | tr -d "'")"
dest="$local_data/$HOST"
mkdir -p "$dest/runs"
lightcone=0; validation=0; catalogues=1
while [[ "${1:-}" == --* ]]; do
  case "$1" in --lightcone) lightcone=1 ;; --validation) validation=1 ;; --no-catalogues) catalogues=0 ;; *) echo "fetch: unknown option $1" >&2; exit 2 ;; esac
  shift
done
dirs=(ledger logs certificates); [[ $validation == 1 ]] && dirs+=(validation)
# the ledger is a mirror of the cluster's: records moved out of it there (to an attic) go here too
for d in "${dirs[@]}"; do
  del=(); [[ $d == ledger ]] && del=(--delete)
  rsync -a "${del[@]}" -e "${SSH[*]}" "$HOST:$remote/$d" "$dest/" 2>/dev/null || true
done
runs=("$@")
[[ ${#runs[@]} -gt 0 ]] || runs=($("${SSH[@]}" "$HOST" "ls $remote/runs 2>/dev/null" 2>/dev/null || true))
excl=(--exclude=scratch --exclude=restart --exclude=/*/products/out_*.h5)
[[ $lightcone == 1 ]] || excl+=(--exclude=lightcone)
[[ $catalogues == 1 ]] || excl+=(--exclude=catalogues)
# copy of every out_*.h5 newer than its staged copy, without the groups named modes
strip='
import os, sys, h5py
src, dst = sys.argv[1], sys.argv[2]
os.makedirs(dst, exist_ok=True)
for n in sorted(os.listdir(src)):
    if not (n.startswith("out_") and n.endswith(".h5")):
        continue
    a, b = os.path.join(src, n), os.path.join(dst, n)
    if os.path.exists(b) and os.path.getmtime(b) >= os.path.getmtime(a):
        continue
    def walk(g, h):
        h.attrs.update(g.attrs)
        for k, v in g.items():
            if k == "modes":
                continue
            if isinstance(v, h5py.Group):
                walk(v, h.create_group(k))
            else:
                g.copy(k, h, name=k)
    try:
        with h5py.File(a, "r") as fa, h5py.File(b + ".tmp", "w") as fb:
            walk(fa, fb)
    except Exception as e:
        print(f"fetch: {a} unreadable on the cluster ({type(e).__name__}: {e})", file=sys.stderr)
        if os.path.exists(b + ".tmp"):
            os.remove(b + ".tmp")
        continue
    os.replace(b + ".tmp", b)
'
for run in "${runs[@]}"; do
  rsync -a -e "${SSH[*]}" "${excl[@]}" "$HOST:$remote/runs/$run" "$dest/runs/" \
    || { echo "fetch: $run not on $HOST" >&2; continue; }
  stage="$remote/fetch_stage/$run/products"
  "${SSH[@]}" "$HOST" "cd $DEST_REPO && bash -c 'source jobs/_env.sh && pdn_activate && OMP_NUM_THREADS=1 python - $remote/runs/$run/products $stage'" <<< "$strip" \
    && rsync -a -e "${SSH[*]}" "$HOST:$stage/" "$dest/runs/$run/products/" \
    || echo "fetch: products of $run not copied" >&2
done
echo "fetched into $dest"
