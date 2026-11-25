#!/usr/bin/env bash
# Maps (5 Mpc/h slab, 512^2) and power spectra of every finished run of the campaign, into <run>/analysis/.
#
#   bash analyse.sh <root> [<run> ...]
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/_env.sh"
ROOT="${1:?usage: analyse.sh <root> [<run> ...]}"; shift
runs=("$@")
[[ ${#runs[@]} -gt 0 ]] || runs=($(python -c "import json; print(' '.join(json.load(open('$ROOT/plan.json'))['runs']))"))
for r in "${runs[@]}"; do
  echo "$(date '+%F %T') analyse $r"
  s8p_py analyse "$ROOT" "$r" || echo "analyse: $r failed or not finished" >&2
done
