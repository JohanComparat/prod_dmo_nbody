#!/usr/bin/env bash
# Generate every initial condition of the campaign with monofonIC, convert the two-fluid Gadget file to MP-Gadget's
# bigfile, and check that all carry one white noise (<root>/ics_check.json).
#
#   bash ics.sh <root>
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/_env.sh"
ROOT="${1:?usage: ics.sh <root>}"
MF="$PDN_CODES/builds/monofonic-a48a4f2/monofonIC"
export OMP_NUM_THREADS="$(s8p_cores)"
for d in "$ROOT"/ics/*/; do
  [[ -e "$d/ics.done" ]] && continue
  sed -i "s/^NumThreads .*/NumThreads      = $OMP_NUM_THREADS/" "$d/monofonic.conf"
  echo "$(date '+%F %T') monofonIC $(basename "$d")"
  (cd "$d" && rm -f ics.hdf5 && mpirun -np 1 --bind-to none "$MF" monofonic.conf > monofonic.log 2>&1 && touch ics.done) \
    || { tail -30 "$d/monofonic.log"; exit 1; }
done
for tag in s8m s8p; do
  d="$ROOT/ics/hydro_gadget_$tag"
  [[ -d "$d/IC" ]] || s8p_py to-bigfile "$d/ics.hdf5" "$d/IC"
done
s8p_py check-ics "$ROOT"
echo "$(date '+%F %T') ics done"
