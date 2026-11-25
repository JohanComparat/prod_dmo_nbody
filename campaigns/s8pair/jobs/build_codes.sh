#!/usr/bin/env bash
# Build every code of the campaign and fetch the SWIFT tables; run in a job on a CPU node (the codes are built
# with -march=native for the AMD EPYC 9654 nodes).
#
#   bash build_codes.sh <root>         # <root>/plan.json gives the GADGET-4 build (Config.sh of the DM-only run)
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/_env.sh"
ROOT="${1:?usage: build_codes.sh <root>}"
REPO="$S8P/../.."
export PDN_MAKE_JOBS="${PDN_MAKE_JOBS:-$(s8p_cores)}"
echo "$(date '+%F %T') build on $(hostname), $PDN_MAKE_JOBS cores"
[[ -x "$PDN_CODES/builds/monofonic-a48a4f2/monofonIC" ]] || bash "$REPO/nbody/monofonic/build.sh"
[[ -x "$PDN_CODES/builds/swift-camels-4893386/swift" ]] || bash "$REPO/nbody/swift/build.sh" camels
[[ -x "$PDN_CODES/builds/swift-flamingo-v2026.04/swift" ]] || bash "$REPO/nbody/swift/build.sh" flamingo
[[ -x "$PDN_CODES/builds/mpgadget-3fe3ed4d/MP-Gadget" ]] || bash "$REPO/nbody/mpgadget/build.sh"
# GADGET-4: one build per Config.sh, named by its hash (prod_dmo_nbody.config.gadget.config_hash)
g4="$(python -c "import json; p=json.load(open('$ROOT/plan.json')); print(p['runs']['dmo_s8m']['build'])")"
if [[ ! -x "$g4/Gadget4" ]]; then
  mkdir -p "$g4"; cp "$ROOT/runs/dmo_s8m/Config.sh" "$g4/Config.sh"
  bash "$REPO/nbody/gadget4/build.sh" "$g4"
fi
# the tables of the EAGLE-XL and FLAMINGO subgrid models (SWIFT examples/FLAMINGO/get*.sh)
mkdir -p "$S8P_TABLES"; cd "$S8P_TABLES"
W=https://virgodb.cosma.dur.ac.uk/swift-webstorage
[[ -s UV_dust1_CR1_G1_shield1.hdf5 ]] || wget -q "$W/CoolingTables/COLIBRE/UV_dust1_CR1_G1_shield1.hdf5"
[[ -d yieldtables ]] || { wget -q "$W/YieldTables/EAGLE/yieldtables.tar.gz" && tar -xf yieldtables.tar.gz; }
[[ -d photometry ]] || { wget -q "$W/YieldTables/EAGLE/photometry.tar.gz" && tar -xf photometry.tar.gz; }
[[ -s X_Ray_tables_flamingo.hdf5 ]] || wget -q "$W/CoolingTables/COLIBRE/X_Ray_tables_flamingo.hdf5"
ls -la "$S8P_TABLES"
echo "$(date '+%F %T') builds done"
