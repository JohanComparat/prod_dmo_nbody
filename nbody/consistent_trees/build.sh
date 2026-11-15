#!/usr/bin/env bash
# Build consistent-trees in $PDN_CODES/consistent-trees with the env's compilers.
# -fcommon: the code relies on tentative definitions shared across files.
# Ported from the feasibility study (nbody/consistent_trees/build.sh).
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../_activate.sh"
SRC="${CTREES_SRC:-$PDN_CODES/consistent-trees}"
cd "$SRC"
make CC="$CC -fcommon"
