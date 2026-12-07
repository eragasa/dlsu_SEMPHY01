#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

"$SCRIPT_DIR/verify-figures.sh"
if [[ ${SEMPHY_USE_SYSTEM_TEX:-0} != 1 ]]; then
  "$SCRIPT_DIR/install-texlive.sh"
fi
SEMPHY_VERIFY_CANONICAL_HASH=1 "$SCRIPT_DIR/build-manuscript.sh"

echo "Lecture-note verification completed successfully."
