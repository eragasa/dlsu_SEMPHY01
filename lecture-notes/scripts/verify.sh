#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

"$SCRIPT_DIR/verify-figures.sh"
"$SCRIPT_DIR/build-manuscript.sh"

echo "Lecture-note verification completed successfully."
