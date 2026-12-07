#!/usr/bin/env bash
set -euo pipefail

NOTES_ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
REPO_ROOT=$(cd "$NOTES_ROOT/.." && pwd)
cd "$NOTES_ROOT"

if ! command -v uv >/dev/null 2>&1; then
  echo "error: uv is required (https://docs.astral.sh/uv/)" >&2
  exit 1
fi
if ! command -v latexmk >/dev/null 2>&1; then
  echo "error: latexmk is required to build the manuscript" >&2
  exit 1
fi

uv sync --frozen

hash_figures() {
  uv run --frozen python - "$REPO_ROOT" <<'PY'
from __future__ import annotations

import hashlib
import subprocess
import sys
from pathlib import Path

root = Path(sys.argv[1])
tracked = subprocess.run(
    ["git", "-C", str(root), "ls-files", "lecture-notes/figures/*.pdf"],
    check=True,
    capture_output=True,
    text=True,
).stdout.splitlines()
for relative in sorted(tracked):
    digest = hashlib.sha256((root / relative).read_bytes()).hexdigest()
    print(f"{digest}  {relative}")
PY
}

artifact_dir=$(mktemp -d)
trap 'rm -rf "$artifact_dir"' EXIT
hash_figures > "$artifact_dir/before.sha256"

notebooks=()
while IFS= read -r notebook; do
  notebooks+=("$notebook")
done < <(find figures -name '*.ipynb' | sort)

uv run --frozen jupyter nbconvert \
  --execute \
  --to notebook \
  --output-dir "$artifact_dir/executed-notebooks" \
  --ExecutePreprocessor.timeout=600 \
  "${notebooks[@]}"

hash_figures > "$artifact_dir/after.sha256"
if ! diff -u "$artifact_dir/before.sha256" "$artifact_dir/after.sha256"; then
  echo "error: notebook execution changed tracked figure PDFs" >&2
  echo "Regenerate and commit the stale artifacts with the locked environment." >&2
  exit 1
fi

PYTHONPATH=figures/src uv run --frozen pytest -q figures/tests

# Fix PDF timestamps and trailer IDs; the title page also avoids wall-clock dates.
export SOURCE_DATE_EPOCH=946684800
export FORCE_SOURCE_DATE=1
latexmk -gg -pdf -interaction=nonstopmode -halt-on-error main.tex
if grep -E -n \
  'LaTeX Warning|Package .* Warning|Overfull|Underfull|Citation.*undefined|Reference.*undefined|There were undefined references' \
  main.log; then
  echo "error: the manuscript build emitted LaTeX warnings" >&2
  exit 1
fi

echo "Reproducibility verification passed: ${#notebooks[@]} notebooks, tests, figures, and manuscript."
