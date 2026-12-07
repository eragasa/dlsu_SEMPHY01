#!/usr/bin/env bash
set -euo pipefail

NOTES_ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
REPO_ROOT=$(cd "$NOTES_ROOT/.." && pwd)
cd "$NOTES_ROOT"

if ! command -v uv >/dev/null 2>&1; then
  echo "error: uv is required (https://docs.astral.sh/uv/)" >&2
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

if [[ ${SEMPHY_PORTABLE_FIGURE_CHECK:-0} == 1 ]]; then
  if ! command -v pdftoppm >/dev/null 2>&1; then
    echo "error: pdftoppm is required for the portable figure check" >&2
    exit 1
  fi
  uv run --frozen python - "$REPO_ROOT" "$artifact_dir/baseline" <<'PY'
from __future__ import annotations

import shutil
import subprocess
import sys
from pathlib import Path

root = Path(sys.argv[1])
baseline = Path(sys.argv[2])
tracked = subprocess.run(
    ["git", "-C", str(root), "ls-files", "lecture-notes/figures/*.pdf"],
    check=True,
    capture_output=True,
    text=True,
).stdout.splitlines()
for relative in tracked:
    destination = baseline / relative
    destination.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(root / relative, destination)
PY
fi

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
  if [[ ${SEMPHY_PORTABLE_FIGURE_CHECK:-0} != 1 ]]; then
    echo "error: notebook execution changed tracked figure PDFs" >&2
    echo "Regenerate and commit the stale artifacts with the locked environment." >&2
    exit 1
  fi

  uv run --frozen python - "$REPO_ROOT" "$artifact_dir" <<'PY'
from __future__ import annotations

import hashlib
import subprocess
import sys
from pathlib import Path

import numpy as np
from PIL import Image

root = Path(sys.argv[1])
artifact_dir = Path(sys.argv[2])
baseline = artifact_dir / "baseline"
render_dir = artifact_dir / "rendered"
render_dir.mkdir()

changed: list[str] = []
for old_pdf in sorted(baseline.rglob("*.pdf")):
    relative = old_pdf.relative_to(baseline)
    new_pdf = root / relative
    if hashlib.sha256(old_pdf.read_bytes()).digest() != hashlib.sha256(new_pdf.read_bytes()).digest():
        changed.append(str(relative))

failed = False
for index, relative in enumerate(changed):
    old_pdf = baseline / relative
    new_pdf = root / relative
    old_prefix = render_dir / f"{index:03d}-old"
    new_prefix = render_dir / f"{index:03d}-new"
    for source, prefix in ((old_pdf, old_prefix), (new_pdf, new_prefix)):
        subprocess.run(
            ["pdftoppm", "-singlefile", "-r", "200", "-png", str(source), str(prefix)],
            check=True,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )

    old_pixels = np.asarray(Image.open(old_prefix.with_suffix(".png")).convert("RGB"), dtype=np.int16)
    new_pixels = np.asarray(Image.open(new_prefix.with_suffix(".png")).convert("RGB"), dtype=np.int16)
    if old_pixels.shape != new_pixels.shape:
        print(f"portable figure mismatch: {relative}: raster sizes differ", file=sys.stderr)
        failed = True
        continue

    delta = np.abs(old_pixels - new_pixels)
    significant_fraction = float(np.mean(np.any(delta > 16, axis=2)))
    mean_channel_delta = float(np.mean(delta))
    print(
        f"portable figure comparison: {relative}: "
        f"significant pixels={significant_fraction:.4%}, "
        f"mean channel delta={mean_channel_delta:.4f}"
    )
    if significant_fraction > 0.003 or mean_channel_delta > 0.25:
        failed = True

if failed:
    print("error: regenerated figures are not visually equivalent to tracked PDFs", file=sys.stderr)
    sys.exit(1)
print(f"Portable raster comparison accepted {len(changed)} platform-dependent PDF(s).")
PY
fi

PYTHONPATH=figures/src uv run --frozen pytest -q figures/tests

figure_count=$(git -C "$REPO_ROOT" ls-files 'lecture-notes/figures/*.pdf' | wc -l | tr -d ' ')
echo "Figure verification passed: ${#notebooks[@]} notebooks, ${figure_count} tracked PDFs, and tests."
