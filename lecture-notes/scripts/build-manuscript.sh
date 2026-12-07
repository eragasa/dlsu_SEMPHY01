#!/usr/bin/env bash
set -euo pipefail

NOTES_ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
TEXLIVE_ROOT=${TEXLIVE_ROOT:-"$NOTES_ROOT/.texlive/2025"}
pinned_tlmgr=$(find -L "$TEXLIVE_ROOT/bin" -mindepth 2 -maxdepth 2 -type f -name tlmgr -print -quit 2>/dev/null || true)
if [[ -n "$pinned_tlmgr" ]]; then
  export PATH="$(dirname "$pinned_tlmgr"):$PATH"
fi

for command in latexmk pdflatex biber tar; do
  if ! command -v "$command" >/dev/null 2>&1; then
    echo "error: $command is required to build the manuscript" >&2
    exit 1
  fi
done

export SOURCE_DATE_EPOCH=${SOURCE_DATE_EPOCH:-946684800}
export FORCE_SOURCE_DATE=1
export TZ=UTC

build_root=$(mktemp -d)
trap 'rm -rf "$build_root"' EXIT

copy_sources() {
  local target_dir=$1
  mkdir -p "$target_dir"
  tar \
    --exclude='./.venv' \
    --exclude='./main.aux' \
    --exclude='./main.bbl' \
    --exclude='./main.bcf' \
    --exclude='./main.blg' \
    --exclude='./main.fdb_latexmk' \
    --exclude='./main.fls' \
    --exclude='./main.log' \
    --exclude='./main.out' \
    --exclude='./main.pdf' \
    --exclude='./main.run.xml' \
    --exclude='./main.toc' \
    -C "$NOTES_ROOT" -cf - . | tar -C "$target_dir" -xf -
}

build_once() {
  local target_dir=$1
  copy_sources "$target_dir"
  (
    cd "$target_dir"
    latexmk -gg -pdf \
      -interaction=nonstopmode \
      -halt-on-error \
      -file-line-error \
      main.tex >/dev/null
  )
}

build_once "$build_root/first"
build_once "$build_root/second"

first_pdf="$build_root/first/main.pdf"
second_pdf="$build_root/second/main.pdf"
if ! cmp -s "$first_pdf" "$second_pdf"; then
  echo "error: repeated clean LaTeX builds produced different main.pdf files" >&2
  if command -v sha256sum >/dev/null 2>&1; then
    sha256sum "$first_pdf" "$second_pdf" >&2
  else
    shasum -a 256 "$first_pdf" "$second_pdf" >&2
  fi
  exit 1
fi

log="$build_root/second/main.log"
warning_pattern='LaTeX Warning|Package .* Warning|Class .* Warning|Undefined control sequence|Overfull \\hbox|Overfull \\vbox|Underfull \\hbox|Underfull \\vbox'
if grep -E "$warning_pattern" "$log"; then
  echo "error: manuscript build emitted warnings" >&2
  exit 1
fi

cp "$second_pdf" "$NOTES_ROOT/main.pdf"
if command -v sha256sum >/dev/null 2>&1; then
  digest=$(sha256sum "$NOTES_ROOT/main.pdf" | cut -d' ' -f1)
else
  digest=$(shasum -a 256 "$NOTES_ROOT/main.pdf" | cut -d' ' -f1)
fi

if [[ ${SEMPHY_VERIFY_CANONICAL_HASH:-0} == 1 ]]; then
  expected_digest=$(cut -d' ' -f1 "$NOTES_ROOT/canonical-main.sha256")
  if [[ "$digest" != "$expected_digest" ]]; then
    echo "error: canonical manuscript hash changed" >&2
    echo "expected: $expected_digest" >&2
    echo "actual:   $digest" >&2
    exit 1
  fi
fi

printf 'Manuscript verification passed: %s\n' "$digest"
