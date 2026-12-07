#!/usr/bin/env bash
set -euo pipefail

NOTES_ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
TEXLIVE_ROOT=${TEXLIVE_ROOT:-"$NOTES_ROOT/.texlive/2025"}
TEXLIVE_REPOSITORY=${TEXLIVE_REPOSITORY:-"https://ftp.math.utah.edu/pub/tex/historic/systems/texlive/2025/tlnet-final"}
PACKAGE_FILE="$NOTES_ROOT/texlive-packages.txt"

for command in curl perl tar; do
  if ! command -v "$command" >/dev/null 2>&1; then
    echo "error: $command is required to install TeX Live" >&2
    exit 1
  fi
done

packages=$(grep -Ev '^[[:space:]]*(#|$)' "$PACKAGE_FILE" | tr '\n' ' ')

find_tlmgr() {
  find -L "$TEXLIVE_ROOT/bin" -mindepth 2 -maxdepth 2 -type f -name tlmgr -print -quit 2>/dev/null || true
}

tlmgr_path=$(find_tlmgr)
if [[ -z "$tlmgr_path" ]]; then
  work_dir=$(mktemp -d)
  trap 'rm -rf "$work_dir"' EXIT

  curl --fail --location --retry 3 \
    "$TEXLIVE_REPOSITORY/install-tl-unx.tar.gz" \
    --output "$work_dir/install-tl.tar.gz"
  tar -xzf "$work_dir/install-tl.tar.gz" -C "$work_dir"
  installer=$(find "$work_dir" -mindepth 2 -maxdepth 2 -type f -name install-tl -print -quit)
  if [[ -z "$installer" ]]; then
    echo "error: TeX Live installer was not found in the downloaded archive" >&2
    exit 1
  fi

  cat > "$work_dir/texlive.profile" <<PROFILE
selected_scheme scheme-infraonly
TEXDIR $TEXLIVE_ROOT
TEXMFCONFIG $TEXLIVE_ROOT/texmf-config
TEXMFHOME $TEXLIVE_ROOT/texmf-home
TEXMFLOCAL $TEXLIVE_ROOT/texmf-local
TEXMFSYSCONFIG $TEXLIVE_ROOT/texmf-config
TEXMFSYSVAR $TEXLIVE_ROOT/texmf-var
TEXMFVAR $TEXLIVE_ROOT/texmf-var
option_doc 0
option_src 0
PROFILE

  perl "$installer" \
    --repository "$TEXLIVE_REPOSITORY" \
    --profile "$work_dir/texlive.profile"
  tlmgr_path=$(find_tlmgr)
fi

if [[ -z "$tlmgr_path" ]]; then
  echo "error: the pinned TeX Live installation did not provide tlmgr" >&2
  exit 1
fi

texlive_bin=$(dirname "$tlmgr_path")
"$tlmgr_path" option repository "$TEXLIVE_REPOSITORY"
"$tlmgr_path" option autobackup 0
# Intentional word splitting: the package file is one package name per line.
# shellcheck disable=SC2086
"$tlmgr_path" install $packages
"$tlmgr_path" update --self --all

printf 'Pinned TeX Live 2025 is available at %s\n' "$texlive_bin"
