#!/usr/bin/env bash
set -euo pipefail
ROOT=$(pwd)
DEST="${1:-$ROOT/.r-vendor}"
mkdir -p "$DEST"
DEST=$(realpath "$DEST")
TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT
cd "$TMP"
mapfile -t PACKAGES < "$ROOT/workflow/debian-r-packages.lock.txt"
apt-get download "${PACKAGES[@]}"
for f in ./*.deb; do dpkg -x "$f" "$DEST"; done
printf 'Use: export R_LIBS=%q\n' "$DEST/usr/lib/R/site-library"
