#!/usr/bin/env bash
# Fetch the four Gate A input files from the Bedard et al. (Landry lab) deposit.
# Usage:  bash download_inputs.sh  [target_dir]
set -euo pipefail

TARGET="${1:-$(cd "$(dirname "$0")/.." && pwd)/inputs}"
REPO="https://codeload.github.com/Landrylab/Bedard_et_al_2023/zip/refs/heads/main"
TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT

mkdir -p "$TARGET"
echo "Downloading the repository (about 270 MB)..."
curl -L --fail -o "$TMP/repo.zip" "$REPO"

echo "Unpacking the four files we need..."
ROOT="Bedard_et_al_2024-main"
unzip -j -o -q "$TMP/repo.zip" \
  "$ROOT/FoldX and GEMME/CaErg11_GEMME.txt" \
  "$ROOT/FoldX and GEMME/foldx_CaERG11.csv" \
  "$ROOT/FoldX and GEMME/select_coef_all_conditions_CB_2023-12-07.csv" \
  "$ROOT/Erg11 structure analysis/summary_structure_dist_substrate3.xlsx" \
  -d "$TARGET"

ls -la "$TARGET"
echo "Done. Now run:  python $(cd "$(dirname "$0")" && pwd)/gate_a.py"
