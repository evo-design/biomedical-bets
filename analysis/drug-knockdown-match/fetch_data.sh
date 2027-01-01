#!/usr/bin/env bash
# Download every public input used by analysis/drug-knockdown-match.
#
# Destinations follow shared/paths.py:
#   PUBLIC = ${BB_PUBLIC:-${BB_DATA:-data}/public}        shared public resources (the PIE arrays, also used by other bets)
#   DL     = ${BB_DATA:-data}/drug-knockdown-match/dl     inputs specific to this bet
# Run from the repository root. Files that already exist and are non-empty are skipped, so local copies of the same
# public files can be placed there first. Small files downloaded here are checked against the SHA-256 recorded below;
# the large PIE arrays are checked by 01_compute.py against the checksums listed in each release's meta.json.
#
#   bash analysis/drug-knockdown-match/fetch_data.sh               # download what is missing (about 17 GB)
#   CHECK_ONLY=1 bash analysis/drug-knockdown-match/fetch_data.sh  # only check that every URL answers
set -euo pipefail

DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/drug-knockdown-match/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0

check_hash() {  # check_hash FILE SHA256
  local got
  got=$(sha256sum "$1" | cut -d' ' -f1)
  if [ "$got" != "$2" ]; then echo "SHA-256 mismatch for $1: $got (expected $2)" >&2; exit 1; fi
}

get() {  # get URL DEST [SHA256]
  local url="$1" dest="$2" sha="${3:-}"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; FAILED=$((FAILED + 1)) ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then
    if [ -n "$sha" ]; then check_hash "$dest" "$sha"; fi
    return 0
  fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  if [ -n "$sha" ]; then check_hash "$dest.part" "$sha"; fi
  mv "$dest.part" "$dest"
}

HFD=https://huggingface.co/datasets

# ------------------------------------------------ PIE releases (Arc Institute), pinned commits of 22 October 2026
# name on Hugging Face | local folder | commit | SHA-256 of meta.json
while read -r repo dir rev metasha; do
  base="$HFD/arcinstitute/$repo/resolve/$rev"
  get "$base/preprocessed/meta.json" "$PUB/data/perturb_pie/$dir/meta.json" "$metasha"
  for f in contexts.yaml ctx_ids.npy pert_ids.npy ctrl_means.npy tested.npy fdr.npy lfc_true.npy; do
    get "$base/preprocessed/$f" "$PUB/data/perturb_pie/$dir/$f"
  done
  get "$base/README.md" "$DL/pie_cards/$repo.README.md"
done <<'LIST'
PIE_tahoe100m tahoe100m 0d5089a2b4f13239383f135ef8e2db2462a00808 acead8883b47379def87165dc246442e4432f6075bb27a62d7eb8f29dd4c8dd3
PIE_replogle_nadig_essential replogle_nadig 5119439699a8a02b0f6ebe593cf0dd373891bd37 188bddb7df9682fa73a6621e2c8e58b7595a5409cf1ad82ed36185425633cb97
PIE_x_atlas_orion x_atlas_orion abfa3da0f3bb98c9df9c90082386ed0c7c9282d3 16b83a176823c2e87b5ccdfb6fd2cc8283e60f860e1797acdc9d01e6aa77398c
PIE_arc_vcc_25 arc_vcc_25 c743ddc38de52cd5e748f740302fa35c270ae015 56a8f21bd13d781adc45064aa4a698b4c3e66918b5bcdb05efd5df9112fe6cf3
LIST

# ------------------------------------------------ Tahoe-100M metadata (Zhang et al. 2026, Cell; CC0)
# tahoebio/Tahoe-100M, revision 349e2a55f5538a3e73b32a06c6bdd8e9e87011e8: plates of each drug-dose sample, annotated
# drug targets, and the organ of each cell line.
HF=$HFD/tahoebio/Tahoe-100M/resolve/349e2a55f5538a3e73b32a06c6bdd8e9e87011e8
get "$HF/metadata/sample_metadata.parquet" "$DL/tahoe/sample_metadata.parquet" \
    33167f0ce28cff8357c503cda67d1c7fea200bff6918ee1de3c4f3549175b9d3
get "$HF/metadata/cell_line_metadata.parquet" "$DL/tahoe/cell_line_metadata.parquet" \
    67641f5bdd3fb077978ff1fec4d0d617490674bcd42850515ae3997194c29d4d
get "$HF/metadata/drug_metadata.parquet" "$DL/tahoe/drug_metadata.parquet" \
    7a04c7a6611e74c92253163b994ff0a47191928ee7511f1c2ca508cee0e79f28

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) did not answer" >&2; exit 1; fi
echo "fetch_data.sh: inputs present"
