#!/usr/bin/env bash
# Download every public input used by analysis/porpoise-cancer-scans.
#
# Destination: DL = ${BB_DATA:-data}/porpoise-cancer-scans. Run from the repository root. Files that already exist
# and are non-empty are kept. All inputs are open access.
#
#   bash analysis/porpoise-cancer-scans/fetch_data.sh                # download what is missing (about 270 MB)
#   CHECK_ONLY=1 bash analysis/porpoise-cancer-scans/fetch_data.sh   # only check that every URL answers
#
# Local copies are linked instead of downloaded when they have the expected size:
#   TOGA_CACHE     a mirror of the TOGA human_hg38_reference species folders (<clade>/<folder>/<file>)
#   COMPTON_CACHE  a directory holding the two Compton et al. files under their repository names
#   HGNC_CACHE     a copy of the HGNC complete set (any recent release; used only for gene symbols)
#
# Inputs
#   1. Compton et al. 2025 (Cancer Discovery) species table and phylogeny, from the authors' GitHub repository
#      zacharycompton/cancerAcrossVertebrates, pinned to commit 4819e09 (September 4, 2024):
#        species-cancer-prevalence-data.csv   records, neoplasms, malignancies, sources, mass, and longevity per species
#        min20Fixed516.nwk                    the time-calibrated tree used by the authors' models
#   2. TOGA (Kirilenko et al. 2023, Science), human hg38 reference (Hiller lab download server): overview.table.tsv
#      (assembly names and contig N50) and, for the 162 assemblies listed in toga_assemblies.tsv (every TOGA assembly
#      of a mammal species in the Compton table, plus every whale, dolphin, porpoise, and hippopotamus assembly),
#      the gene-level loss summary (loss_summ_data.tsv.gz) and the orthology classification
#      (orthologsClassification.tsv.gz). Byte sizes are as served on December 27, 2026.
#   3. HGNC complete set (gene symbols for Ensembl gene IDs).
set -euo pipefail

A=analysis/porpoise-cancer-scans
DATA="${BB_DATA:-data}"
DL="$DATA/porpoise-cancer-scans"
CHECK_ONLY="${CHECK_ONLY:-0}"
TOGA_CACHE="${TOGA_CACHE:-}"
COMPTON_CACHE="${COMPTON_CACHE:-}"
FAILED=0
mkdir -p "$DL"

get() {  # get URL DEST [LOCAL_COPY [EXPECTED_BYTES]]
  local url="$1" dest="$2" local_copy="${3:-}" bytes="${4:-}"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; FAILED=$((FAILED + 1)) ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then return 0; fi
  mkdir -p "$(dirname "$dest")"
  if [ -n "$local_copy" ] && [ -s "$local_copy" ]; then
    if [ -z "$bytes" ] || [ "$(stat -L -c %s "$local_copy")" = "$bytes" ]; then
      ln -s "$(readlink -f "$local_copy")" "$dest"
      return 0
    fi
    echo "local copy $local_copy has an unexpected size; downloading instead" >&2
  fi
  echo "get  $url -> $dest"
  curl -fsSL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  if [ -n "$bytes" ] && [ "$(stat -c %s "$dest.part")" != "$bytes" ]; then
    echo "size mismatch for $url (the file may have been updated since December 27, 2026)" >&2; exit 1
  fi
  mv "$dest.part" "$dest"
}

# ---------------------------------------------------------------- 1. Compton et al. 2025
GH=https://raw.githubusercontent.com/zacharycompton/cancerAcrossVertebrates/4819e0933358c5fc7eab483a0c05161ea8c074b7
get "$GH/species-cancer-prevalence-data.csv" "$DL/compton/species-cancer-prevalence-data.csv" \
  "${COMPTON_CACHE:+$COMPTON_CACHE/species-cancer-prevalence-data.csv}" 82595
get "$GH/min20Fixed516.nwk" "$DL/compton/min20Fixed516.nwk" "${COMPTON_CACHE:+$COMPTON_CACHE/min20Fixed516.nwk}" 14805

# ---------------------------------------------------------------- 2. TOGA human hg38 reference
TOGA=https://genome.senckenberg.de/download/TOGA/human_hg38_reference
get "$TOGA/overview.table.tsv" "$DL/toga/overview.table.tsv" "${TOGA_CACHE:+$TOGA_CACHE/../overview.table.tsv}" 137506
n=0
while IFS=$'\t' read -r dir assembly loss_bytes ortho_bytes; do
  [ "$dir" = "dir" ] && continue
  get "$TOGA/$dir/loss_summ_data.tsv.gz" "$DL/toga/$dir/loss_summ_data.tsv.gz" \
    "${TOGA_CACHE:+$TOGA_CACHE/$dir/loss_summ_data.tsv.gz}" "$loss_bytes"
  get "$TOGA/$dir/orthologsClassification.tsv.gz" "$DL/toga/$dir/orthologsClassification.tsv.gz" \
    "${TOGA_CACHE:+$TOGA_CACHE/$dir/orthologsClassification.tsv.gz}" "$ortho_bytes"
  n=$((n + 1))
  if [ "$CHECK_ONLY" = "1" ] && [ "$n" -ge 5 ]; then break; fi   # spot-check five of the 162 folders
done < "$A/toga_assemblies.tsv"
echo "TOGA assemblies: $n"

# ---------------------------------------------------------------- 3. HGNC (gene symbols for the hits)
get "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt" \
  "$DL/ref/hgnc_complete_set.txt" "${HGNC_CACHE:-}"

if [ "$CHECK_ONLY" = "1" ]; then
  [ "$FAILED" -eq 0 ] || { echo "$FAILED URL(s) failed" >&2; exit 1; }
  echo "all URLs answered"
fi
