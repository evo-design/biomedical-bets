#!/usr/bin/env bash
# Download every public input used by analysis/mhc-cancer-outliers.
#
# Destination: DL = ${BB_DATA:-data}/mhc-cancer-outliers. Run from the repository root. Files that already exist
# and are non-empty are kept. All inputs are open access.
#
#   bash analysis/mhc-cancer-outliers/fetch_data.sh                # download what is missing (about 230 MB)
#   CHECK_ONLY=1 bash analysis/mhc-cancer-outliers/fetch_data.sh   # only check that every URL answers
#
# Local copies are linked instead of downloaded when they have the expected size:
#   TOGA_CACHE    a mirror of the TOGA human_hg38_reference species folders (<clade>/<folder>/<file>)
#   VINCZE_CACHE  a directory holding the three files of the authors' repository under their names
#   NMR_CACHE     a directory holding the naked mole-rat RefSeq GFF under its NCBI name
#
# Inputs
#   1. Vincze et al. 2025 (Nature Communications) Source Data, tree, and R code, from the authors' GitHub repository
#      OrsolyaVincze/VinczeEtalNatComm_MHC-cancer, pinned to commit 2c8a5c5 (September 4, 2025):
#        SourceData_FINAL.csv   cancer mortality (CMR, ICM), records (RDI), mass, life expectancy, TOGA assembly name,
#                               and MHC class I gene family size per species
#        phylogeny.tre          the consensus tree used by the authors' models (NEXUS)
#        NatCommFINAL_code.R    the authors' models (read for the model specification only)
#   2. TOGA (Kirilenko et al. 2023, Science), human hg38 reference: loss_summ_data.tsv.gz and
#      orthologsClassification.tsv.gz of the 126 assemblies named in the Source Data (toga_assemblies.tsv; byte sizes
#      as served on December 27, 2026) and overview.table.tsv (contig N50).
#   3. NCBI RefSeq annotation (GFF) of the 2025 long-read naked mole-rat assembly GCF_053883595.1.
set -euo pipefail

A=analysis/mhc-cancer-outliers
DATA="${BB_DATA:-data}"
DL="$DATA/mhc-cancer-outliers"
CHECK_ONLY="${CHECK_ONLY:-0}"
TOGA_CACHE="${TOGA_CACHE:-}"
VINCZE_CACHE="${VINCZE_CACHE:-}"
NMR_CACHE="${NMR_CACHE:-}"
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

# ---------------------------------------------------------------- 1. Vincze et al. 2025
GH=https://raw.githubusercontent.com/OrsolyaVincze/VinczeEtalNatComm_MHC-cancer/2c8a5c5b5fda6fb34c86b0e5a2b6a58dcc85cc3e
for fb in SourceData_FINAL.csv:25672 phylogeny.tre:26139 NatCommFINAL_code.R:10430; do
  f="${fb%%:*}"; b="${fb##*:}"
  get "$GH/$f" "$DL/vincze/$f" "${VINCZE_CACHE:+$VINCZE_CACHE/$f}" "$b"
done

# ---------------------------------------------------------------- 2. TOGA human hg38 reference
TOGA=https://genome.senckenberg.de/download/TOGA/human_hg38_reference
get "$TOGA/overview.table.tsv" "$DL/toga/overview.table.tsv" "${TOGA_CACHE:+$TOGA_CACHE/../overview.table.tsv}" 137506
n=0
while IFS=$'\t' read -r species field dir assembly loss_bytes ortho_bytes; do
  [ "$species" = "species" ] && continue
  get "$TOGA/$dir/loss_summ_data.tsv.gz" "$DL/toga/$dir/loss_summ_data.tsv.gz" \
    "${TOGA_CACHE:+$TOGA_CACHE/$dir/loss_summ_data.tsv.gz}" "$loss_bytes"
  get "$TOGA/$dir/orthologsClassification.tsv.gz" "$DL/toga/$dir/orthologsClassification.tsv.gz" \
    "${TOGA_CACHE:+$TOGA_CACHE/$dir/orthologsClassification.tsv.gz}" "$ortho_bytes"
  n=$((n + 1))
  if [ "$CHECK_ONLY" = "1" ] && [ "$n" -ge 5 ]; then break; fi   # spot-check five of the 126 folders
done < "$A/toga_assemblies.tsv"
echo "TOGA assemblies: $n"

# ---------------------------------------------------------------- 3. naked mole-rat RefSeq annotation (2025)
NMR=GCF_053883595.1_H.glaber_assembly_v1.0
get "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/053/883/595/$NMR/${NMR}_genomic.gff.gz" \
  "$DL/nmr/${NMR}_genomic.gff.gz" "${NMR_CACHE:+$NMR_CACHE/${NMR}_genomic.gff.gz}" 28162021

if [ "$CHECK_ONLY" = "1" ]; then
  [ "$FAILED" -eq 0 ] || { echo "$FAILED URL(s) failed" >&2; exit 1; }
  echo "all URLs answered"
fi
