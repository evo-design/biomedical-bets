#!/usr/bin/env bash
# Download every public input used by analysis/timm21-atp-synthase.
#
# Destinations follow shared/paths.py:
#   PUBLIC = ${BB_PUBLIC:-${BB_DATA:-data}/public}   shared public resources (BioGRID ORCS, DepMap)
#   DL     = ${BB_DATA:-data}/timm21-atp-synthase/dl  inputs specific to this bet
# Run from the repository root. Files that already exist and are non-empty are skipped.
# All inputs are open access; none needs a portal login or a data access agreement.
#
#   bash analysis/timm21-atp-synthase/fetch_data.sh               # download what is missing (about 1.4 GB)
#   CHECK_ONLY=1 bash analysis/timm21-atp-synthase/fetch_data.sh  # only check that every URL answers
set -euo pipefail

DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/timm21-atp-synthase/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0

check() {  # check URL: ask for the first byte only
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

get() {  # get URL DEST [MD5]
  local url="$1" dest="$2" md5="${3:-}"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then
    echo "have $dest"
  else
    mkdir -p "$(dirname "$dest")"
    echo "get  $url -> $dest"
    curl -fL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
    mv "$dest.part" "$dest"
  fi
  if [ -n "$md5" ]; then
    local got
    got=$(md5sum "$dest" | cut -d' ' -f1)
    if [ "$got" != "$md5" ]; then
      echo "md5 mismatch: $dest has $got, the analysis used $md5 (a changed copy?)" >&2; exit 1
    fi
  fi
}

# ---------------------------------------------------------------- BioGRID ORCS release 2.0.19 (human screens)
# Screens used (IDs in the release index):
#   2548                HAP1 wild-type screen (Billmann et al. 2026), single-mutant fitness (log2 fold change)
#   2695, 2698-2918     the 222 HAP1 query-knockout screens of Billmann et al. 2026 (qGI score and FDR)
#   1364, 1367-1372     K562 respiratory-chain inhibitor screens of To et al. 2019 (dZ score, hit call)
#   1203                K562 galactose death screen of Arroyo et al. 2016 (rank, p value)
#   2002                NALM-6 mubritinib screen of Baccelli et al. 2019 (RANKS score, p value)
ORCS_URL="https://downloads.thebiogrid.org/Download/BioGRID-ORCS/Release-Archive/BIOGRID-ORCS-2.0.19/BIOGRID-ORCS-ALL-homo_sapiens-2.0.19.screens.tar.gz"
ORCS_DIR="$PUB/data/biogrid_orcs/screens"
ORCS_FILES="BIOGRID-ORCS-SCREEN_INDEX-2.0.19.index.tab.txt"
for s in 2548 2695 $(seq 2698 2918) 1364 1367 1368 1369 1370 1371 1372 1203 2002; do
  ORCS_FILES="$ORCS_FILES BIOGRID-ORCS-SCREEN_${s}-2.0.19.screen.tab.txt"
done
if [ "$CHECK_ONLY" = "1" ]; then
  check "$ORCS_URL"
else
  missing=0
  for f in $ORCS_FILES; do [ -s "$ORCS_DIR/$f" ] || missing=1; done
  if [ "$missing" = "1" ]; then
    get "$ORCS_URL" "$DL/orcs/BIOGRID-ORCS-ALL-homo_sapiens-2.0.19.screens.tar.gz"   # about 0.9 GB
    mkdir -p "$ORCS_DIR"
    # shellcheck disable=SC2086
    tar -xzf "$DL/orcs/BIOGRID-ORCS-ALL-homo_sapiens-2.0.19.screens.tar.gz" -C "$ORCS_DIR" $ORCS_FILES
  else
    echo "have $ORCS_DIR (all 233 files used here)"
  fi
fi

# ---------------------------------------------------------------- DepMap Public 24Q4 (figshare article 27993248)
FS=https://ndownloader.figshare.com/files
get "$FS/51064667" "$PUB/data/depmap_24q4/CRISPRGeneEffect.csv"   # 0.43 GB, Chronos gene effect
get "$FS/51065297" "$PUB/data/depmap_24q4/Model.csv"

# ---------------------------------------------------------------- Billmann et al. 2026, File S17 (suppression analysis)
# Supplementary data of the paper, mirrored in the authors' public GitHub repository csbio/GIN ("Data Files"),
# pinned to commit 355f523d (July 4, 2025), the last commit that changed File_S17.xlsx.
get "https://raw.githubusercontent.com/csbio/GIN/355f523d663a1d4c3232870fd0a7b7d6be7a9979/Data%20Files/File_S17.xlsx" "$DL/billmann/File_S17.xlsx" e4404de0a2e4975bf22df95e0e8bd45f

# ---------------------------------------------------------------- MitoCarta3.0 (Rath et al. 2021), human inventory
# The protein FASTA carries the Entrez GeneID and symbol of each of the 1,136 MitoCarta3.0 genes.
get "https://sites.broadinstitute.org/files/mitocarta/files/documents/human.mitocarta3.0.fasta_.txt" \
    "$DL/mitocarta/human.mitocarta3.0.fasta.txt" 125ac23ff96b885629aadb9eebeb1882
# MitoPathways3.0 (GMX: one column per pathway, gene symbols), used for complex and pathway labels.
get "https://sites.broadinstitute.org/files/mitocarta/files/documents/human.mitopathways3.0.gmx_.txt" \
    "$DL/mitocarta/human.mitopathways3.0.gmx.txt" e99f1a9919001c8ab2e71d8d2a5ff611

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) did not answer" >&2; exit 1; fi
echo "done"
