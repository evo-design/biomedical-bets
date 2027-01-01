#!/usr/bin/env bash
# Download every public input used by analysis/tmem60-tmem203.
#
# Destinations follow shared/paths.py:
#   PUBLIC = ${BB_PUBLIC:-${BB_DATA:-data}/public}   shared public resources (DepMap 24Q4 core files, HGNC)
#   DL     = ${BB_DATA:-data}/tmem60-tmem203/dl      inputs specific to this bet
# Run from the repository root. Files that already exist and are non-empty are skipped, so local copies of the same
# public files can be placed there first to avoid downloading them again. All inputs are open access; none needs a
# portal login or a data access agreement.
#
#   bash analysis/tmem60-tmem203/fetch_data.sh               # download what is missing (about 1.5 GB in total)
#   CHECK_ONLY=1 bash analysis/tmem60-tmem203/fetch_data.sh  # only check that every URL answers (1-byte request)
set -euo pipefail

DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/tmem60-tmem203/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0

check() {  # check URL: ask for the first byte only
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

get() {  # get URL DEST [MD5 [fail|note]]: a checksum mismatch stops the run unless the fourth argument is "note"
  local url="$1" dest="$2" md5="${3:-}" on_mismatch="${4:-fail}"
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
      if [ "$on_mismatch" = "note" ]; then
        echo "NOTE $dest has md5 $got; the analysis used $md5 (a newer copy of a file that is updated in place)" >&2
      else
        echo "ERROR $dest has md5 $got; the analysis used $md5" >&2
        exit 1
      fi
    fi
  fi
}

# ---------------------------------------------------------------- DepMap Public 24Q4 (figshare article 27993248)
# md5 values of figshare files are those published by figshare; the other md5 values below are those of the copies the
# analysis used (checked December 28, 2026).
FS=https://ndownloader.figshare.com/files
get "$FS/51064667" "$PUB/data/depmap_24q4/CRISPRGeneEffect.csv" 6edf7ade09b9b34199210b559d4745d3   # 0.43 GB, integrated Chronos
get "$FS/51065297" "$PUB/data/depmap_24q4/Model.csv" 675210d17675f3517b0ce39a3c274f16
get "$FS/51065804" "$DL/depmap_24q4/ScreenGeneEffect.csv" 35d57d08147456fdb3a3e46359aff179           # 0.51 GB, Chronos per screen
get "$FS/51065159" "$DL/depmap_24q4/CRISPRScreenMap.csv" dda4409d030d486e8a66915990731a62            # screen -> model

# ---------------------------------------------------------------- Sanger Project Score (Behan et al. 2019)
# Essentiality matrices; step 01 reads EssentialityMatrices/01_corrected_logFCs.tsv directly from the zip.
get "https://cog.sanger.ac.uk/cmp/download/essentiality_matrices.zip" "$DL/projectscore/essentiality_matrices.zip" \
    ed53315f884503cfcc191fc20d02649b                                                                   # 0.24 GB

# ---------------------------------------------------------------- DEMETER2 combined RNAi (McFarland et al. 2018)
# figshare article 6025238 (DEMETER2 data, v6): combined Achilles, DRIVE and Marcotte gene dependency scores.
get "$FS/13515395" "$DL/demeter2/D2_combined_gene_dep_scores.csv" e82566a48993753c20ea5f480f1867ec     # 0.16 GB

# ---------------------------------------------------------------- Tumour organoid CRISPR screens (Nature 2026)
# Supplementary information zip of the organoid biobank paper (PMC13581617, open access); step 01 reads
# supplementary_table_6_revision.csv (gene-level log fold changes per organoid) from the zip.
get "https://pmc-oa-opendata.s3.amazonaws.com/PMC13581617.1/41586_2026_10830_MOESM3_ESM.zip" \
    "$DL/organoids/41586_2026_10830_MOESM3_ESM.zip" a7a69edc5b7dcdfe83b12d68e3d310a3                   # 0.13 GB

# ---------------------------------------------------------------- Human reference interactome (Luck et al. 2020)
get "http://interactome-atlas.org/data/HuRI.tsv" "$DL/huri/HuRI.tsv" faa7b1cd2138f75904d74a0863df0296  # 1.7 MB, Ensembl gene pairs

# ---------------------------------------------------------------- HGNC complete set (Ensembl gene ID -> symbol)
# HGNC updates this file in place and keeps only monthly archives; the copy used was downloaded December 22, 2026
# (latest date_modified 2026-12-18), which matches no archived release, so a different md5 only prints a note.
get "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt" \
    "$PUB/data/hgnc/hgnc_complete_set.tsv" c4e32e3ba2c6a3b8f82c681d1c4a7247 note

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) did not answer" >&2; exit 1; fi
echo "done"
