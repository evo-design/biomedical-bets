#!/usr/bin/env bash
# Download every public input used by analysis/itga3-tead-marker.
#
# Destinations follow shared/paths.py:
#   PUBLIC = ${BB_PUBLIC:-${BB_DATA:-data}/public}   shared public resources (DepMap 24Q4 core files)
#   DL     = ${BB_DATA:-data}/itga3-tead-marker/dl   inputs specific to this bet
# Run from the repository root. Files that already exist and are non-empty are skipped, so local copies of the same
# public files (or links to them) can be placed there first to avoid downloading them again. Small files with a fixed
# content are checked against the SHA-256 recorded below when downloaded; the large TCGA files against the MD5 that GDC
# publishes. All inputs are open access; none needs a login or a data access agreement.
#
#   bash analysis/itga3-tead-marker/fetch_data.sh               # download what is missing (about 4.5 GB in total)
#   CHECK_ONLY=1 bash analysis/itga3-tead-marker/fetch_data.sh  # only check that every URL answers (1-byte request)
#   VERIFY=1 bash analysis/itga3-tead-marker/fetch_data.sh      # also re-check the checksums of files already present
set -euo pipefail

DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/itga3-tead-marker/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
VERIFY="${VERIFY:-0}"
FAILED=0

check_sum() {  # check_sum FILE ALGO SUM
  [ "$2" = "-" ] && return 0
  local got
  got=$("${2}sum" "$1" | cut -d' ' -f1)
  if [ "$got" != "$3" ]; then echo "$2 mismatch for $1: $got (expected $3)" >&2; exit 1; fi
}

get() {  # get URL DEST [ALGO SUM]
  local url="$1" dest="$2" algo="${3:--}" sum="${4:-}"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; FAILED=$((FAILED + 1)) ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then
    echo "have $dest"
    if [ "$VERIFY" = "1" ]; then check_sum "$dest" "$algo" "$sum"; fi
    return 0
  fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  check_sum "$dest.part" "$algo" "$sum"
  mv -f "$dest.part" "$dest"
}

# ---------------------------------------------------------------- DepMap Public 24Q4 (figshare article 27993248)
FS=https://ndownloader.figshare.com/files
get "$FS/51064667" "$PUB/data/depmap_24q4/CRISPRGeneEffect.csv"                              # 0.43 GB, Chronos
get "$FS/51065297" "$PUB/data/depmap_24q4/Model.csv"
get "$FS/51065489" "$PUB/data/depmap_24q4/OmicsExpressionProteinCodingGenesTPMLogp1.csv"     # 0.51 GB

# ---------------------------------------------------------------- DepMap Public 26Q1 Chronos (figshare article 31660582)
# Used only to look at lines screened after 24Q4.
get "$FS/67214582" "$DL/depmap_26q1/CRISPRGeneEffect_26Q1.csv"                                # 0.41 GB

# ---------------------------------------------------------------- DEMETER2 combined RNAi (McFarland et al. 2018)
# figshare article 6025238 (DEMETER2 data, v6): combined Achilles, DRIVE and Marcotte gene dependency scores.
get "$FS/13515395" "$DL/demeter2/D2_combined_gene_dep_scores.csv"                               # 0.16 GB

# ---------------------------------------------------------------- Chapeau et al. 2024, Nature Cancer: Source Data
# Supplementary file 2 (source data for Fig. 1 and Extended Data Fig. 1-2), PMC open-access copy (PMC11286534).
# Sheet "Fig 1i": IAG933 GI50 and Amax in 283 cancer cell lines with the four-gene TEAD signature.
get "https://pmc-oa-opendata.s3.amazonaws.com/PMC11286534.1/43018_2024_754_MOESM2_ESM.xlsx" \
    "$DL/chapeau/43018_2024_754_MOESM2_ESM.xlsx" \
    sha256 e0a83377106da5063b60ad624e2d88625eaf382d5f2f7e908e9db797d9d187a3

# ---------------------------------------------------------------- Kanai et al. 2024, Cancers: supplementary archive
# PMC open-access copy (PMC10930532) of the MDPI supplementary zip; Table S1 holds the YAP/TAZ signature genes.
get "https://pmc-oa-opendata.s3.amazonaws.com/PMC10930532.1/cancers-16-00852-s001.zip" \
    "$DL/kanai/cancers-16-00852-s001.zip" \
    sha256 df879b43e25f1aaac0851f474bb367a3527222e3d78237c57246b939e35df1fd

# ---------------------------------------------------------------- MSigDB C6: CORDENONSI_YAP_CONSERVED_SIGNATURE (M2871)
get "https://www.gsea-msigdb.org/gsea/msigdb/human/download_geneset.jsp?geneSetName=CORDENONSI_YAP_CONSERVED_SIGNATURE&fileType=json" \
    "$DL/msigdb/CORDENONSI_YAP_CONSERVED_SIGNATURE.json" \
    sha256 9aee9a12cfefea936ff5376f211e94748375156b8412a763b11946c131e8b6a6

# ---------------------------------------------------------------- Sanger tumour organoid biobank (Herranz-Ors et al. 2026)
# Nature supplementary archive, PMC open-access copy (PMC13581617): tables 2 (availability and DepMap overlap),
# 3 (RNA-seq TPM) and 6 (CRISPR log fold changes) are used.
get "https://pmc-oa-opendata.s3.amazonaws.com/PMC13581617.1/41586_2026_10830_MOESM3_ESM.zip" \
    "$DL/organoids/41586_2026_10830_MOESM3_ESM.zip" \
    sha256 7e83b7551c9c272de0bc0455ea9a0e7803a8043d15d9cfedf5a1c3e609a2a6e2   # 127 MB

# ---------------------------------------------------------------- TCGA PanCanAtlas publication files (GDC, open access)
GDC=https://api.gdc.cancer.gov/data
get "$GDC/3586c0da-64d0-4b74-a449-5ff4d9136611" "$DL/tcga/EBPlusPlusAdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.tsv" \
    md5 02e72c33071307ff6570621480d3c90b   # batch-corrected RNA-seq (RSEM), genes x aliquots, 1.9 GB
get "$GDC/4f277128-f793-4354-a13d-30cc7fe9f6b5" "$DL/tcga/TCGA_mastercalls.abs_tables_JSedit.fixed.txt" \
    md5 8ea2ca92c8ae58350538999dfa1174da   # ABSOLUTE purity and ploidy
get "$GDC/1a7d7be8-675d-4e60-a105-19d4121bdebf" "$DL/tcga/merged_sample_quality_annotations.tsv" \
    md5 05ddd2270fb1fb24fbdc2fe9bf7384e5   # cancer type of each aliquot

if [ "$CHECK_ONLY" = "1" ] && [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) did not answer" >&2; exit 1; fi
echo "fetch_data.sh: done"
