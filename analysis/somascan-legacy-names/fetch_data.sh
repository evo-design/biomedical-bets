#!/usr/bin/env bash
# Download every public input used by analysis/somascan-legacy-names.
#
# Destinations follow shared/paths.py:
#   DL     = ${BB_DATA:-data}/somascan-legacy-names/dl          inputs specific to this bet
#   PUBLIC = ${BB_PUBLIC:-${BB_DATA:-data}/public}              shared resources (GENCODE v44 GTF)
# Run from the repository root. Files that already exist and are non-empty are skipped, so a second run uses the
# cached copies (the analysis used the copies downloaded on 2026-12-24).
#
#   bash analysis/somascan-legacy-names/fetch_data.sh                 # download what is missing (about 0.2 GB)
#   CHECK_ONLY=1 bash analysis/somascan-legacy-names/fetch_data.sh    # only check that every URL answers
#
# Papers and supplementary files come from the PMC Open Access subset as mirrored in the public AWS bucket
# pmc-oa-opendata (https://pmc-oa-opendata.s3.amazonaws.com/<PMCID>.<version>/<file>), the same files PMC serves on
# each article page. All inputs are open access; none needs a login or a data access agreement.
#
# Version check (were any of these records corrected?): for each paper we also save the bucket listing of every
# version of the article (<PMCID>.1, <PMCID>.2, ...) and the Crossref record of its DOI, whose "updated-by" field lists
# published corrections. These two kinds of file change over time; the analysis reads the copies saved on 2026-12-24.
set -euo pipefail

DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/somascan-legacy-names/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0
S3="https://pmc-oa-opendata.s3.amazonaws.com"

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; FAILED=$((FAILED + 1)) ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --retry 5 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# ------------------------------------------------------------------ the 2026 nomination study and its annotation sources
# Wang et al. 2026, Nature Communications 17:7856 (PMC13443626): Supplementary Data workbook (Data 36-39) and full text.
# Publisher copy: https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-74781-8/MediaObjects/41467_2026_74781_MOESM3_ESM.xlsx
get "$S3/PMC13443626.1/41467_2026_74781_MOESM3_ESM.xlsx" "$DL/wang2026/41467_2026_74781_MOESM3_ESM.xlsx"
get "$S3/PMC13443626.1/PMC13443626.1.xml" "$DL/wang2026/PMC13443626.1.xml"
# Eldjarn et al. 2023, Nature (PMC10567571): Supplementary Tables (ST2 SomaScan assays, ST19 Iceland SomaScan pQTLs,
# ST21 UK Biobank Olink pQTLs). Publisher copy: https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-023-06563-x/MediaObjects/41586_2023_6563_MOESM3_ESM.xlsx
get "$S3/PMC10567571.1/41586_2023_6563_MOESM3_ESM.xlsx" "$DL/eldjarn2023/41586_2023_6563_MOESM3_ESM.xlsx"
# SomaLogic menus (SomaScan v4.0, v4.1, v5.0) as distributed in the Bioconductor annotation package SomaScan.db 0.99.10
get "https://bioconductor.org/packages/release/data/annotation/src/contrib/SomaScan.db_0.99.10.tar.gz" \
    "$DL/somascandb/SomaScan.db_0.99.10.tar.gz"
# HGNC complete set (approved, previous and alias symbols; Entrez IDs)
get "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt" "$DL/hgnc/hgnc_complete_set.txt"
# GENCODE v44 basic annotation (GRCh38 gene coordinates for transcription start sites)
get "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz" \
    "$PUB/raw/gencode_v44_annotation.gtf.gz"

# ------------------------------------------------------------------ later papers that print names for these reagents
# Gudjonsson et al. 2022 Nat Commun (AGES-Reykjavik serum-protein GWAS), all Supplementary Data workbooks
for i in 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18; do
  get "$S3/PMC8789779.1/41467_2021_27850_MOESM${i}_ESM.xlsx" "$DL/papers/PMC8789779/41467_2021_27850_MOESM${i}_ESM.xlsx"
done
get "$S3/PMC8789779.1/PMC8789779.1.xml" "$DL/papers/PMC8789779/PMC8789779.1.xml"
# Considine et al. 2021 Gynecol Oncol (author manuscript; tables in the XML)
get "$S3/PMC7855757.1/PMC7855757.1.xml" "$DL/papers/PMC7855757/PMC7855757.1.xml"
# Kaiser et al. 2023 NPJ Parkinson's Dis (tables in the XML)
get "$S3/PMC9922273.1/PMC9922273.1.xml" "$DL/papers/PMC9922273/PMC9922273.1.xml"
# Axelsson et al. 2024 Respir Res: full text and Additional file 6 (Table S2)
get "$S3/PMC10797790.1/PMC10797790.1.xml" "$DL/papers/PMC10797790/PMC10797790.1.xml"
get "$S3/PMC10797790.1/12931_2023_2587_MOESM6_ESM.docx" "$DL/papers/PMC10797790/12931_2023_2587_MOESM6_ESM.docx"
# Wen et al. 2025 J Cachexia Sarcopenia Muscle: full text and Supplementary Tables (S4 instruments, S28 tiers)
get "$S3/PMC11825984.1/PMC11825984.1.xml" "$DL/papers/PMC11825984/PMC11825984.1.xml"
get "$S3/PMC11825984.1/JCSM-16-e13720-s002.xlsx" "$DL/papers/PMC11825984/JCSM-16-e13720-s002.xlsx"
# Wei et al. 2025 Front Neurol and its correction
get "$S3/PMC12545141.1/PMC12545141.1.xml" "$DL/papers/PMC12545141/PMC12545141.1.xml"
get "$S3/PMC12646169.1/PMC12646169.1.xml" "$DL/papers/PMC12646169/PMC12646169.1.xml"
# Qian et al. 2024 J Prev Alzheimers Dis
get "$S3/PMC11573867.1/PMC11573867.1.xml" "$DL/papers/PMC11573867/PMC11573867.1.xml"
get "$S3/PMC11573867.1/42414_2024_355_MOESM1_ESM.docx" "$DL/papers/PMC11573867/42414_2024_355_MOESM1_ESM.docx"
# Ikelaar et al. 2025 Nat Commun (Duchenne): uses the current name for 6373-54
get "$S3/PMC12518512.1/PMC12518512.1.xml" "$DL/papers/PMC12518512/PMC12518512.1.xml"

# ------------------------------------------------------------------ have any of these records been corrected?
# PMCID:DOI pairs; the bucket listing shows every deposited version, Crossref "updated-by" lists corrections.
for pair in PMC13443626:10.1038/s41467-026-74781-8 PMC10567571:10.1038/s41586-023-06563-x \
            PMC8789779:10.1038/s41467-021-27850-z PMC7855757:10.1016/j.ygyno.2020.11.016 \
            PMC9922273:10.1038/s41531-023-00461-9 PMC10797790:10.1186/s12931-023-02587-z \
            PMC11825984:10.1002/jcsm.13720 PMC12545141:10.3389/fneur.2025.1575941 \
            PMC11573867:10.14283/jpad.2024.107 PMC12518512:10.1038/s41467-025-64146-y; do
  pmc="${pair%%:*}"; doi="${pair#*:}"
  get "$S3/?list-type=2&prefix=${pmc}." "$DL/versions/${pmc}_s3_listing.xml"
  get "https://api.crossref.org/works/${doi}" "$DL/versions/${pmc}_crossref.json"
done

# ------------------------------------------------------------------ ClinicalTrials.gov records cited for development status
for nct in NCT06636435 NCT06041516 NCT01473264 NCT01941745; do
  get "https://clinicaltrials.gov/api/v2/studies/${nct}?format=json" "$DL/ctgov/${nct}.json"
done
# Intervention-field searches for the proteins without a known agent (saved 2026-12-24)
for q in SEMG2 semenogelin MFAP2 microfibrillar-associated%20protein%202; do
  get "https://clinicaltrials.gov/api/v2/studies?query.intr=${q}&pageSize=100&fields=NCTId,BriefTitle,Phase,InterventionName" \
      "$DL/ctgov/query_intr_${q//%20/_}.json"
done

# ------------------------------------------------------------------ GRCh38 positions of the instruments printed in the later papers
for rs in rs6682671 rs12881760 rs1106476 rs73050865; do
  get "https://rest.ensembl.org/variation/human/${rs}?content-type=application/json" "$DL/ensembl/${rs}.json"
done

# ------------------------------------------------------------------ GWAS Catalog study records (REST API v2)
# AGES-Reykjavik serum-protein summary statistics for the three reagents (accessions from Gudjonsson et al. 2022,
# Supplementary Data 16) and, for comparison, the Fenland SomaScan studies of the measured proteins.
for gcst in GCST90086346 GCST90089376 GCST90090599 GCST90248914 GCST90248458 GCST90249549; do
  get "https://www.ebi.ac.uk/gwas/rest/api/v2/studies/${gcst}" "$DL/gwascat/${gcst}.json"
done

if [ "$CHECK_ONLY" = "1" ]; then
  echo "$FAILED URL(s) failed"
  [ "$FAILED" -eq 0 ]
  exit 0
fi

# Unpack the SomaScan.db package (its SQLite database holds the menus) into its own directory
if [ ! -s "$DL/somascandb/SomaScan.db/inst/extdata/SomaScan.sqlite" ]; then
  tar -xzf "$DL/somascandb/SomaScan.db_0.99.10.tar.gz" -C "$DL/somascandb"
fi
echo "fetch done"
