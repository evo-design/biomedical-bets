#!/usr/bin/env bash
# Download every public input used by analysis/adh1a-gluconate (run from the repository root).
#
# Destinations follow shared/paths.py:
#   DL     = ${BB_DATA:-data}/adh1a-gluconate/dl     inputs specific to this bet
#   PUBLIC = ${BB_PUBLIC:-${BB_DATA:-data}/public}    shared resources (GENCODE v44, hg38, Human Protein Atlas)
# Files that already exist and are non-empty are kept, so a second run downloads nothing. A file or Open Targets
# dataset directory may be a symbolic link to an existing complete copy of the same release; links are only read.
# The analysis used copies downloaded on December 24-29, 2026. All inputs are open access.
#
#   bash analysis/adh1a-gluconate/fetch_data.sh                 # download what is missing
#   CHECK_ONLY=1 bash analysis/adh1a-gluconate/fetch_data.sh    # only check that every source answers
#
# Inputs
#   NHGRI-EBI GWAS Catalog, release of 2026-12-08: study table and curated associations.
#   GWAS Catalog harmonised summary statistics: for each study chosen by 01_select.py (results/studies.tsv), the rows
#     in chr4:99,280,100-99,280,300 and chr4:99,318,150-99,318,175 (GRCh38), and for CLSA plasma gluconate
#     (GCST90200373) and GCKD urine gluconate (GCST90265178) the region chr4:99,030,138-99,530,138, read by remote
#     tabix (00_fetch_rows.py; needs pysam). Plain HTTP: HTTPS to ftp.ebi.ac.uk is refused from some networks.
#   METSIM metabolite PheWeb (Yin et al. 2022; GRCh38): every metabolite for three variants.
#   Open Targets Platform 26.12 parquet outputs: study, credible_set, credible_set_variant.
#   UniProt P07327 (ADH1A) entry, Ensembl REST mouse orthologs of ADH1A, ADH1B, and ADH1C (release 116).
#   GENCODE v44 annotation, hg38 reference, and the Human Protein Atlas consensus tissue RNA table.
set -euo pipefail

DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/adh1a-gluconate/dl"
PY="${BB_PYTHON:-python3}"
A=analysis/adh1a-gluconate
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0
GC=http://ftp.ebi.ac.uk/pub/databases/gwas/releases/2026/12/08
OTURL="http://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output"
PHEWEB="https://pheweb.org/metsim-metab/api/variant"
ENS=https://rest.ensembl.org

check() {  # a 1-byte range request must answer 200 or 206
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --retry 8 --retry-delay 15 --retry-all-errors -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# ---------------------------------------------------------------- GWAS Catalog tables
get "$GC/gwas-catalog-download-studies-v1.0.3.1.tsv"            "$DL/gwascat_20261208/gwas-catalog-download-studies-v1.0.3.1.tsv"
get "$GC/gwas-catalog-associations_ontology-annotated-full.zip" "$DL/gwascat_20261208/gwas-catalog-associations_ontology-annotated-full.zip"

# ---------------------------------------------------------------- METSIM PheWeb variant pages
for v in 4-99280228-C-A 4-99280138-A-G 4-99318162-T-C; do
  get "$PHEWEB/$v" "$DL/metsim/api_$v.json"
done

# ---------------------------------------------------------------- UniProt and Ensembl
get "https://rest.uniprot.org/uniprotkb/P07327.json" "$DL/uniprot/uniprot_P07327.json"
for g in ADH1A ADH1B ADH1C; do
  get "$ENS/homology/symbol/human/$g?target_species=mus_musculus;type=orthologues;sequence=none;content-type=application/json" \
      "$DL/ensembl/homology_${g}_mouse.json"
done
get "$ENS/info/data?content-type=application/json" "$DL/ensembl/rest_data_release.json"

# ---------------------------------------------------------------- shared annotation
get "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz" \
    "$PUB/raw/gencode_v44_annotation.gtf.gz"
get "https://www.proteinatlas.org/download/tsv/rna_tissue_consensus.tsv.zip" "$PUB/data/hpa/rna_tissue_consensus.tsv.zip"
if [ "$CHECK_ONLY" = "1" ]; then
  check "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz"
elif [ ! -s "$PUB/hg38/hg38.fa" ]; then
  get "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz" "$PUB/hg38/hg38.fa.gz"
  gzip -dc "$PUB/hg38/hg38.fa.gz" > "$PUB/hg38/hg38.fa.part" && mv "$PUB/hg38/hg38.fa.part" "$PUB/hg38/hg38.fa"
else
  echo "have $PUB/hg38/hg38.fa"
fi

# ---------------------------------------------------------------- Open Targets Platform 26.12 (bulk parquet)
# Release 26.12 is fixed: study has 2 parquet files, credible_set 1, credible_set_variant 20.
for spec in study:2 credible_set:1 credible_set_variant:20; do
  ds="${spec%%:*}"; n="${spec##*:}"
  if [ "$CHECK_ONLY" = "1" ]; then check "$OTURL/$ds/"; continue; fi
  mkdir -p "$DL/opentargets_26.12/$ds"
  have=$(find -L "$DL/opentargets_26.12/$ds" -maxdepth 1 -name '*.parquet' -size +0 | wc -l)
  if [ "$have" -lt "$n" ]; then
    listing=$(curl -fsSL --retry 5 --retry-delay 20 --max-time 300 "$OTURL/$ds/")
    files=$(printf '%s\n' "$listing" | grep -o 'href="[^"/?]*\.parquet"' | sed 's/^href="//; s/"$//' | sort -u)
    [ -n "$files" ] || { echo "ERROR: no parquet files listed at $OTURL/$ds/" >&2; exit 1; }
    for f in $files; do get "$OTURL/$ds/$f" "$DL/opentargets_26.12/$ds/$f"; done
    have=$(find -L "$DL/opentargets_26.12/$ds" -maxdepth 1 -name '*.parquet' -size +0 | wc -l)
  fi
  echo "have $DL/opentargets_26.12/$ds ($have of $n parquet files)"
  [ "$have" -ge "$n" ] || { echo "ERROR: $ds incomplete" >&2; exit 1; }
done

# ---------------------------------------------------------------- GWAS Catalog summary-statistic rows (remote tabix)
if [ "$CHECK_ONLY" = "1" ]; then
  check "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90200001-GCST90201000/GCST90200373/harmonised/GCST90200373.h.tsv.gz"
  [ "$FAILED" = 0 ] || { echo "$FAILED source(s) did not answer" >&2; exit 1; }
  echo "all sources answer"
  exit 0
fi
"$PY" -I $A/01_select.py
"$PY" -I $A/00_fetch_rows.py
