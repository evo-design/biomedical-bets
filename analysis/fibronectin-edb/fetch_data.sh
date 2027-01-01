#!/usr/bin/env bash
# Download the public inputs of the fibronectin-edb analysis. Run from the repository root:
#   bash analysis/fibronectin-edb/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/fibronectin-edb/fetch_data.sh    # only check that every URL answers
# Files land under ${BB_DATA:-data}/public/ (shared) and ${BB_DATA:-data}/fibronectin-edb/ (this analysis). Existing
# files are kept, so a second run downloads nothing. Junction read counts come from the Snaptron web API and are fetched
# and cached by 01_fetch_junctions.py. All inputs are open access.
set -euo pipefail
DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
OWN="$DATA/fibronectin-edb"
CHECK_ONLY="${CHECK_ONLY:-0}"
mkdir -p "$PUB/raw" "$OWN/snaptron" "$OWN/gtex_portal"

get() {  # get <url> <destination>
  if [ "$CHECK_ONLY" = "1" ]; then
    code=$(curl -sL --retry 3 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
    case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; exit 1 ;; esac
    return
  fi
  if [ -s "$2" ]; then echo "have $2"; return; fi
  echo "fetch $1"
  curl -fL --retry 5 --retry-delay 10 -o "$2.part" "$1"
  mv "$2.part" "$2"
}

# GENCODE release 44 (GRCh38): MANE Select exons of FN1, to check the three junction coordinates
get https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz \
    "$PUB/raw/gencode_v44_annotation.gtf.gz"

# Snaptron sample tables (recount3 metadata): GTEx v8 (tissue SMTSD, Hardy scale DTHHRDY, ischemic time SMTSISCH,
# pathology notes SMPTHNTS, total junction reads junction_coverage) and TCGA (project, sample type, case, barcode,
# input reads, junction_coverage)
get https://snaptron.cs.jhu.edu/data/gtexv2/samples.tsv "$OWN/snaptron/gtexv2_samples.tsv"
get https://snaptron.cs.jhu.edu/data/tcgav2/samples.tsv "$OWN/snaptron/tcgav2_samples.tsv"
# Snaptron srav3h sample table for all Sequence Read Archive runs (1.1 GB); only the rows of the Human Protein Atlas
# tissue study ERP003613 are used (extracted by 01_fetch_junctions.py)
get https://snaptron.cs.jhu.edu/data/srav3h/samples.tsv "$OWN/snaptron/srav3h_samples.tsv"

# GTEx portal v8 junction read counts from the consortium's own STAR 2-pass alignment (4.2 GB; independent of recount3)
get https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_STARv2.5.3a_junctions.gct.gz \
    "$OWN/gtex_portal/GTEx_Analysis_2017-06-05_v8_STARv2.5.3a_junctions.gct.gz"

echo "done"
