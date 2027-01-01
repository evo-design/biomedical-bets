#!/usr/bin/env bash
# Download the public inputs of analysis/sema6a-neo-exon. Run from the repository root:
#   bash analysis/sema6a-neo-exon/fetch_data.sh               # download what is missing
#   CHECK_ONLY=1 bash analysis/sema6a-neo-exon/fetch_data.sh  # only check that each URL answers
# Destinations follow shared/paths.py: PUBLIC = ${BB_PUBLIC:-${BB_DATA:-data}/public} (shared GENCODE, hg38 and GTEx
# medians) and OWN = ${BB_DATA:-data}/sema6a-neo-exon (Snaptron sample tables, annotation and the SNAF script). Existing
# non-empty files are kept. If another analysis in this repository has already downloaded the same Snaptron sample
# table, it is hard-linked instead of downloaded again (same file, same URL).
# Junction and gene counts are fetched afterwards by 01_fetch_snaptron.py from the Snaptron web API
# (https://snaptron.cs.jhu.edu/; compilations gtexv2 = GTEx v8, tcgav2 = TCGA, srav3h = SRA human; all recount3).
set -euo pipefail
DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
OWN="$DATA/sema6a-neo-exon"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0
mkdir -p "$PUB/raw" "$PUB/hg38" "$OWN/snaptron/junctions" "$OWN/snaptron/genes" "$OWN/annot" "$OWN/snaf" "$OWN/gtex" "$DATA/logs"

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; FAILED=$((FAILED + 1)) ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  echo "get  $url -> $dest"
  curl -fL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# GENCODE release 44 (GRCh38): SEMA6A MANE Select exons, and a check that no GENCODE transcript contains the cassette
get https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz \
    "$PUB/raw/gencode_v44_annotation.gtf.gz"
# hg38 reference (UCSC): splice-site motifs and translation of the cassette; unpacked once
if [ "$CHECK_ONLY" = "1" ] || [ ! -s "$PUB/hg38/hg38.fa" ]; then
  get https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz "$PUB/hg38/hg38.fa.gz"
  if [ "$CHECK_ONLY" != "1" ]; then gunzip -c "$PUB/hg38/hg38.fa.gz" > "$PUB/hg38/hg38.fa.part" && mv "$PUB/hg38/hg38.fa.part" "$PUB/hg38/hg38.fa"; fi
else
  echo "have $PUB/hg38/hg38.fa"
fi
# GTEx v8 median gene TPM per tissue (context: SEMA6A expression in nerve, spinal cord, adrenal and skin). Kept in OWN
# and checked for the gzip signature, because a failed download can leave an error page under the same name.
get "https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz" \
    "$OWN/gtex/GTEx_v8_gene_median_tpm.gct.gz"
if [ "$CHECK_ONLY" != "1" ] && ! gzip -t "$OWN/gtex/GTEx_v8_gene_median_tpm.gct.gz" 2>/dev/null; then
  echo "not a gzip file: $OWN/gtex/GTEx_v8_gene_median_tpm.gct.gz (delete it and re-run)" >&2; exit 1
fi
# CHESS 2.2 and 3.1.3 (GRCh38) annotation: is the cassette exon annotated?
get https://github.com/chess-genome/chess/releases/download/v2.2/chess2.2.gtf.gz "$OWN/annot/chess2.2.gtf.gz"
get https://github.com/chess-genome/chess/releases/download/v.3.1.3/chess3.1.3.GRCh38.gtf.gz \
    "$OWN/annot/chess3.1.3.GRCh38.gtf.gz"
# UniProt Q9H2E6 (SEMA6A): topology (extracellular, transmembrane) and canonical sequence; current release
get "https://rest.uniprot.org/uniprotkb/Q9H2E6.json" "$OWN/annot/uniprot_Q9H2E6.json"
# SNAF analysis script (GitHub, commit e0cce1b), read as text only to confirm the junction uid; never executed
get "https://raw.githubusercontent.com/frankligy/SNAF/e0cce1bfcd5ee4a3cd950eae6da152b273e91a4f/reproduce/resubmission_2023/tcga_melanoma_revision/analysis_new.py" \
    "$OWN/snaf/analysis_new_e0cce1b.py.txt"
# Snaptron sample metadata: GTEx v8 (tissue, donor, junction totals), TCGA (project, sample type, junction totals),
# SRA human (study, titles, attributes; about 1.1 GB)
for comp in gtexv2 tcgav2 srav3h; do
  dest="$OWN/snaptron/${comp}_samples.tsv"
  for cached in "$DATA/rpl22-neojunction/snaptron/${comp}_samples.tsv" "$DATA/splice-junction-gates/snaptron/${comp}_samples.tsv"; do
    if [ "$CHECK_ONLY" != "1" ] && [ ! -s "$dest" ] && [ -s "$cached" ]; then
      ln "$cached" "$dest" 2>/dev/null || cp "$cached" "$dest"
      echo "link $cached -> $dest"
    fi
  done
  get "https://snaptron.cs.jhu.edu/data/$comp/samples.tsv" "$dest"
done
if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "done"
