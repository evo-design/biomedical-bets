#!/usr/bin/env bash
# Download every public input used by analysis/sbno2-white-cells.
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/sbno2-white-cells/dl
# Run from the repository root. Files that already exist and are non-empty are skipped, so a second run downloads
# nothing (the analysis used copies downloaded on 2026-12-25). All inputs are open access; none needs a login or a
# data access agreement.
#
#   bash analysis/sbno2-white-cells/fetch_data.sh               # download what is missing (about 0.5 GB kept)
#   CHECK_ONLY=1 bash analysis/sbno2-white-cells/fetch_data.sh  # only check that every URL answers
#
# Needs curl, the tabix command (htslib; BB_TABIX to override), gzip and awk (BB_AWK, default mawk if present).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/sbno2-white-cells/dl"
TABIX="${BB_TABIX:-tabix}"
AWK="${BB_AWK:-$(command -v mawk || command -v awk)}"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0

check() {  # check URL: ask for the first byte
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
  curl -fsSL --compressed --retry 10 --retry-delay 20 --retry-connrefused --retry-all-errors -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
  sleep 0.5   # be polite to the API servers
}

region() {  # region URL DEST REGION   remote tabix query (htslib reads the index and the few blocks that cover it)
  local url="$1" dest="$2" reg="$3"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; check "$url.tbi"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "tabix $url $reg -> $dest"
  local tmp; tmp=$(mktemp -d)
  local ok=0
  for attempt in 1 2 3 4 5 6; do
    if ( cd "$tmp" && "$TABIX" -h "$url" "$reg" > rows.tsv ); then ok=1; break; fi
    echo "  tabix attempt $attempt failed; retrying" >&2; sleep $((attempt * 15))
  done
  [ "$ok" = 1 ] || { echo "remote tabix failed for $url" >&2; exit 1; }
  [ "$(wc -l < "$tmp/rows.tsv")" -gt 1 ] || { echo "remote tabix returned no rows for $url $reg" >&2; exit 1; }
  mv "$tmp/rows.tsv" "$dest"
  rm -rf "$tmp"
}

# ------------------------------------------------ Genebass (UK Biobank 394,841 exomes; Karczewski et al. 2022)
# Browser API: gene-level PheWAS for the pLoF burden set, variant QC (LOFTEE calls) and single-variant associations
# for white-cell (30000), lymphocyte (30120) and neutrophil (30140) counts, inverse-normal transformed, both sexes.
GB=https://main.genebass.org/api
ENSG=ENSG00000064932   # SBNO2
get "$GB/phewas/$ENSG?burdenSet=pLoF" "$DL/genebass/phewas_SBNO2_pLoF.json"
get "$GB/gene/$ENSG/variant-qc"       "$DL/genebass/variant-qc_SBNO2.json"
for t in 30000 30120 30140; do
  an="continuous-$t-both_sexes--irnt"
  get "$GB/gene/$ENSG/variant-associations/$an" "$DL/genebass/variant-associations_SBNO2_$an.json"
done
# Gene QC table for the pLoF burden set (every gene: genomic-control lambda of its burden test across phenotypes and
# the keep_gene_* quality flags; about 10 MB), used for the SBNO2 lambda and its percentile among genes passing QC.
get "$GB/gene-qc/burden-set/pLoF" "$DL/genebass/geneqc_pLoF.json"

# ------------------------------------------------ Ensembl REST (GRCh38): SBNO2 transcripts with exons and translation,
# used only to place variants on the coding sequence of the canonical (MANE Select) transcript in the figure.
get "https://rest.ensembl.org/lookup/id/$ENSG?expand=1;content-type=application/json" "$DL/ensembl/lookup_SBNO2.json"

# ------------------------------------------------ FinnGen release R12 public lab-value GWAS (Kurki et al. 2023)
# OMOP lab ids: 3010813 leukocytes (white-cell count), 3019198 lymphocytes, 3013650 neutrophils.
FG=https://storage.googleapis.com/finngen-public-data-r12
# The whole white-cell file (491 MB) feeds the genome-wide null of step 3; the SBNO2 region (GRCh38, gene +/- 8 kb)
# of all three traits feeds step 2.
get "$FG/lab_values/summary_stats/finngen_R12_3010813.gz" "$DL/finngen/finngen_R12_3010813.gz"
for ph in 3010813 3019198 3013650; do
  region "$FG/lab_values/summary_stats/finngen_R12_$ph.gz" "$DL/finngen/finngen_R12_${ph}_SBNO2.tsv" 19:1100000-1182000
done

# FinnGen R12 variant annotation (32 GB): streamed once and reduced to coding variants (most severe consequence
# protein-altering) with allele frequency, imputation INFO and gene; columns are checked by name before use.
ANN="$DL/finngen/fg_r12_coding_variants.tsv.gz"
ANN_URL="$FG/annotations/finnge_R12_annotated_variants_v1.gz"   # the file name on the bucket is spelled "finnge_"
if [ "$CHECK_ONLY" = "1" ]; then
  check "$ANN_URL"
elif [ -s "$ANN" ]; then
  echo "have $ANN"
else
  echo "stream $ANN_URL -> $ANN (about 1 hour)"
  curl -fsS --retry 5 "$ANN_URL" | gzip -dc | \
    "$AWK" -F'\t' 'BEGIN{OFS="\t"}
      NR==1{if($1!="#variant"||$291!="AF"||$716!="INFO"||$1000!="gene_most_severe"||$1001!="most_severe"){print "HEADER MISMATCH" > "/dev/stderr"; exit 3}
            print "variant","AF","INFO","gene","most_severe","EXOME_AF_nfe"; next}
      $1001 ~ /missense_variant|stop_gained|frameshift_variant|splice_acceptor_variant|splice_donor_variant|start_lost|stop_lost|inframe_insertion|inframe_deletion|protein_altering_variant/ {print $1,$291,$716,$1000,$1001,$1009}' | \
    gzip -n > "$ANN.part"
  mv "$ANN.part" "$ANN"
fi

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "fetch_data.sh: done"
