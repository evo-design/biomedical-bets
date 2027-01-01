#!/usr/bin/env bash
# Download the public inputs of the mouse-heart-itgb6 analysis. Run from the repository root:
#   bash analysis/mouse-heart-itgb6/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/mouse-heart-itgb6/fetch_data.sh    # only check that every URL answers
# Files land under ${BB_DATA:-data}/mouse-heart-itgb6/. Existing files (or links to cached copies) are kept, so a
# second run downloads nothing. All inputs are open access.
set -euo pipefail
DATA="${BB_DATA:-data}"
OWN="$DATA/mouse-heart-itgb6"
CHECK_ONLY="${CHECK_ONLY:-0}"
mkdir -p "$OWN"/{bgee,bgee_calls,tms_bulk,recount3,hpa,ensembl}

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

# --- Bgee release 16.0: uniformly processed RNA-seq (per-experiment read counts and TPM) and library annotations ---
BG=https://www.bgee.org/ftp/bgee_v16_0/download
for sp in Homo_sapiens Mus_musculus Rattus_norvegicus Macaca_mulatta Macaca_fascicularis; do
  get "$BG/processed_expr_values/rna_seq/$sp/${sp}_RNA-Seq_experiments_libraries.tar.gz" \
      "$OWN/bgee/${sp}_RNA-Seq_experiments_libraries.tar.gz"
  # Bgee expression calls (rank-based expression scores, all of a species' data integrated)
  get "$BG/calls/expr_calls/${sp}_expr_simple.tsv.gz" "$OWN/bgee_calls/${sp}_expr_simple.tsv.gz"
done
for pair in Mus_musculus:ERP104395 Mus_musculus:GSE41338 Mus_musculus:GSE41637 Mus_musculus:SRP020526 \
            Mus_musculus:SRP410543 Mus_musculus:SRP266207 Rattus_norvegicus:ERP104395 Rattus_norvegicus:GSE41637 \
            Rattus_norvegicus:SRP410543 Macaca_mulatta:GSE41637 Macaca_mulatta:SRP266207 Macaca_mulatta:SRP006913 \
            Macaca_fascicularis:SRP051959 Macaca_fascicularis:SRP410543 Homo_sapiens:GSE30611; do
  sp=${pair%%:*}; ex=${pair##*:}
  get "$BG/processed_expr_values/rna_seq/$sp/${sp}_RNA-Seq_read_counts_TPM_${ex}.tsv.gz" \
      "$OWN/bgee/${sp}_RNA-Seq_read_counts_TPM_${ex}.tsv.gz"
done
# Bgee's processing of GTEx v8 (experiment SRP012682; 3.5 GB). Only the heart left ventricle, right atrial appendage and
# gastrocnemius libraries are kept: the file is streamed and filtered on the library list taken from the Bgee library
# annotation (columns kept: library, gene, anatomical entity, read count, TPM).
GTEX_SUB="$OWN/bgee/bgee_gtex_heart_skm.tsv.gz"
GTEX_URL="$BG/processed_expr_values/rna_seq/Homo_sapiens/Homo_sapiens_RNA-Seq_read_counts_TPM_SRP012682.tsv.gz"
if [ "$CHECK_ONLY" = "1" ]; then get "$GTEX_URL" /dev/null
elif [ -s "$GTEX_SUB" ]; then echo "have $GTEX_SUB"
else
  echo "stream $GTEX_URL"
  tar -xzOf "$OWN/bgee/Homo_sapiens_RNA-Seq_experiments_libraries.tar.gz" Homo_sapiens_RNA-Seq_libraries.tsv \
    | awk -F'\t' '$1=="SRP012682" && ($4=="\"heart left ventricle\"" || $4=="\"right atrium auricular region\"" || $4=="\"gastrocnemius\"") {print $2}' \
    > "$OWN/bgee/gtex_libs.txt"
  curl -sfL --retry 5 "$GTEX_URL" | zcat \
    | awk -F'\t' 'NR==FNR{k[$1]=1; next} FNR==1 || ($2 in k)' "$OWN/bgee/gtex_libs.txt" - \
    | cut -f2,4,6,11,12 | gzip > "$GTEX_SUB.part"
  mv "$GTEX_SUB.part" "$GTEX_SUB"
fi

# --- Tabula Muris Senis bulk RNA-seq (GEO GSE132040): gene counts and sample metadata ---
GEO=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE132nnn/GSE132040/suppl
get "$GEO/GSE132040_190214_A00111_0269_AHH3J3DSXX_190214_A00111_0270_BHHMFWDSXX.csv.gz" \
    "$OWN/tms_bulk/GSE132040_190214_A00111_0269_AHH3J3DSXX_190214_A00111_0270_BHHMFWDSXX.csv.gz"
get "$GEO/GSE132040_MACA_Bulk_metadata.csv.gz" "$OWN/tms_bulk/GSE132040_MACA_Bulk_metadata.csv.gz"

# --- GTEx v8 through recount3: gene sums (GENCODE v26) for the HEART and MUSCLE projects, GTEx sample attributes ---
R3=https://recount-opendata.s3.amazonaws.com/recount3/release/human
get "$R3/data_sources/gtex/gene_sums/RT/HEART/gtex.gene_sums.HEART.G026.gz" "$OWN/recount3/gtex.gene_sums.HEART.G026.gz"
get "$R3/data_sources/gtex/gene_sums/LE/MUSCLE/gtex.gene_sums.MUSCLE.G026.gz" "$OWN/recount3/gtex.gene_sums.MUSCLE.G026.gz"
get "$R3/data_sources/gtex/metadata/RT/HEART/gtex.gtex.HEART.MD.gz" "$OWN/recount3/gtex.gtex.HEART.MD.gz"
get "$R3/data_sources/gtex/metadata/LE/MUSCLE/gtex.gtex.MUSCLE.MD.gz" "$OWN/recount3/gtex.gtex.MUSCLE.MD.gz"
get "$R3/annotations/gene_sums/human.gene_sums.G026.gtf.gz" "$OWN/recount3/human.gene_sums.G026.gtf.gz"

# --- Human Protein Atlas release 26 (versioned archive host) ---
for f in rna_tissue_gtex rna_tissue_hpa rna_single_cell_cluster normal_ihc_data; do
  get "https://v26.proteinatlas.org/download/tsv/$f.tsv.zip" "$OWN/hpa/$f.tsv.zip"
done

# --- Ensembl release 116 orthologs: Compara human homologies (rat, rhesus, cynomolgus) and BioMart human-mouse table ---
get https://ftp.ensembl.org/pub/release-116/tsv/ensembl-compara/homologies/homo_sapiens/Compara.116.protein_default.homologies.tsv.gz \
    "$OWN/ensembl/Compara.116.protein_default.homologies.tsv.gz"
MART='<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query><Query virtualSchemaName="default" formatter="TSV" header="1" uniqueRows="0" count="" datasetConfigVersion="0.6"><Dataset name="hsapiens_gene_ensembl" interface="default"><Attribute name="ensembl_gene_id"/><Attribute name="external_gene_name"/><Attribute name="mmusculus_homolog_ensembl_gene"/><Attribute name="mmusculus_homolog_associated_gene_name"/><Attribute name="mmusculus_homolog_orthology_type"/><Attribute name="mmusculus_homolog_perc_id"/></Dataset></Query>'
HM="$OWN/ensembl/human_mouse_orthologs_ens116.tsv"
if [ "$CHECK_ONLY" = "1" ]; then echo "skip BioMart check (query endpoint)"
elif [ -s "$HM" ]; then echo "have $HM"
else
  echo "fetch BioMart human-mouse orthologs (Ensembl 116 archive)"
  curl -sfLG --retry 5 --data-urlencode "query=$MART" https://jun2026.archive.ensembl.org/biomart/martservice -o "$HM.part"
  head -1 "$HM.part" | grep -q "^Gene stable ID" || { echo "BioMart returned no table" >&2; exit 1; }
  mv "$HM.part" "$HM"
fi
echo "done"
