#!/usr/bin/env bash
# Download every public input of the pdc-il18-receptor analysis. Run from the repository root:
#   bash analysis/pdc-il18-receptor/fetch_data.sh                 # download what is missing (about 17 GB)
#   CHECK_ONLY=1 bash analysis/pdc-il18-receptor/fetch_data.sh    # only check that every URL answers
# Files land under ${BB_DATA:-data}/pdc-il18-receptor/. Existing non-empty files are kept, so a second run downloads
# nothing. All inputs are open access (no login or data access agreement).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/pdc-il18-receptor"
CHECK_ONLY="${CHECK_ONLY:-0}"
mkdir -p "$DL"/{orthologs,immgen,haemopedia,hpa,hao2021,cellxgene}

get() {  # get URL DEST [gunzip-then-gzip flag: "gz" to compress a plain-text download]
  local url="$1" dest="$2" mode="${3:-}"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; exit 1 ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then return 0; fi
  echo "get  $url -> $dest"
  if [ "$mode" = "gz" ]; then
    curl -fsSL --retry 5 --retry-delay 10 "$url" | gzip -n > "$dest.part"
  else
    curl -fsSL --retry 5 --retry-delay 10 -o "$dest.part" "$url"
  fi
  mv "$dest.part" "$dest"
}

# --- Orthologs. MGI mouse-human homology classes (updated in place; the copy used was downloaded December 22, 2026),
#     and Ensembl BioMart human-mouse homologs from the release 116 archive host (jun2026.archive.ensembl.org), which
#     does not change. 01_orthologs.py checks the sha256 of both files. ---
get https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt "$DL/orthologs/HOM_MouseHumanSequence.rpt.gz" gz
BM_QUERY='<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query><Query virtualSchemaName="default" formatter="TSV" header="1" uniqueRows="1" datasetConfigVersion="0.6"><Dataset name="hsapiens_gene_ensembl" interface="default"><Attribute name="ensembl_gene_id"/><Attribute name="external_gene_name"/><Attribute name="mmusculus_homolog_ensembl_gene"/><Attribute name="mmusculus_homolog_associated_gene_name"/><Attribute name="mmusculus_homolog_orthology_type"/><Attribute name="mmusculus_homolog_perc_id"/></Dataset></Query>'
BM_URL="https://jun2026.archive.ensembl.org/biomart/martservice?query=$(python3 -c 'import sys, urllib.parse; print(urllib.parse.quote(sys.argv[1]))' "$BM_QUERY")"
get "$BM_URL" "$DL/orthologs/biomart_human_mouse_orthologs.tsv"

# --- Mouse sorted immune cells ---
GEO=https://ftp.ncbi.nlm.nih.gov/geo
get $GEO/series/GSE109nnn/GSE109125/suppl/GSE109125_Genes_count_table.tsv.gz "$DL/immgen/GSE109125_Genes_count_table.tsv.gz"   # ImmGen ULI RNA-seq
get $GEO/series/GSE122nnn/GSE122108/suppl/GSE122108_Gene_count_table_GENCODE_vM25.csv.gz "$DL/immgen/GSE122108_Gene_count_table_GENCODE_vM25.csv.gz"   # ImmGen MNP RNA-seq
get $GEO/series/GSE15nnn/GSE15907/matrix/GSE15907_series_matrix.txt.gz "$DL/immgen/GSE15907_series_matrix.txt.gz"   # ImmGen microarray
get $GEO/platforms/GPL6nnn/GPL6246/annot/GPL6246.annot.gz "$DL/immgen/GPL6246.annot.gz"   # probe annotation of the microarray
get $GEO/series/GSE116nnn/GSE116177/suppl/GSE116177_Haemopedia-Mouse-RNASeq_tpm.txt.gz "$DL/haemopedia/GSE116177_Haemopedia-Mouse-RNASeq_tpm.txt.gz"
get $GEO/series/GSE116nnn/GSE116177/suppl/GSE116177_Haemopedia-Mouse-RNASeq_samples.txt.gz "$DL/haemopedia/GSE116177_Haemopedia-Mouse-RNASeq_samples.txt.gz"

# --- Human sorted immune cells ---
get $GEO/series/GSE115nnn/GSE115736/suppl/GSE115736_Haemopedia-Human-RNASeq_rpkm.txt.gz "$DL/haemopedia/GSE115736_Haemopedia-Human-RNASeq_rpkm.txt.gz"
get https://v26.proteinatlas.org/download/tsv/rna_immune_cell.tsv.zip "$DL/hpa/rna_immune_cell.tsv.zip"   # HPA v26 blood atlas
get https://v26.proteinatlas.org/download/tsv/rna_immune_cell_monaco.tsv.zip "$DL/hpa/rna_immune_cell_monaco.tsv.zip"   # Monaco et al., via HPA v26

# --- Human single-cell blood: Hao et al. 2021 PBMC CITE-seq (3' RNA) ---
get $GEO/series/GSE164nnn/GSE164378/suppl/GSE164378_sc.meta.data_3P.csv.gz "$DL/hao2021/GSE164378_sc.meta.data_3P.csv.gz"
for f in barcodes.tsv.gz features.tsv.gz matrix.mtx.gz; do
  get $GEO/samples/GSM5008nnn/GSM5008737/suppl/GSM5008737_RNA_3P-$f "$DL/hao2021/GSM5008737_RNA_3P-$f"
done

# --- CZ CELLxGENE Discover h5ads: AIDA data freeze v1 (dataset version a4be8aed, 10.5 GB) and OneK1K (a3f5651f, 4.4 GB) ---
for id in a4be8aed-8456-4be7-9cb4-06ce76bdc0b4 a3f5651f-cd1a-4d26-8165-74964b79b4f2; do
  get https://datasets.cellxgene.cziscience.com/$id.h5ad "$DL/cellxgene/$id.h5ad"
done
echo "inputs ready in $DL"
