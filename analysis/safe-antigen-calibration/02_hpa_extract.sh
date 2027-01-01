#!/usr/bin/env bash
# Human Protein Atlas v26 single-cell data: pull the rows of the 15 genes out of the per-cell read-count matrices.
#
# Inputs (DL = ${BB_DATA:-data}/safe-antigen-calibration): hpa/rna_single_cell_read_count.zip (one folder per tissue
# with read_count.tsv, genes x cells, and cell_data.tsv, cell -> cluster) and hpa/rna_single_cell_cluster.tsv.zip
# (cluster annotation and nCPM). Outputs in DL/hpa_extract/: <tissue>.cell_data.tsv, <tissue>.rows.tsv (header line
# and the 15 gene rows) and cluster_rows.tsv (the cluster file's rows for the 15 genes).
#   bash 02_hpa_extract.sh N_PARALLEL
set -euo pipefail
NP="${1:-8}"
DL="${BB_DATA:-data}/safe-antigen-calibration"
Z="$DL/hpa/rna_single_cell_read_count.zip"
EX="$DL/hpa_extract"
mkdir -p "$EX"
TAB=$'\t'
# CEACAM5 CA9 ERBB2 MAGEA12 TNFRSF17 PSCA MLANA PMEL CLDN18 GPRC5D MAGEA4 CTAG1B CTAG2 WT1 DLL3
ENSG="ENSG00000105388|ENSG00000107159|ENSG00000141736|ENSG00000213401|ENSG00000048462|ENSG00000167653|ENSG00000120215"
ENSG="$ENSG|ENSG00000185664|ENSG00000066405|ENSG00000111291|ENSG00000147381|ENSG00000184033|ENSG00000126890"
ENSG="$ENSG|ENSG00000184937|ENSG00000090932"
unzip -p "$DL/hpa/rna_single_cell_cluster.tsv.zip" | grep -E "^(Gene|$ENSG)$TAB" > "$EX/cluster_rows.tsv.tmp"
mv "$EX/cluster_rows.tsv.tmp" "$EX/cluster_rows.tsv"
unzip -Z1 "$Z" | grep '/read_count.tsv$' | sed 's#/read_count.tsv##' | sort > "$EX/tissues.txt"
export Z EX ENSG TAB
xargs -P "$NP" -I{} bash -c 'set -euo pipefail
  unzip -p "$Z" "{}/cell_data.tsv" > "$EX/{}.cell_data.tsv.tmp"
  unzip -p "$Z" "{}/read_count.tsv" | grep -E "^(ensg_id|$ENSG)$TAB" > "$EX/{}.rows.tsv.tmp"
  mv "$EX/{}.cell_data.tsv.tmp" "$EX/{}.cell_data.tsv"; mv "$EX/{}.rows.tsv.tmp" "$EX/{}.rows.tsv"' < "$EX/tissues.txt"
while read -r t; do
  echo "$t: $(($(wc -l < "$EX/$t.rows.tsv") - 1)) gene rows, $(($(wc -l < "$EX/$t.cell_data.tsv") - 1)) cells"
done < "$EX/tissues.txt"
