#!/usr/bin/env bash
# Download every public input of the granulocyte-factor-d analysis. Run from the repository root:
#   bash analysis/granulocyte-factor-d/fetch_data.sh                 # download what is missing (about 1 GB)
#   CHECK_ONLY=1 bash analysis/granulocyte-factor-d/fetch_data.sh    # only check that every URL answers
# Files land under ${BB_DATA:-data}/granulocyte-factor-d/. Existing non-empty files are kept, so a second run downloads
# nothing. All inputs are open access (no login or data access agreement).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/granulocyte-factor-d"
CHECK_ONLY="${CHECK_ONLY:-0}"
mkdir -p "$DL"/{orthologs,immgen,haemopedia,hpa,geo,proteomics}

get() {  # get URL DEST [mode: "gz" to compress a plain-text download]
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
    # resume interrupted transfers (the PRIDE server drops long connections)
    local i
    for i in $(seq 1 30); do
      if curl -fsSL -C - --retry 5 --retry-delay 10 -o "$dest.part" "$url"; then break; fi
      [ "$i" = 30 ] && { echo "download failed: $url" >&2; exit 1; }
      sleep 10
    done
  fi
  mv "$dest.part" "$dest"
}

# --- Orthologs. MGI mouse-human homology classes, and Ensembl BioMart human-mouse homologs (we used Ensembl release
#     116, downloaded December 22, 2026; the query below returns the current release, so a fresh download may differ
#     by a few genes from our 16,108-gene universe) ---
get https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt "$DL/orthologs/HOM_MouseHumanSequence.rpt.gz" gz
BM_QUERY='<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query><Query virtualSchemaName="default" formatter="TSV" header="1" uniqueRows="1" datasetConfigVersion="0.6"><Dataset name="hsapiens_gene_ensembl" interface="default"><Attribute name="ensembl_gene_id"/><Attribute name="external_gene_name"/><Attribute name="mmusculus_homolog_ensembl_gene"/><Attribute name="mmusculus_homolog_associated_gene_name"/><Attribute name="mmusculus_homolog_orthology_type"/><Attribute name="mmusculus_homolog_perc_id"/></Dataset></Query>'
BM_URL="https://www.ensembl.org/biomart/martservice?query=$(python3 -c 'import sys, urllib.parse; print(urllib.parse.quote(sys.argv[1]))' "$BM_QUERY")"
get "$BM_URL" "$DL/orthologs/biomart_human_mouse_orthologs.tsv"

# --- Mouse sorted immune cells and tissues ---
GEO=https://ftp.ncbi.nlm.nih.gov/geo
get $GEO/series/GSE109nnn/GSE109125/suppl/GSE109125_Genes_count_table.tsv.gz "$DL/immgen/GSE109125_Genes_count_table.tsv.gz"   # ImmGen ULI RNA-seq
get $GEO/series/GSE116nnn/GSE116177/suppl/GSE116177_Haemopedia-Mouse-RNASeq_tpm.txt.gz "$DL/haemopedia/GSE116177_Haemopedia-Mouse-RNASeq_tpm.txt.gz"
get $GEO/series/GSE116nnn/GSE116177/suppl/GSE116177_Haemopedia-Mouse-RNASeq_samples.txt.gz "$DL/haemopedia/GSE116177_Haemopedia-Mouse-RNASeq_samples.txt.gz"
get $GEO/series/GSE10nnn/GSE10246/matrix/GSE10246_series_matrix.txt.gz "$DL/geo/GSE10246_series_matrix.txt.gz"   # GNF mouse atlas
get $GEO/platforms/GPL1nnn/GPL1261/annot/GPL1261.annot.gz "$DL/geo/GPL1261.annot.gz"   # probe annotation of the GNF arrays

# --- Human sorted immune cells ---
get $GEO/series/GSE115nnn/GSE115736/suppl/GSE115736_Haemopedia-Human-RNASeq_rpkm.txt.gz "$DL/haemopedia/GSE115736_Haemopedia-Human-RNASeq_rpkm.txt.gz"
get https://v26.proteinatlas.org/download/tsv/rna_immune_cell.tsv.zip "$DL/hpa/rna_immune_cell.tsv.zip"   # HPA v26 blood atlas
get https://v26.proteinatlas.org/download/tsv/rna_immune_cell_sample.tsv.zip "$DL/hpa/rna_immune_cell_sample.tsv.zip"   # per donor sample
get https://v26.proteinatlas.org/download/tsv/rna_immune_cell_monaco.tsv.zip "$DL/hpa/rna_immune_cell_monaco.tsv.zip"   # Monaco et al., via HPA v26
get $GEO/series/GSE60nnn/GSE60424/suppl/GSE60424_GEOSubmit_FC1to11_normalized_counts.txt.gz "$DL/geo/GSE60424_GEOSubmit_FC1to11_normalized_counts.txt.gz"   # Linsley et al.
get $GEO/series/GSE60nnn/GSE60424/matrix/GSE60424_series_matrix.txt.gz "$DL/geo/GSE60424_series_matrix.txt.gz"

# --- Proteomes (PRIDE). Rieckmann et al. 2017 human immune cells (680 MB zip with the MaxQuant output); Sollberger et
#     al. 2024 human and mouse neutrophils (Spectronaut reports) ---
PRIDE=https://ftp.pride.ebi.ac.uk/pride/data/archive
get $PRIDE/2017/03/PXD004352/total.proteomes.single.shot.zip "$DL/proteomics/total.proteomes.single.shot.zip"
if [ "$CHECK_ONLY" != "1" ]; then  # a dropped connection can leave corrupt bytes; check the member we use
  python3 -c 'import sys, zipfile
with zipfile.ZipFile(sys.argv[1]).open("proteinGroups.txt") as f:
    while f.read(1 << 24): pass' "$DL/proteomics/total.proteomes.single.shot.zip" \
    || { echo "proteinGroups.txt in the PRIDE zip fails its CRC check; delete the zip and run again" >&2; exit 1; }
fi
get $PRIDE/2024/03/PXD044569/20220720_093401_human_blood_neutrophils_hybrid_library_v16_Report.xls "$DL/proteomics/20220720_093401_human_blood_neutrophils_hybrid_library_v16_Report.xls"
get $PRIDE/2024/03/PXD044568/20220719_124908_mouse_BM_blood_peri_neutrophils_hybrid_library_v16_Report.xls "$DL/proteomics/20220719_124908_mouse_BM_blood_peri_neutrophils_hybrid_library_v16_Report.xls"
echo "inputs ready in $DL"
