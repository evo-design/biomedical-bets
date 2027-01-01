#!/usr/bin/env bash
# Download every public input of the myeloid-cytidine-deaminase analysis. Run from the repository root:
#   bash analysis/myeloid-cytidine-deaminase/fetch_data.sh                 # download what is missing (about 0.5 GB)
#   CHECK_ONLY=1 bash analysis/myeloid-cytidine-deaminase/fetch_data.sh    # only check that every URL answers
# Files land under ${BB_DATA:-data}/myeloid-cytidine-deaminase/. Existing non-empty files are kept, so a second run downloads
# nothing. All inputs are open access (no login or data access agreement).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/myeloid-cytidine-deaminase"
CHECK_ONLY="${CHECK_ONLY:-0}"
mkdir -p "$DL"/{orthologs,immgen,haemopedia,hpa,geo,tabula_muris}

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
    # resume interrupted transfers
    local i
    for i in $(seq 1 30); do
      if curl -fsSL -C - --retry 5 --retry-delay 10 -o "$dest.part" "$url"; then break; fi
      [ "$i" = 30 ] && { echo "download failed: $url" >&2; exit 1; }
      sleep 10
    done
  fi
  mv "$dest.part" "$dest"
}

# --- Orthologs. MGI mouse-human homology classes (the MGI report is not versioned; the copy used here was last modified
#     December 21, 2026, and its md5 is checked below), and Ensembl BioMart human-mouse homologs from the Ensembl release
#     116 archive (June 2026) ---
get https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt "$DL/orthologs/HOM_MouseHumanSequence.rpt.gz" gz
BM_QUERY='<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query><Query virtualSchemaName="default" formatter="TSV" header="1" uniqueRows="1" datasetConfigVersion="0.6"><Dataset name="hsapiens_gene_ensembl" interface="default"><Attribute name="ensembl_gene_id"/><Attribute name="external_gene_name"/><Attribute name="mmusculus_homolog_ensembl_gene"/><Attribute name="mmusculus_homolog_associated_gene_name"/><Attribute name="mmusculus_homolog_orthology_type"/><Attribute name="mmusculus_homolog_perc_id"/></Dataset></Query>'
BM_URL="https://jun2026.archive.ensembl.org/biomart/martservice?query=$(python3 -c 'import sys, urllib.parse; print(urllib.parse.quote(sys.argv[1]))' "$BM_QUERY")"
get "$BM_URL" "$DL/orthologs/biomart_human_mouse_orthologs.tsv"
if [ "$CHECK_ONLY" != "1" ]; then
  # md5 sums of the ortholog tables used for the 16,108-gene universe (the MGI report uncompressed)
  echo "4fc962091cc60b9bb730fd17af9549fc  $DL/orthologs/biomart_human_mouse_orthologs.tsv" | md5sum -c --quiet - \
    || { echo "ERROR: the Ensembl 116 BioMart ortholog table differs from the one used here" >&2; exit 1; }
  [ "$(gzip -dc "$DL/orthologs/HOM_MouseHumanSequence.rpt.gz" | md5sum | cut -d' ' -f1)" = "9b6a05f6476d465cae604e35ef98cfe9" ] \
    || echo "WARNING: the MGI homology report differs from the copy used here (md5 9b6a05f6476d465cae604e35ef98cfe9); MGI does not keep old versions, so the ortholog universe and every rank may change slightly" >&2
fi

# --- Mouse sorted immune cells and tissues ---
GEO=https://ftp.ncbi.nlm.nih.gov/geo
get $GEO/series/GSE109nnn/GSE109125/suppl/GSE109125_Genes_count_table.tsv.gz "$DL/immgen/GSE109125_Genes_count_table.tsv.gz"   # ImmGen ULI RNA-seq
get $GEO/series/GSE15nnn/GSE15907/matrix/GSE15907_series_matrix.txt.gz "$DL/immgen/GSE15907_series_matrix.txt.gz"   # ImmGen microarray
get $GEO/platforms/GPL6nnn/GPL6246/annot/GPL6246.annot.gz "$DL/immgen/GPL6246.annot.gz"   # probe annotation of the microarray
get $GEO/series/GSE116nnn/GSE116177/suppl/GSE116177_Haemopedia-Mouse-RNASeq_tpm.txt.gz "$DL/haemopedia/GSE116177_Haemopedia-Mouse-RNASeq_tpm.txt.gz"
get $GEO/series/GSE116nnn/GSE116177/suppl/GSE116177_Haemopedia-Mouse-RNASeq_samples.txt.gz "$DL/haemopedia/GSE116177_Haemopedia-Mouse-RNASeq_samples.txt.gz"
get $GEO/series/GSE10nnn/GSE10246/matrix/GSE10246_series_matrix.txt.gz "$DL/geo/GSE10246_series_matrix.txt.gz"   # GNF mouse atlas
get $GEO/platforms/GPL1nnn/GPL1261/annot/GPL1261.annot.gz "$DL/geo/GPL1261.annot.gz"   # probe annotation of the GNF arrays

# --- Human sorted immune cells ---
get $GEO/series/GSE115nnn/GSE115736/suppl/GSE115736_Haemopedia-Human-RNASeq_rpkm.txt.gz "$DL/haemopedia/GSE115736_Haemopedia-Human-RNASeq_rpkm.txt.gz"
get https://v26.proteinatlas.org/download/tsv/rna_immune_cell.tsv.zip "$DL/hpa/rna_immune_cell.tsv.zip"   # HPA v26 blood atlas
get https://v26.proteinatlas.org/download/tsv/rna_immune_cell_monaco.tsv.zip "$DL/hpa/rna_immune_cell_monaco.tsv.zip"   # Monaco et al., via HPA v26
get $GEO/series/GSE60nnn/GSE60424/suppl/GSE60424_GEOSubmit_FC1to11_normalized_counts.txt.gz "$DL/geo/GSE60424_GEOSubmit_FC1to11_normalized_counts.txt.gz"   # Linsley et al.
get $GEO/series/GSE60nnn/GSE60424/matrix/GSE60424_series_matrix.txt.gz "$DL/geo/GSE60424_series_matrix.txt.gz"

# --- Tabula Muris (2018) FACS Smart-seq2 counts of all tissues (304 MB zip; we use marrow and spleen) and cell
#     annotations, from figshare ---
get https://ndownloader.figshare.com/files/10700143 "$DL/tabula_muris/FACS.zip"
get https://ndownloader.figshare.com/files/13088129 "$DL/tabula_muris/annotations_facs.csv"
if [ "$CHECK_ONLY" != "1" ]; then  # a dropped connection can leave corrupt bytes; check the members we use
  python3 -c 'import sys, zipfile
z = zipfile.ZipFile(sys.argv[1])
for n in ("FACS/Marrow-counts.csv", "FACS/Spleen-counts.csv"):
    with z.open(n) as f:
        while f.read(1 << 24): pass' "$DL/tabula_muris/FACS.zip" \
    || { echo "FACS.zip fails its CRC check; delete it and run again" >&2; exit 1; }
fi
echo "inputs ready in $DL"
