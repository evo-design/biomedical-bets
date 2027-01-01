#!/usr/bin/env bash
# Download every public input of the asgpr-human-monocytes analysis. Run from the repository root:
#   bash analysis/asgpr-human-monocytes/fetch_data.sh                 # download what is missing (about 19 GB)
#   CHECK_ONLY=1 bash analysis/asgpr-human-monocytes/fetch_data.sh    # only check that every URL answers
# Files land under ${BB_DATA:-data}/asgpr-human-monocytes/. Existing non-empty files (or links to identical local
# copies) are kept, so a second run downloads nothing. All inputs are open access.
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/asgpr-human-monocytes"
CHECK_ONLY="${CHECK_ONLY:-0}"
mkdir -p "$DL"/{hpa,immgen,immgen_array,haemopedia,gse60424,mgi,cellxgene,hao}

get() {  # get URL DEST [EXPECTED_BYTES]
  local url="$1" dest="$2" bytes="${3:-}"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; exit 1 ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then return 0; fi
  echo "get  $url -> $dest"
  curl -fsSL --retry 5 --retry-delay 10 -o "$dest.part" "$url"
  if [ -n "$bytes" ] && [ "$(stat -c %s "$dest.part")" != "$bytes" ]; then
    echo "size mismatch for $url" >&2; exit 1
  fi
  mv "$dest.part" "$dest"
}

# Human Protein Atlas release 26: blood atlas (18 sorted cell types and total PBMC, nTPM) and the two other immune-cell
# datasets it redistributes (Monaco et al. 2019, nTPM; Schmiedel et al. 2018 / DICE, TPM).
HPA=https://v26.proteinatlas.org/download/tsv
get $HPA/rna_immune_cell.tsv.zip "$DL/hpa/rna_immune_cell.tsv.zip" 2751254
get $HPA/rna_immune_cell_monaco.tsv.zip "$DL/hpa/rna_immune_cell_monaco.tsv.zip" 4965074
get $HPA/rna_immune_cell_schmiedel.tsv.zip "$DL/hpa/rna_immune_cell_schmiedel.tsv.zip" 1637786
# Liver controls and protein: tissue consensus RNA (nTPM), single-cell types (nCPM), and normal-tissue
# immunohistochemistry.
get $HPA/rna_tissue_consensus.tsv.zip "$DL/hpa/rna_tissue_consensus.tsv.zip" 5293680
get $HPA/rna_single_cell_type.tsv.zip "$DL/hpa/rna_single_cell_type.tsv.zip" 16426358
get $HPA/normal_ihc_data.tsv.zip "$DL/hpa/normal_ihc_data.tsv.zip" 5617166

# ImmGen ultra-low-input RNA-seq of sorted mouse immune populations (Yoshida et al. 2019; GEO GSE109125), raw counts.
GEO=https://ftp.ncbi.nlm.nih.gov/geo
get $GEO/series/GSE109nnn/GSE109125/suppl/GSE109125_Genes_count_table.tsv.gz \
  "$DL/immgen/GSE109125_Genes_count_table.tsv.gz" 8311011

# ImmGen microarrays (GEO GSE15907, Affymetrix Mouse Gene 1.0 ST, GPL6246) and the platform annotation.
get $GEO/series/GSE15nnn/GSE15907/matrix/GSE15907_series_matrix.txt.gz \
  "$DL/immgen_array/GSE15907_series_matrix.txt.gz" 60697274
get $GEO/platforms/GPL6nnn/GPL6246/annot/GPL6246.annot.gz "$DL/immgen_array/GPL6246.annot.gz" 7325203

# Haemopedia RNA-seq of sorted human and mouse blood cells (Choi et al. 2019; GEO GSE115736 and GSE116177).
get $GEO/series/GSE115nnn/GSE115736/suppl/GSE115736_Haemopedia-Human-RNASeq_rpkm.txt.gz \
  "$DL/haemopedia/GSE115736_Haemopedia-Human-RNASeq_rpkm.txt.gz" 4562338
get $GEO/series/GSE116nnn/GSE116177/suppl/GSE116177_Haemopedia-Mouse-RNASeq_tpm.txt.gz \
  "$DL/haemopedia/GSE116177_Haemopedia-Mouse-RNASeq_tpm.txt.gz" 13603757

# Sorted human blood cells, including neutrophils, from healthy donors and patients (Linsley et al. 2014; GEO GSE60424).
get $GEO/series/GSE60nnn/GSE60424/suppl/GSE60424_GEOSubmit_FC1to11_normalized_counts.txt.gz \
  "$DL/gse60424/GSE60424_GEOSubmit_FC1to11_normalized_counts.txt.gz" 2395086
get $GEO/series/GSE60nnn/GSE60424/matrix/GSE60424_series_matrix.txt.gz "$DL/gse60424/GSE60424_series_matrix.txt.gz"

# MGI human-mouse homology classes (one-to-one orthologs define the gene universe for percentile ranks).
# MGI serves only the current reports; the byte counts pin the copies retrieved on 2026-12-27, so a later MGI update
# fails loudly instead of silently changing the rank universe.
get https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt "$DL/mgi/HOM_MouseHumanSequence.rpt" 15099058
# MGI marker to Ensembl gene table (maps the Ensembl IDs of the mouse Haemopedia table to MGI symbols).
get https://www.informatics.jax.org/downloads/reports/MRK_ENSEMBL.rpt "$DL/mgi/MRK_ENSEMBL.rpt" 16190394

# Human blood single-cell data as distributed by CELLxGENE Discover (raw counts in raw.X or X):
#   AIDA Phase 1 data freeze (Kock et al. 2025), 1,058,909 PBMCs from 508 donors (10x 5'), dataset version a4be8aed
#   OneK1K (Yazar et al. 2022), 1,248,980 PBMCs from 981 donors (10x 3'), dataset version a3f5651f
CXG=https://datasets.cellxgene.cziscience.com
get $CXG/a4be8aed-8456-4be7-9cb4-06ce76bdc0b4.h5ad "$DL/cellxgene/a4be8aed-8456-4be7-9cb4-06ce76bdc0b4.h5ad" 10547323906
get $CXG/a3f5651f-cd1a-4d26-8165-74964b79b4f2.h5ad "$DL/cellxgene/a3f5651f-cd1a-4d26-8165-74964b79b4f2.h5ad" 4434373893
# Mouse blood, heart, liver, pancreas, and kidney cells after sham or heart injury (Cortada et al. 2024, "Mouse -- all
# cells", 194,315 cells, 10x 3' v3), with hepatocytes in the same dataset; dataset version 0f1d964f.
get $CXG/0f1d964f-af91-4a44-b834-c816242ae74b.h5ad "$DL/cellxgene/0f1d964f-af91-4a44-b834-c816242ae74b.h5ad" 2281443129

# Hao et al. 2021 PBMC CITE-seq, 3' RNA counts and cell metadata (GEO GSE164378, sample GSM5008737).
get $GEO/samples/GSM5008nnn/GSM5008737/suppl/GSM5008737_RNA_3P-matrix.mtx.gz "$DL/hao/GSM5008737_RNA_3P-matrix.mtx.gz" 1125353463
get $GEO/samples/GSM5008nnn/GSM5008737/suppl/GSM5008737_RNA_3P-features.tsv.gz "$DL/hao/GSM5008737_RNA_3P-features.tsv.gz"
get $GEO/samples/GSM5008nnn/GSM5008737/suppl/GSM5008737_RNA_3P-barcodes.tsv.gz "$DL/hao/GSM5008737_RNA_3P-barcodes.tsv.gz"
get $GEO/series/GSE164nnn/GSE164378/suppl/GSE164378_sc.meta.data_3P.csv.gz "$DL/hao/GSE164378_sc.meta.data_3P.csv.gz" 3119866

echo "inputs complete in $DL"
