#!/usr/bin/env bash
# Download every public input of the monocyte-ereg-handling analysis. Run from the repository root:
#   bash analysis/monocyte-ereg-handling/fetch_data.sh                 # download what is missing (about 33 GB)
#   CHECK_ONLY=1 bash analysis/monocyte-ereg-handling/fetch_data.sh    # only check that every URL answers
# Files land under ${BB_DATA:-data}/monocyte-ereg-handling/. Existing non-empty files are kept, so a second run downloads
# nothing. All inputs are open access (no login or data access agreement).
#
# Local copies: CXG_SNAPSHOT (default /common_datasets/external/references/cellxgene when it exists) holds CELLxGENE
# Census 2023-12-15 source h5ads named <dataset_id>.h5ad; LOCAL_CACHE (optional) may hold copies of the other files,
# laid out as in the paths below; ours were downloaded from the URLs below on December 22 and 26, 2026. Local copies are
# linked instead of downloaded.
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/monocyte-ereg-handling"
CHECK_ONLY="${CHECK_ONLY:-0}"
DEFAULT_CXG=/common_datasets/external/references/cellxgene
if [ -z "${CXG_SNAPSHOT+x}" ] && [ -d "$DEFAULT_CXG" ]; then CXG_SNAPSHOT="$DEFAULT_CXG"; fi
CXG_SNAPSHOT="${CXG_SNAPSHOT:-}"
LOCAL_CACHE="${LOCAL_CACHE:-}"
mkdir -p "$DL"/{cellxgene,haemopedia,immgen,hpa,gtex}

get() {  # get URL DEST [LOCAL_COPY]
  local url="$1" dest="$2" local_copy="${3:-}"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; exit 1 ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then return 0; fi
  if [ -n "$local_copy" ] && [ -s "$local_copy" ]; then
    ln -s "$(readlink -f "$local_copy")" "$dest"
    return 0
  fi
  echo "get  $url -> $dest"
  curl -fsSL --retry 8 --retry-delay 15 --retry-all-errors -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# --- CELLxGENE Census release 2023-12-15 source h5ads (raw counts), named by dataset id ---
#   e84f2780  human liver cell atlas, all cells (Guilliams et al. 2022)
#   53d208b0  Tabula Sapiens, all tissues
#   48b37086  Tabula Muris Senis, 10x droplet, all tissues
#   98e5ea9f  Tabula Muris Senis, Smart-seq2 (FACS), all tissues
CXG=https://cellxgene-census-public-us-west-2.s3.us-west-2.amazonaws.com/cell-census/2023-12-15/h5ads
for id in e84f2780-51e8-4cfa-8aa0-13bbfef677c7 53d208b0-2cfd-4366-9866-c3c6114081bc \
          48b37086-25f7-4ecd-be66-f5bb378e3aea 98e5ea9f-16d6-47ec-a529-686e76515e39; do
  get "$CXG/$id.h5ad" "$DL/cellxgene/$id.h5ad" "${CXG_SNAPSHOT:+$CXG_SNAPSHOT/$id.h5ad}"
done
# --- CELLxGENE Discover published dataset versions (datasets.cellxgene.cziscience.com/<version id>.h5ad) ---
#   a3f5651f  OneK1K blood mononuclear cells, 981 donors (Yazar et al. 2022), dataset 3faad104-2ab8-4434-816d-474d8d2641db
#   a4be8aed  Asian Immune Diversity Atlas, data freeze v1 (Kock et al. 2025), dataset b0e547f0-462b-4f81-b31b-5b0a5d96f537
CXV=https://datasets.cellxgene.cziscience.com
get "$CXV/a3f5651f-cd1a-4d26-8165-74964b79b4f2.h5ad" "$DL/cellxgene/a3f5651f-cd1a-4d26-8165-74964b79b4f2.h5ad" \
    "${LOCAL_CACHE:+$LOCAL_CACHE/cellxgene_onek1k_a3f5651f/a3f5651f-cd1a-4d26-8165-74964b79b4f2.h5ad}"
get "$CXV/a4be8aed-8456-4be7-9cb4-06ce76bdc0b4.h5ad" "$DL/cellxgene/a4be8aed-8456-4be7-9cb4-06ce76bdc0b4.h5ad" \
    "${LOCAL_CACHE:+$LOCAL_CACHE/cellxgene_aida_a4be8aed/a4be8aed-8456-4be7-9cb4-06ce76bdc0b4.h5ad}"

# --- Haemopedia RNA-seq (Choi et al. 2019), GEO GSE115736 (human) and GSE116177 (mouse) ---
GEO=https://ftp.ncbi.nlm.nih.gov/geo/series
HC="${LOCAL_CACHE:+$LOCAL_CACHE/geo_haemopedia_GSE116177_GSE115736}"
get "$GEO/GSE115nnn/GSE115736/suppl/GSE115736_Haemopedia-Human-RNASeq_rpkm.txt.gz" \
    "$DL/haemopedia/GSE115736_Haemopedia-Human-RNASeq_rpkm.txt.gz" "${HC:+$HC/GSE115736_Haemopedia-Human-RNASeq_rpkm.txt.gz}"
for f in GSE116177_Haemopedia-Mouse-RNASeq_tpm.txt.gz GSE116177_Haemopedia-Mouse-RNASeq_samples.txt.gz; do
  get "$GEO/GSE116nnn/GSE116177/suppl/$f" "$DL/haemopedia/$f" "${HC:+$HC/$f}"
done
# --- ImmGen ultra-low-input RNA-seq of mouse immune cells (Yoshida et al. 2019), GEO GSE109125 ---
get "$GEO/GSE109nnn/GSE109125/suppl/GSE109125_Genes_count_table.tsv.gz" "$DL/immgen/GSE109125_Genes_count_table.tsv.gz" \
    "${LOCAL_CACHE:+$LOCAL_CACHE/geo_GSE109125_immgen_uli/GSE109125_Genes_count_table.tsv.gz}"
# --- Human Protein Atlas release 26.0 immune cell tables (HPA blood atlas, Monaco et al. 2019, Schmiedel et al. 2018) ---
# The versioned address v26.proteinatlas.org keeps serving release 26.0 after later releases (server date November 10,
# 2026); our copies are byte-identical to it (digests in results/input_sha256.tsv).
HPA=https://v26.proteinatlas.org/download/tsv
get "$HPA/rna_immune_cell.tsv.zip" "$DL/hpa/rna_immune_cell.tsv.zip" "${LOCAL_CACHE:+$LOCAL_CACHE/hpa_v26/rna_immune_cell.tsv.zip}"
for f in rna_immune_cell_monaco.tsv.zip rna_immune_cell_schmiedel.tsv.zip; do
  get "$HPA/$f" "$DL/hpa/$f" "${LOCAL_CACHE:+$LOCAL_CACHE/hpa_v26_immune_datasets/$f}"
done
# --- GTEx v8 median gene TPM per tissue (whole blood is collected in PAXgene tubes, which fix RNA at the draw) ---
get https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz \
    "$DL/gtex/GTEx_v8_gene_median_tpm.gct.gz"
# --- SHA-256 digests of the bulk-expression inputs (the CELLxGENE files are pinned by dataset version id above) ---
if [ "$CHECK_ONLY" != "1" ]; then
  RES=analysis/monocyte-ereg-handling/results
  mkdir -p "$RES"
  { printf 'file\tsha256\n'
    for f in hpa/rna_immune_cell.tsv.zip hpa/rna_immune_cell_monaco.tsv.zip hpa/rna_immune_cell_schmiedel.tsv.zip \
             haemopedia/GSE115736_Haemopedia-Human-RNASeq_rpkm.txt.gz haemopedia/GSE116177_Haemopedia-Mouse-RNASeq_tpm.txt.gz \
             haemopedia/GSE116177_Haemopedia-Mouse-RNASeq_samples.txt.gz immgen/GSE109125_Genes_count_table.tsv.gz \
             gtex/GTEx_v8_gene_median_tpm.gct.gz; do
      printf '%s\t%s\n' "$f" "$(sha256sum -b "$DL/$f" | cut -d' ' -f1)"
    done; } > "$RES/input_sha256.tsv"
fi
echo "fetch done"
