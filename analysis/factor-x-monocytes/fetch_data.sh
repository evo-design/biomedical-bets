#!/usr/bin/env bash
# Download every public input of the factor-x-monocytes analysis. Run from the repository root:
#   bash analysis/factor-x-monocytes/fetch_data.sh                 # download what is missing (about 14 GB)
#   CHECK_ONLY=1 bash analysis/factor-x-monocytes/fetch_data.sh    # only check that every URL answers
# Files land under ${BB_DATA:-data}/factor-x-monocytes/. Existing non-empty files are kept, so a second run downloads
# nothing. All inputs are open access (no login or data access agreement).
#
# Local copies: if CXG_SNAPSHOT points to a directory of CELLxGENE h5ads named <dataset_id>.h5ad, CXG_VERSIONED to a
# directory of h5ads named <dataset_id>.h5ad that hold the published versions listed below, or GEO_CACHE to a directory
# holding the GEO supplementary files under their own names, files of the expected size are linked instead of downloaded.
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/factor-x-monocytes"
CHECK_ONLY="${CHECK_ONLY:-0}"
CXG_SNAPSHOT="${CXG_SNAPSHOT:-}"
CXG_VERSIONED="${CXG_VERSIONED:-}"
GEO_CACHE="${GEO_CACHE:-}"
mkdir -p "$DL"/{cellxgene,zilionis,rcc,bulk}

get() {  # get URL DEST [LOCAL_COPY [EXPECTED_BYTES]]
  local url="$1" dest="$2" local_copy="${3:-}" bytes="${4:-}"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; exit 1 ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then return 0; fi
  if [ -n "$local_copy" ] && [ -s "$local_copy" ]; then
    if [ -z "$bytes" ] || [ "$(stat -L -c %s "$local_copy")" = "$bytes" ]; then
      ln -s "$(readlink -f "$local_copy")" "$dest"
      return 0
    fi
    echo "local copy $local_copy has an unexpected size; downloading instead" >&2
  fi
  echo "get  $url -> $dest"
  curl -fsSL --retry 5 --retry-delay 10 -o "$dest.part" "$url"
  if [ -n "$bytes" ] && [ "$(stat -c %s "$dest.part")" != "$bytes" ]; then
    echo "size mismatch for $url" >&2; exit 1
  fi
  mv "$dest.part" "$dest"
}

# --- CELLxGENE Discover h5ads (raw counts), Census release of 2023-12-15 source h5ads (named by dataset id) ---
#   8c42cfd0  human lung, 10x, Travaglini et al. 2020
#   047d57f2  mouse lung development and adult lung, 10x (Zepp et al. 2021)
#   53d208b0  Tabula Sapiens, all cells
CXG=https://cellxgene-census-public-us-west-2.s3.us-west-2.amazonaws.com/cell-census/2023-12-15/h5ads
for pair in 8c42cfd0-0b0a-46d5-910c-fc833d83c45e:588959280 047d57f2-4d14-45de-aa98-336c6f583750:744074310 \
            53d208b0-2cfd-4366-9866-c3c6114081bc:10023120417; do
  id=${pair%%:*}; bytes=${pair##*:}
  get "$CXG/$id.h5ad" "$DL/cellxgene/$id.h5ad" "$CXG_SNAPSHOT/$id.h5ad" "$bytes"
done
# Published version of one more dataset (saved under its dataset id):
#   7b6bab5a  mouse blood, heart, kidney, liver, and pancreas, normal and after myocardial infarction (version 3ae58a8e)
get https://datasets.cellxgene.cziscience.com/3ae58a8e-a64e-44b5-94c6-af55c88e02d3.h5ad \
    "$DL/cellxgene/7b6bab5a-f9c4-4a56-9ed4-3b9079b14867.h5ad" \
    "$CXG_VERSIONED/7b6bab5a-f9c4-4a56-9ed4-3b9079b14867.h5ad" 2281441207

# --- Zilionis et al. 2019, GEO GSE127465: human and mouse lung tumor and blood single-cell data (inDrop) ---
ZU=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE127nnn/GSE127465/suppl
for pair in GSE127465_gene_names_human_41861.tsv.gz:104690 GSE127465_gene_names_mouse_28205.tsv.gz:73869 \
            GSE127465_human_cell_metadata_54773x25.tsv.gz:4092351 GSE127465_mouse_cell_metadata_15939x12.tsv.gz:453068 \
            GSE127465_human_counts_normalized_54773x41861.mtx.gz:528303938 \
            GSE127465_mouse_counts_normalized_15939x28205.mtx.gz:174301312; do
  f=${pair%%:*}; bytes=${pair##*:}
  get "$ZU/$f" "$DL/zilionis/$f" "$GEO_CACHE/$f" "$bytes"
done

# --- Su et al. 2021, GEO GSE152938: renal cell carcinoma single-cell data (10x), one papillary and two clear-cell tumors ---
RU=https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM4630nnn
for pair in GSM4630027_pRCC:102166770 GSM4630028_ccRCC1:85540231 GSM4630029_ccRCC2:81248336; do
  s=${pair%%:*}; bytes=${pair##*:}; g=${s%%_*}
  get "$RU/$g/suppl/$s.tar.gz" "$DL/rcc/$s.tar.gz" "$GEO_CACHE/$s.tar.gz" "$bytes"
done

# --- Bulk RNA-seq of sorted blood and immune cells ---
#   GSE109125  ImmGen ultra-low-input RNA-seq, mouse (gene counts)
#   GSE107011  Monaco et al. 2019, human blood cell types (TPM)
#   GSE116177 / GSE115736  Haemopedia mouse and human RNA-seq (raw counts), same laboratory and pipeline
get https://ftp.ncbi.nlm.nih.gov/geo/series/GSE109nnn/GSE109125/suppl/GSE109125_Gene_count_table_GENCODE_vM25.csv.gz \
    "$DL/bulk/GSE109125_Gene_count_table_GENCODE_vM25.csv.gz" "$GEO_CACHE/GSE109125_Gene_count_table_GENCODE_vM25.csv.gz" 6303224
get https://ftp.ncbi.nlm.nih.gov/geo/series/GSE107nnn/GSE107011/suppl/GSE107011_Processed_data_TPM.txt.gz \
    "$DL/bulk/GSE107011_Processed_data_TPM.txt.gz" "$GEO_CACHE/GSE107011_Processed_data_TPM.txt.gz" 15420393
get https://ftp.ncbi.nlm.nih.gov/geo/series/GSE116nnn/GSE116177/suppl/GSE116177_Haemopedia-Mouse-RNASeq_raw.txt.gz \
    "$DL/bulk/GSE116177_Haemopedia-Mouse-RNASeq_raw.txt.gz" "$GEO_CACHE/GSE116177_Haemopedia-Mouse-RNASeq_raw.txt.gz" 4421662
get https://ftp.ncbi.nlm.nih.gov/geo/series/GSE116nnn/GSE116177/suppl/GSE116177_Haemopedia-Mouse-RNASeq_samples.txt.gz \
    "$DL/bulk/GSE116177_Haemopedia-Mouse-RNASeq_samples.txt.gz" "$GEO_CACHE/GSE116177_Haemopedia-Mouse-RNASeq_samples.txt.gz" 3658
get https://ftp.ncbi.nlm.nih.gov/geo/series/GSE115nnn/GSE115736/suppl/GSE115736_Haemopedia-Human-RNASeq_raw.txt.gz \
    "$DL/bulk/GSE115736_Haemopedia-Human-RNASeq_raw.txt.gz" "$GEO_CACHE/GSE115736_Haemopedia-Human-RNASeq_raw.txt.gz" 1437369
echo "fetch done"
