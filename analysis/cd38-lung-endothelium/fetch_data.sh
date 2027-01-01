#!/usr/bin/env bash
# Download every public input of the cd38-lung-endothelium analysis. Run from the repository root:
#   bash analysis/cd38-lung-endothelium/fetch_data.sh                 # download what is missing (about 4 GB)
#   CHECK_ONLY=1 bash analysis/cd38-lung-endothelium/fetch_data.sh    # only check that every URL answers
# Files land under ${BB_DATA:-data}/cd38-lung-endothelium/. Existing non-empty files (or links to identical copies) are
# kept, so a second run downloads nothing. All inputs are open access.
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/cd38-lung-endothelium"
CHECK_ONLY="${CHECK_ONLY:-0}"
mkdir -p "$DL"/{gse136831,gse135893,tabula_muris,gse141259,gse124872,mgi}

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; exit 1 ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then return 0; fi
  echo "get  $url -> $dest"
  curl -fsSL --retry 5 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# --- Adams et al. 2020 human lung single-cell atlas (GEO GSE136831): raw UMI counts of 312,928 cells from 28 control,
#     18 COPD, and 32 IPF lungs, with the authors' cell identities ---
G=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE136nnn/GSE136831/suppl
for f in GSE136831_RawCounts_Sparse.mtx.gz GSE136831_AllCells.GeneIDs.txt.gz GSE136831_AllCells.cellBarcodes.txt.gz \
         GSE136831_AllCells.Samples.CellType.MetadataTable.txt.gz; do
  get "$G/$f" "$DL/gse136831/$f"
done

# --- Habermann et al. 2020 lung single-cell study (GEO GSE135893): raw counts and the authors' cell table ---
G=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE135nnn/GSE135893/suppl
for f in GSE135893_matrix.mtx.gz GSE135893_genes.tsv.gz GSE135893_barcodes.tsv.gz GSE135893_IPF_metadata.csv.gz; do
  get "$G/$f" "$DL/gse135893/$f"
done

# --- Tabula Muris (2018) lung, Smart-seq2 (FACS) and 10x (droplet) counts with cell annotations (figshare) ---
get https://ndownloader.figshare.com/files/10038307 "$DL/tabula_muris/FACS.zip"
get https://ndownloader.figshare.com/files/10039267 "$DL/tabula_muris/annotations_FACS.csv"
get https://ndownloader.figshare.com/files/10038310 "$DL/tabula_muris/metadata_FACS.csv"
get https://ndownloader.figshare.com/files/10038325 "$DL/tabula_muris/droplet.zip"
get https://ndownloader.figshare.com/files/10039264 "$DL/tabula_muris/annotations_droplets.csv"
get https://ndownloader.figshare.com/files/10038328 "$DL/tabula_muris/metadata_droplet.csv"

# --- Strunz et al. 2020 mouse bleomycin time course (GEO GSE141259): whole-lung and high-resolution epithelial sets ---
G=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE141nnn/GSE141259/suppl
for p in WholeLung HighResolution; do
  for x in barcodes.txt.gz cellinfo.csv.gz genes.txt.gz rawcounts.mtx.gz; do
    get "$G/GSE141259_${p}_$x" "$DL/gse141259/GSE141259_${p}_$x"
  done
done

# --- Angelidis et al. 2019 young and old mouse lungs (GEO GSE124872): single-cell counts (RData) and cell table ---
G=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE124nnn/GSE124872/suppl
get "$G/GSE124872_raw_counts_single_cell.RData.gz" "$DL/gse124872/GSE124872_raw_counts_single_cell.RData.gz"
get "$G/GSE124872_Angelidis_2018_metadata.csv.gz" "$DL/gse124872/GSE124872_Angelidis_2018_metadata.csv.gz"

# --- MGI mouse-human homology classes (HOM_MouseHumanSequence.rpt, release of December 21, 2026) ---
if [ "$CHECK_ONLY" = "1" ]; then
  get https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt /dev/null
elif [ ! -s "$DL/mgi/HOM_MouseHumanSequence.rpt.gz" ]; then
  get https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt "$DL/mgi/HOM_MouseHumanSequence.rpt"
  gzip -n "$DL/mgi/HOM_MouseHumanSequence.rpt"
fi
echo "fetch done"
