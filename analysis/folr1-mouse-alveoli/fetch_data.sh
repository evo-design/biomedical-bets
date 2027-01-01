#!/usr/bin/env bash
# Download every public input of the folr1-mouse-alveoli analysis. Run from the repository root:
#   bash analysis/folr1-mouse-alveoli/fetch_data.sh                 # download what is missing (about 4.5 GB)
#   CHECK_ONLY=1 bash analysis/folr1-mouse-alveoli/fetch_data.sh    # only check that every URL answers
# Files land under ${BB_DATA:-data}/folr1-mouse-alveoli/. Existing non-empty files (or links to identical copies) are
# kept, so a second run downloads nothing. All inputs are open access. The CELLxGENE Census pull (step 03) reads the
# Census release of 2025-11-08 over the network and is cached by that step, not here.
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/folr1-mouse-alveoli"
CHECK_ONLY="${CHECK_ONLY:-0}"
mkdir -p "$DL"/{gse136831,tabula_muris,gse132040,gse53960,gtex,hpa,mgi,census}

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

# --- Tabula Muris (2018) lung, Smart-seq2 (FACS) and 10x (droplet) counts with cell annotations (figshare) ---
get https://ndownloader.figshare.com/files/10038307 "$DL/tabula_muris/FACS.zip"
get https://ndownloader.figshare.com/files/10039267 "$DL/tabula_muris/annotations_FACS.csv"
get https://ndownloader.figshare.com/files/10038310 "$DL/tabula_muris/metadata_FACS.csv"
get https://ndownloader.figshare.com/files/10038325 "$DL/tabula_muris/droplet.zip"
get https://ndownloader.figshare.com/files/10039264 "$DL/tabula_muris/annotations_droplets.csv"
get https://ndownloader.figshare.com/files/10038328 "$DL/tabula_muris/metadata_droplet.csv"

# --- Tabula Muris Senis bulk RNA-seq of mouse organs (Schaum et al. 2020, GEO GSE132040): counts and metadata ---
T=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE132nnn/GSE132040/suppl
get "$T/GSE132040_190214_A00111_0269_AHH3J3DSXX_190214_A00111_0270_BHHMFWDSXX.csv.gz" \
    "$DL/gse132040/GSE132040_190214_A00111_0269_AHH3J3DSXX_190214_A00111_0270_BHHMFWDSXX.csv.gz"
get "$T/GSE132040_MACA_Bulk_metadata.csv.gz" "$DL/gse132040/GSE132040_MACA_Bulk_metadata.csv.gz"

# --- Rat BodyMap (Yu et al. 2014, GEO GSE53960): per-sample FPKM tables of 11 organs of Fischer 344 rats ---
get https://ftp.ncbi.nlm.nih.gov/geo/series/GSE53nnn/GSE53960/suppl/GSE53960_RAW.tar "$DL/gse53960/GSE53960_RAW.tar"

# --- GTEx v8: gene TPM of every sample and the sample attributes ---
GT=https://storage.googleapis.com/adult-gtex
get "$GT/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz" \
    "$DL/gtex/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz"
get "$GT/annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt" \
    "$DL/gtex/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt"

# --- Human Protein Atlas consensus tissue RNA (nTPM; file of November 10, 2026) ---
get https://www.proteinatlas.org/download/tsv/rna_tissue_consensus.tsv.zip "$DL/hpa/rna_tissue_consensus.tsv.zip"

# --- MGI mouse-human homology classes (HOM_MouseHumanSequence.rpt, release of December 21, 2026) ---
if [ "$CHECK_ONLY" = "1" ]; then
  get https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt /dev/null
elif [ ! -s "$DL/mgi/HOM_MouseHumanSequence.rpt.gz" ]; then
  get https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt "$DL/mgi/HOM_MouseHumanSequence.rpt"
  gzip -n "$DL/mgi/HOM_MouseHumanSequence.rpt"
fi
echo "fetch done"
