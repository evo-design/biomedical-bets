#!/usr/bin/env bash
# Download every public input of the ror1-alveolar-reversal analysis. Run from the repository root:
#   bash analysis/ror1-alveolar-reversal/fetch_data.sh                 # download what is missing (about 2.2 GB)
#   CHECK_ONLY=1 bash analysis/ror1-alveolar-reversal/fetch_data.sh    # only check that every URL answers
# Files land under ${BB_DATA:-data}/ror1-alveolar-reversal/. Existing non-empty files (or links to identical copies)
# are kept, so a second run downloads nothing. All inputs are open access. The CELLxGENE Census pull (step 03) reads
# the Census release of 2025-11-08 over the network and is cached by that step, not here.
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/ror1-alveolar-reversal"
CHECK_ONLY="${CHECK_ONLY:-0}"
mkdir -p "$DL"/{gse136831,gse148487,mgi,census}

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

# --- Penkala et al. 2021 sorted mouse alveolar type 1 (Hopx reporter) and type 2 (Sftpc reporter) cells at e15.5,
#     e18.5, P4, and adult (GEO GSE148487): per-sample normalized values ---
get https://ftp.ncbi.nlm.nih.gov/geo/series/GSE148nnn/GSE148487/suppl/GSE148487_RAW.tar "$DL/gse148487/GSE148487_RAW.tar"

# --- MGI mouse-human homology classes (HOM_MouseHumanSequence.rpt, release of December 21, 2026) ---
if [ "$CHECK_ONLY" = "1" ]; then
  get https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt /dev/null
elif [ ! -s "$DL/mgi/HOM_MouseHumanSequence.rpt.gz" ]; then
  get https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt "$DL/mgi/HOM_MouseHumanSequence.rpt"
  gzip -n "$DL/mgi/HOM_MouseHumanSequence.rpt"
fi
echo "fetch done"
