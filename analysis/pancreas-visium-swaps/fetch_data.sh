#!/usr/bin/env bash
# Download the public inputs of the pancreas-visium-swaps analysis from GEO and Zenodo. Run from the repository root:
#   bash analysis/pancreas-visium-swaps/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/pancreas-visium-swaps/fetch_data.sh    # only check that the main URLs answer
# Files land under ${BB_DATA:-data}/pancreas-visium-swaps/. Existing files are kept, so a second run downloads
# nothing. The GEO records themselves (series and sample text, file list) are re-read only when absent; delete
# data/pancreas-visium-swaps/geo/ to record today's state of the deposit again. About 190 MB in total.
set -euo pipefail
DATA="${BB_DATA:-data}"
OWN="$DATA/pancreas-visium-swaps"
CHECK_ONLY="${CHECK_ONLY:-0}"
mkdir -p "$OWN/geo" "$OWN/samples"
G=https://ftp.ncbi.nlm.nih.gov/geo
Q="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE264331"

get() {  # get <url> <destination>
  if [ "$CHECK_ONLY" = "1" ]; then
    code=$(curl -sL --retry 3 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
    case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; exit 1 ;; esac
    return
  fi
  if [ -s "$2" ]; then echo "have $2"; return; fi
  echo "fetch $1"
  curl -fsSL --retry 5 --retry-delay 10 -o "$2.part" "$1"
  mv "$2.part" "$2"
  sleep 1
}

# 1. GEO series GSE264331 (Howell et al. 2025, Scientific Data): series and sample records (titles, disease state,
#    dates) and the supplementary file list with upload dates and sizes.
get "$Q&targ=self&form=text&view=brief" "$OWN/geo/series_soft.txt"
get "$Q&targ=gsm&form=text&view=brief" "$OWN/geo/samples_soft.txt"
get "$G/series/GSE264nnn/GSE264331/suppl/filelist.txt" "$OWN/geo/filelist.txt"
# The descriptor's Zenodo record (Loupe Browser files of the same 16 sections): file names and sizes only.
get "https://zenodo.org/api/records/15177311" "$OWN/geo/zenodo_15177311.json"
[ "$CHECK_ONLY" = "1" ] && exit 0
if [ ! -f "$OWN/geo/accessed.txt" ]; then date -u +%Y-%m-%d > "$OWN/geo/accessed.txt"; fi

# 2. Per-sample files named in the file list: raw count matrix (H5), tissue positions (in-tissue mask), scale
#    factors and low-resolution image. Full-resolution images are not needed.
grep -E '^File' "$OWN/geo/filelist.txt" | cut -f2 \
  | grep -E '(raw_feature_bc_matrix\.h5|tissue_positions\.csv\.gz|scalefactors_json\.json\.gz|tissue_lowres_image\.png\.gz)$' \
  | sort | while read -r f; do
    gsm=${f%%_*}
    get "$G/samples/${gsm:0:7}nnn/$gsm/suppl/$f" "$OWN/samples/$f"
  done
