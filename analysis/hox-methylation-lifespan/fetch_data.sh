#!/usr/bin/env bash
# Download the public inputs of analysis/hox-methylation-lifespan (run from the repository root).
#
# Destination: DL = ${BB_DATA:-data}/hox-methylation-lifespan/dl (see shared/paths.py). Existing non-empty files are
# kept, so a second run downloads nothing. Copies used: GEO files of December 25, 2026; GitHub and HGNC files of
# December 18-26, 2026. All are open access.
#
#   GSE223748_series_matrix.txt.gz       Mammalian Methylation Consortium sample metadata (species, tissue, age,
#                                        maximum lifespan, adult weight, interventions)                   (0.6 MB)
#   GSE223748_datBetaNormalized.csv.gz   normalized beta values, 37,554 CpGs x 15,043 arrays                (4.5 GB)
#   MamPhy_5911sp_NDexp_MCC.tre          Upham et al. 2019 mammal tree (node-dated, maximum clade credibility) (4 MB)
#   taxonomy_mamPhy_5911species.csv      taxonomy of the tree's 5,911 species (orders, higher groups)       (1 MB)
#   Homo_sapiens.hg38.HorvathMammalMethylChip40.v1.csv.gz
#                                        consortium annotation of each array CpG to its nearest human gene (gzip of the published CSV)
#   hgnc_complete_set.txt.gz             HGNC gene groups (the "HOXL subclass homeoboxes" group)           (4 MB)
#
#   bash analysis/hox-methylation-lifespan/fetch_data.sh               # download what is missing
#   CHECK_ONLY=1 bash analysis/hox-methylation-lifespan/fetch_data.sh  # only check that every source answers
set -euo pipefail
DATA="${BB_DATA:-data}"
DL="$DATA/hox-methylation-lifespan/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
GEO=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE223nnn/GSE223748
UPHAM=https://raw.githubusercontent.com/n8upham/MamPhy_v1/master/_DATA
MMC="https://raw.githubusercontent.com/shorvath/MammalianMethylationConsortium/main/Annotations,%20Amin%20Haghani/Mammals"
HGNC=https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt
mkdir -p "$DL"

get() {  # get URL DEST [gzip]: download (and gzip the published plain file when asked)
  local url="$1" dest="$2" gz="${3:-}" code
  if [ "$CHECK_ONLY" = "1" ]; then
    code=$(curl -sL --retry 3 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; return 1 ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  echo "get  $url -> $dest"
  if [ "$gz" = "gzip" ]; then
    curl -fsSL --retry 8 --retry-delay 15 --retry-all-errors --max-time 7200 "$url" | gzip -c > "$dest.part"
  else
    curl -fsSL --retry 8 --retry-delay 15 --retry-all-errors --max-time 7200 -o "$dest.part" "$url"
  fi
  mv "$dest.part" "$dest"
}

get "$GEO/matrix/GSE223748_series_matrix.txt.gz" "$DL/GSE223748_series_matrix.txt.gz"
get "$GEO/suppl/GSE223748_datBetaNormalized.csv.gz" "$DL/GSE223748_datBetaNormalized.csv.gz"
get "$UPHAM/MamPhy_fullPosterior_BDvr_Completed_5911sp_topoCons_NDexp_MCC_v2_target.tre" "$DL/MamPhy_5911sp_NDexp_MCC.tre"
get "$UPHAM/taxonomy_mamPhy_5911species_toPublish.csv" "$DL/taxonomy_mamPhy_5911species.csv"
get "$MMC/Homo_sapiens.hg38.HorvathMammalMethylChip40.v1.csv" "$DL/Homo_sapiens.hg38.HorvathMammalMethylChip40.v1.csv.gz" gzip
get "$HGNC" "$DL/hgnc_complete_set.txt.gz" gzip
