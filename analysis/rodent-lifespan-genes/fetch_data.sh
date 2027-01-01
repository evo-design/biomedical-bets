#!/usr/bin/env bash
# Download the public inputs of analysis/rodent-lifespan-genes (run from the repository root).
#
# Destination: DL = ${BB_DATA:-data}/rodent-lifespan-genes/dl (see shared/paths.py). Existing non-empty files are kept,
# so a second run downloads nothing. Copies used: GEO and AnAge files of December 25-26, 2026, the supplement of Lu et
# al. 2022 of December 26, 2026, and the Upham et al. 2019 tree from GitHub. All are open access.
#
#   GSE190756_RAW.tar                    per-sample Salmon gene counts, 26 species x 6 tissues (Lu et al. 2022)  (80 MB)
#   sm/GSE190756-GPL*_series_matrix.txt.gz   sample metadata (organism, tissue), one file per platform (25 files)
#   GSE181413_RAW.tar                    blind mole rat and mouse Salmon tables from the same group; the blind mole rat
#                                        kidney, liver, lung, and skin tables are used                          (83 MB)
#   lu2022_mmc3.xlsx                     Table S2 of Lu et al. 2022 (per-gene Spearman rho, BH-adjusted p, and
#                                        phylogenetic independent contrasts per tissue)                         (7 MB)
#   anage_data.txt                       AnAge build 15 (maximum longevity and adult weight)                    (1 MB)
#   MamPhy_5911sp_NDexp_MCC.tre          Upham et al. 2019 mammal tree (node-dated, maximum clade credibility)  (4 MB)
#   GSE223748_series_matrix.txt.gz       Mammalian Methylation Consortium sample metadata, the source of lifespan or
#                                        weight for three species absent from AnAge                             (1 MB)
#
#   bash analysis/rodent-lifespan-genes/fetch_data.sh               # download what is missing
#   CHECK_ONLY=1 bash analysis/rodent-lifespan-genes/fetch_data.sh  # only check that every source answers
set -euo pipefail
DATA="${BB_DATA:-data}"
DL="$DATA/rodent-lifespan-genes/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
G1=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE190nnn/GSE190756
G2=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE181nnn/GSE181413
LU=https://ars.els-cdn.com/content/image/1-s2.0-S1550413122001383-mmc3.xlsx
ANAGE=https://genomics.senescence.info/species/dataset.zip
G3=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE223nnn/GSE223748
UPHAM=https://raw.githubusercontent.com/n8upham/MamPhy_v1/master/_DATA/MamPhy_fullPosterior_BDvr_Completed_5911sp_topoCons_NDexp_MCC_v2_target.tre
mkdir -p "$DL/sm"

get() {  # get URL DEST
  local url="$1" dest="$2" code
  if [ "$CHECK_ONLY" = "1" ]; then
    code=$(curl -sL -A 'Mozilla/5.0' --retry 3 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; return 1 ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  echo "get  $url -> $dest"
  curl -fsSL -A 'Mozilla/5.0' --retry 8 --retry-delay 15 --retry-all-errors --max-time 3600 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

get "$G1/suppl/GSE190756_RAW.tar" "$DL/GSE190756_RAW.tar"
get "$G2/suppl/GSE181413_RAW.tar" "$DL/GSE181413_RAW.tar"
get "$LU" "$DL/lu2022_mmc3.xlsx"
get "$UPHAM" "$DL/MamPhy_5911sp_NDexp_MCC.tre"
get "$G3/matrix/GSE223748_series_matrix.txt.gz" "$DL/GSE223748_series_matrix.txt.gz"
if [ "$CHECK_ONLY" = "1" ]; then
  get "$ANAGE" "$DL/anage_dataset.zip"
  get "$G1/matrix/" "$DL/sm/index.html"
  exit 0
fi
if [ ! -s "$DL/anage_data.txt" ]; then
  get "$ANAGE" "$DL/anage_dataset.zip"
  unzip -o -j "$DL/anage_dataset.zip" anage_data.txt -d "$DL"
fi
# one series matrix per platform
if [ "$(ls "$DL"/sm/GSE190756-GPL*_series_matrix.txt.gz 2>/dev/null | wc -l)" -lt 25 ]; then
  for f in $(curl -fsSL --max-time 120 "$G1/matrix/" | grep -o 'GSE190756-GPL[0-9]*_series_matrix.txt.gz' | sort -u); do
    get "$G1/matrix/$f" "$DL/sm/$f"
  done
fi
