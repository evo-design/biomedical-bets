#!/usr/bin/env bash
# Download every public input used by analysis/tumoursphere-screens.
#
# Destinations follow shared/paths.py:
#   PUBLIC = ${BB_PUBLIC:-${BB_DATA:-data}/public}   shared public resources (DepMap 24Q4, HGNC, BioGRID-ORCS bulk)
#   DL     = ${BB_DATA:-data}/tumoursphere-screens/dl  inputs specific to this bet
# Run from the repository root. Files that already exist and are non-empty are skipped, so local copies of the same
# public files can be placed there first to avoid downloading them again. All inputs are open access.
#
#   bash analysis/tumoursphere-screens/fetch_data.sh               # download what is missing
#   CHECK_ONLY=1 bash analysis/tumoursphere-screens/fetch_data.sh  # only check that every URL answers
set -euo pipefail

DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/tumoursphere-screens/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; FAILED=$((FAILED + 1)) ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# ------------------------------------------------ BioGRID-ORCS release 2.0.19 (latest release listed on 24 Dec 2026)
# Han et al. 2020 (lung): 1238 H23 2D, 1240 H23 3D, 1242 H23 3D/2D, 1243 H2009 2D, 1244 H2009 3D, 1245 H2009 3D/2D,
#   1246 H1975 2D, 1247 H1975 3D, 1248 H1975 3D/2D.  Stiff et al. 2024 (breast): 2569 HCC1395, 2570 MCF-7.
# If the extracted bulk files already exist under $PUB/data/biogrid_orcs/screens/, they are copied instead.
ORCS_TAR=https://downloads.thebiogrid.org/Download/BioGRID-ORCS/Release-Archive/BIOGRID-ORCS-2.0.19/BIOGRID-ORCS-ALL-homo_sapiens-2.0.19.screens.tar.gz
ORCS_FILES="BIOGRID-ORCS-SCREEN_INDEX-2.0.19.index.tab.txt"
for s in 1238 1240 1242 1243 1244 1245 1246 1247 1248 2569 2570; do ORCS_FILES="$ORCS_FILES BIOGRID-ORCS-SCREEN_$s-2.0.19.screen.tab.txt"; done
if [ "$CHECK_ONLY" = "1" ]; then
  get "$ORCS_TAR" "$DL/orcs/archive.tar.gz"
else
  mkdir -p "$DL/orcs"
  need_tar=0
  for f in $ORCS_FILES; do
    if [ -s "$DL/orcs/$f" ]; then echo "have $DL/orcs/$f"
    elif [ -s "$PUB/data/biogrid_orcs/screens/$f" ]; then cp "$PUB/data/biogrid_orcs/screens/$f" "$DL/orcs/$f"; echo "copy $f"
    else need_tar=1; fi
  done
  if [ "$need_tar" = "1" ]; then
    get "$ORCS_TAR" "$DL/orcs/BIOGRID-ORCS-ALL-homo_sapiens-2.0.19.screens.tar.gz"           # 0.93 GB
    for f in $ORCS_FILES; do
      [ -s "$DL/orcs/$f" ] && continue
      tar -xzf "$DL/orcs/BIOGRID-ORCS-ALL-homo_sapiens-2.0.19.screens.tar.gz" -C "$DL/orcs" --wildcards "*$f"
      found=$(find "$DL/orcs" -name "$f" -type f | head -1); [ "$found" != "$DL/orcs/$f" ] && mv "$found" "$DL/orcs/$f"
    done
  fi
fi

# ------------------------------------------------ Stiff et al. 2024, guide counts on GEO (SubSeries GSE243882)
# One raw-count table per cell line, columns T0, 2D and 3D (one sample each), plus the sample records.
GEO=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE243nnn/GSE243882/suppl
get "$GEO/GSE243882_counts_MCF-7.txt.gz" "$DL/geo/GSE243882_counts_MCF-7.txt.gz"
get "$GEO/GSE243882_counts_HCC1395.txt.gz" "$DL/geo/GSE243882_counts_HCC1395.txt.gz"
get "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE243882&targ=gsm&form=text&view=brief" \
    "$DL/geo/GSE243882_samples.txt"

# ------------------------------------------------ Stiff et al. 2024, Supplementary Data 1 (MAGeCK beta scores)
# As linked from the BioGRID-ORCS screen pages ("source supplementary file"); the same file is Communications
# Biology 42003_2024_6555_MOESM4_ESM.xlsx for doi:10.1038/s42003-024-06555-1.
get "https://orcs.thebiogrid.org/uploads/processed/6aa0324d21730/42003_2024_6555_MOESM4_ESM.xlsx" \
    "$DL/stiff2024/42003_2024_6555_MOESM4_ESM.xlsx"

# ------------------------------------------------ Hart et al. 2017 reference genes (hart-lab/bagel, pinned commit)
BAGEL=https://raw.githubusercontent.com/hart-lab/bagel/c6af2172f7cdec2344cccca9e5ae5eae79b2703a
get "$BAGEL/CEGv2.txt" "$DL/hart/CEGv2.txt"
get "$BAGEL/NEGv1.txt" "$DL/hart/NEGv1.txt"

# ------------------------------------------------ DepMap Public 24Q4 Chronos gene effect (figshare article 27993248)
get "https://ndownloader.figshare.com/files/51064667" "$PUB/data/depmap_24q4/CRISPRGeneEffect.csv"   # 0.43 GB

# ------------------------------------------------ HGNC complete set (symbol -> Entrez for the GeCKO v2 gene names)
# Served as the current release; the copy analyzed was downloaded on 22 Dec 2026 (SHA-256 in README.md).
get "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt" \
    "$PUB/data/hgnc/hgnc_complete_set.tsv"

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) did not answer" >&2; exit 1; fi
echo "done"
