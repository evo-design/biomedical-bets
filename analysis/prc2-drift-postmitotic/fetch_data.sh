#!/usr/bin/env bash
# Download every public input used by analysis/prc2-drift-postmitotic.
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/prc2-drift-postmitotic/dl
# Run from the repository root. Files that already exist and are non-empty are kept, so a second run downloads
# nothing. About 4.5 GB (almost all of it the beta matrix).
#
#   bash analysis/prc2-drift-postmitotic/fetch_data.sh
#
# Sources
#   GEO GSE223748 (Mammalian Methylation Consortium; HorvathMammalMethylChip40): normalized beta values and the
#     series matrix with sample characteristics (species, tissue, age, lifespan, intervention)
#   Mammalian Methylation Consortium GitHub (shorvath/MammalianMethylationConsortium): hg19 chromatin-state annotation
#     of the array probes (Ernst lab, v3) and the AnAge table of the universal pan-mammalian clock (anage49.csv)
#   Upham et al. 2019 mammal phylogeny (n8upham/MamPhy_v1): 5,911-species node-dated MCC tree
set -euo pipefail
DL="${BB_DATA:-data}/prc2-drift-postmitotic/dl"
mkdir -p "$DL"
get() {  # url, output file name
  local url="$1" out="$DL/$2"
  if [ -s "$out" ]; then echo "have $2"; return 0; fi
  echo "downloading $2"
  curl -sS -L --fail --retry 5 --retry-delay 10 -o "$out.part" "$url"
  mv "$out.part" "$out"
}
G=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE223nnn/GSE223748
get "$G/suppl/GSE223748_datBetaNormalized.csv.gz" GSE223748_datBetaNormalized.csv.gz
get "$G/matrix/GSE223748_series_matrix.txt.gz" GSE223748_series_matrix.txt.gz
M=https://raw.githubusercontent.com/shorvath/MammalianMethylationConsortium/main
get "$M/Comparative%20genomics%20and%20chromatin%20state%20annotations%2C%20Ernst%20lab/hg19_annotErnstLab_v3.csv.gz" hg19_annotErnstLab_v3.csv.gz
get "$M/UniversalPanMammalianClock/ClockParameters/anage49.csv" anage49.csv
T=MamPhy_fullPosterior_BDvr_Completed_5911sp_topoCons_NDexp_MCC_v2_target.tre
get "https://raw.githubusercontent.com/n8upham/MamPhy_v1/master/_DATA/$T" "$T"
# The GitHub branches are not pinned to a commit, so check the copies against the ones used for the page (downloaded
# December 25, 2026) and stop if an upstream file has changed.
(cd "$DL" && sha256sum -c --quiet - <<SUMS
74233745c9f211c3e915ec9906021d9076caff02388aa6092863332aac39736d  anage49.csv
11acbf6cb980a3f875376819c2d2c95a9cbd6fdfa38c682376c47e02873bd207  hg19_annotErnstLab_v3.csv.gz
480017aa53a786858d455c5881db7f2d1eeea9f8a174d7e4ff498a1c55745d3f  $T
SUMS
) || { echo "fetch_data.sh: a GitHub input differs from the copy used for the page (see README)" >&2; exit 1; }
echo "fetch_data.sh: done"
