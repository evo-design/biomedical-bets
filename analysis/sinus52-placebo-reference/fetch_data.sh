#!/usr/bin/env bash
# Download the public inputs of sinus52-placebo-reference into $BB_DATA/sinus52-placebo-reference (default
# data/sinus52-placebo-reference). Existing files are kept; every file is checked against the SHA-256 of the copy
# used for the page (downloaded December 28-29, 2026; GEO series GSE267331 last updated September 2, 2024; Table E4
# served with Last-Modified September 4, 2024).
set -euo pipefail
D="${BB_DATA:-data}/sinus52-placebo-reference"
mkdir -p "$D"
get() {  # url file sha256
  if [ ! -s "$D/$2" ]; then
    echo "downloading $2"
    curl -fsSL -A "Mozilla/5.0" --retry 3 -o "$D/$2.part" "$1"
    mv "$D/$2.part" "$D/$2"
  fi
  echo "$3  $D/$2" | sha256sum -c --quiet -
}
# SINUS-52 nasal brushings, Affymetrix HG-U133 Plus 2.0 (GPL570), 172 arrays (Gayvert et al. 2024)
get https://ftp.ncbi.nlm.nih.gov/geo/series/GSE267nnn/GSE267331/matrix/GSE267331_series_matrix.txt.gz \
    GSE267331_series_matrix.txt.gz 9b91b0bc773f5435e3e1e003528331d43661a97f651a27738c462dc08897d9b9
get https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz \
    GPL570.annot.gz d7cd44352127b1e34f3a720ebea86093ef255a38f1612a85a2962b71bde8f394
# Table E4 of Gayvert et al. 2024 (J Allergy Clin Immunol 154:619-630), online supplement
get https://ars.els-cdn.com/content/image/1-s2.0-S0091674924006067-mmc5.xlsx \
    1-s2.0-S0091674924006067-mmc5.xlsx 91f8c043cef88fe870d42c197659bee0505e00e6523eb149e2240864f3cc50ff
# Nasal epithelial cells treated with IL-4, IL-13, or IFN-gamma (Giovannini-Chami et al. 2012), Affymetrix GPL6244
get https://ftp.ncbi.nlm.nih.gov/geo/series/GSE19nnn/GSE19182/matrix/GSE19182_series_matrix.txt.gz \
    GSE19182_series_matrix.txt.gz 2ad3692ec46168476edc90a568639422cc3b22828202b34a3a159c9055311db9
get https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL6nnn/GPL6244/annot/GPL6244.annot.gz \
    GPL6244.annot.gz 99ee70f87e02c75ff1c8dc57b6c40c0482c7ef2760e004301315ac34344ac6dc
echo "inputs ready in $D"
