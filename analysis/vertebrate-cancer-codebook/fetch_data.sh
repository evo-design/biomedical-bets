#!/usr/bin/env bash
# Download the public files used by analysis/vertebrate-cancer-codebook.
#
# Destination follows shared/paths.py: DATA = ${BB_DATA:-data}/vertebrate-cancer-codebook
#   compton/  the data release of Compton et al. 2025 (Cancer Discovery), from the authors' GitHub repository
#             zacharycompton/cancerAcrossVertebrates at its last commit (4819e09, September 4, 2024):
#               species-cancer-prevalence-data.csv                   the 327-species table
#               cleanPath.species-cancer-prevalence-data.csv         the public record-level necropsy file
#               data-description-species-cancer-prevalence-data.txt  its codebook (column legend)
#               data-description-min20-2022.05.16.txt                the same legend under its older name
#               min20Fixed516.nwk                                    the paper's phylogeny
#             plus two GitHub API answers saved at download time (repository history and issue list), which record
#             whether the codebook has been changed or questioned since release:
#               github_commits.json, github_issues.json
#   butler/   the species table deposited with Butler et al. 2025 (PNAS, "Divergent evolutionary dynamics of benign and
#             malignant tumors"), repository george-butler/divergent_evo_dynamics at commit 1486611 (July 17, 2025):
#               species_data.csv
# Run from the repository root. Files that already exist and are non-empty are kept, so a second run downloads nothing.
#   bash analysis/vertebrate-cancer-codebook/fetch_data.sh
# Files were downloaded on December 27, 2026; 01_checks.py records their SHA-256 in results/input_sha256.tsv.
set -euo pipefail
DATA="${BB_DATA:-data}/vertebrate-cancer-codebook"
GH=https://raw.githubusercontent.com/zacharycompton/cancerAcrossVertebrates/4819e0933358c5fc7eab483a0c05161ea8c074b7
BU=https://raw.githubusercontent.com/george-butler/divergent_evo_dynamics/148661152e3ff9479befee2c67f418529dd59193
API=https://api.github.com/repos/zacharycompton/cancerAcrossVertebrates

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

for f in species-cancer-prevalence-data.csv cleanPath.species-cancer-prevalence-data.csv data-description-species-cancer-prevalence-data.txt \
         data-description-min20-2022.05.16.txt min20Fixed516.nwk; do
  get "$GH/$f" "$DATA/compton/$f"
done
get "$API/commits?per_page=100" "$DATA/compton/github_commits.json"
get "$API/issues?state=all&per_page=100" "$DATA/compton/github_issues.json"
get "$BU/data/species_data.csv" "$DATA/butler/species_data.csv"
echo "fetch_data.sh done"
