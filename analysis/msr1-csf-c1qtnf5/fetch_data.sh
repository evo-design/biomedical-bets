#!/usr/bin/env bash
# Download every public input used by analysis/msr1-csf-c1qtnf5 (run from the repository root).
#
# Destination: DL = ${BB_DATA:-data}/msr1-csf-c1qtnf5/dl (see shared/paths.py). Files that already exist and are
# non-empty are kept, so a second run downloads nothing. All inputs are open access (no login, no data access
# agreement). The analysis used copies read on December 29, 2026.
#
#   bash analysis/msr1-csf-c1qtnf5/fetch_data.sh static   # GWAS Catalog release files (about 210 MB)
#   bash analysis/msr1-csf-c1qtnf5/fetch_data.sh rows     # summary-statistics windows listed in results/requests.tsv
#   CHECK_ONLY=1 bash analysis/msr1-csf-c1qtnf5/fetch_data.sh static   # only check that each source answers
#
# Sources
#  1. NHGRI-EBI GWAS Catalog release of December 8, 2026: the study table (accession, trait, publication, summary-
#     statistics folder) and every curated association (top hits). Used to find the studies of three publications:
#     UK Biobank Pharma Proteomics Project plasma Olink, reanalyzed by Loya et al. 2025 (PubMed 39789286, 2,923
#     proteins among 3,049 studies, n up to 47,745); cerebrospinal fluid (CSF) Olink Explore HT, Western et al. 2026 (PubMed 42054495);
#     CSF SomaScan, Western et al. 2024 (PubMed 39528825); and the curated Fenland SomaScan plasma rows of Pietzner
#     et al. 2021 (PubMed 34648354).
#  2. GWAS Catalog harmonised summary statistics: the MSR1 region (GRCh38 chr8:16,050,000-16,340,000) of each study in
#     results/requests.tsv (33 files), read by remote tabix (fetch_rows.py; about 2 minutes).
# Needs curl, the tabix command (htslib; BB_TABIX to override), and Python (BB_PYTHON, default python3).
set -euo pipefail

S=msr1-csf-c1qtnf5
A=analysis/$S
DATA="${BB_DATA:-data}"
ROOT="$(pwd)"
DL="$DATA/$S/dl"
case "$DL" in /*) ;; *) DL="$ROOT/$DL" ;; esac
PY="${BB_PYTHON:-python3}"
TABIX="${BB_TABIX:-tabix}"
CHECK_ONLY="${CHECK_ONLY:-0}"
STAGE="${1:-static}"
REL=http://ftp.ebi.ac.uk/pub/databases/gwas/releases/2026/12/08
mkdir -p "$DL/gwascat" "$DL/rows"

check() {
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; exit 1 ;; esac
}

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  echo "get  $url -> $dest"
  curl -fsSL --retry 8 --retry-delay 15 --retry-all-errors --max-time 3600 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

case "$STAGE" in
  static)
    get "$REL/gwas-catalog-download-studies-v1.0.3.1.tsv" "$DL/gwascat/gwas-catalog-download-studies-v1.0.3.1.tsv"
    get "$REL/gwas-catalog-associations_ontology-annotated-full.zip" \
        "$DL/gwascat/gwas-catalog-associations_ontology-annotated-full.zip"
    ;;
  rows)
    [ -s "$A/results/requests.tsv" ] || { echo "run 01_sets.py first (results/requests.tsv missing)" >&2; exit 1; }
    if [ "$CHECK_ONLY" = "1" ]; then exit 0; fi
    (cd /tmp && "$PY" -I "$ROOT/$A/fetch_rows.py" "$ROOT/$A/results/requests.tsv" "$DL/rows" "$(command -v "$TABIX")" 4)
    ;;
  *) echo "usage: $0 [static|rows]" >&2; exit 2 ;;
esac
