#!/usr/bin/env bash
# Download every public input used by analysis/gallstone-gut-proteins.
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/gallstone-gut-proteins/dl
# Run from the repository root. Files that already exist and are non-empty are skipped, so a second run downloads
# nothing. Every input is open-access (summary statistics or public web APIs); none needs a login.
#
#   bash analysis/gallstone-gut-proteins/fetch_data.sh
#
# Inputs
#   GWAS Catalog bulk associations, release of 8 December 2026 (73.5 MB zip), for the genome-wide scan of loci that
#     move several plasma intestinal epithelial proteins (step 01).
#   Loya et al. 2025 reanalysis of the UKB-PPP Olink plasma proteome (47,745 people; GWAS Catalog harmonised files,
#     one per protein): rows at rs11239528, rs601338 and rs11656408 only, by remote tabix (00_fetch.py).
#   Gallstone disease at the same three variants, by remote tabix: UK Biobank whole-genome sequencing, ICD-10 K80
#     (GWAS Catalog GCST90473879) and FinnGen release R12, K11_CHOLELITH.
#   GWAS Catalog REST API v2 study records; Open Targets Platform GraphQL API (release 26.09 when fetched): credible
#     sets that contain rs11239528 and colocalisation rows of the UKB-PPP protein credible sets; GTEx Portal API v2
#     (GTEx v10) eQTL effects of rs11239528 on WASHC2C and MARCHF8. Responses are cached as JSON under $DL/api/.
#
# Needs curl, tabix (htslib; BB_TABIX to override, default: tabix next to BB_PYTHON, else PATH) and Python
# (BB_PYTHON, default python3).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/gallstone-gut-proteins/dl"
PY="${BB_PYTHON:-python3}"
A=analysis/gallstone-gut-proteins

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --retry 10 --retry-delay 20 --retry-connrefused --retry-all-errors -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# GWAS Catalog bulk release (plain HTTP; the EBI FTP host does not always answer HTTPS from compute nodes).
get "http://ftp.ebi.ac.uk/pub/databases/gwas/releases/2026/12/08/gwas-catalog-associations_ontology-annotated-full.zip" \
    "$DL/gwascat_release/gwas-catalog-associations_ontology-annotated-full.zip"

# Remote tabix extracts and web-API records.
"$PY" "$A/00_fetch.py"
echo "fetch_data.sh: done"
