#!/usr/bin/env bash
# Download every public input used by analysis/sulfated-bile-haplotype.
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/sulfated-bile-haplotype/dl
# Run from the repository root. Files that already exist and are non-empty are skipped, so a second run downloads
# nothing. Every input is open-access (summary statistics or public web APIs); none needs a login.
#
#   bash analysis/sulfated-bile-haplotype/fetch_data.sh
#
# Inputs
#   Loya et al. 2025 reanalysis of the UKB-PPP Olink plasma proteome (47,745 people; GWAS Catalog harmonised files,
#     one per protein): rows at rs11239528, rs601338 and rs11656408 only, by remote tabix (00_fetch.py).
#   Gallstone disease at the same three variants, by remote tabix: UK Biobank whole-genome sequencing, ICD-10 K80
#     (GWAS Catalog GCST90473879) and FinnGen release R12, K11_CHOLELITH.
#   Plasma and urine 3-sulfated chenodeoxycholate conjugates at the same variants, by remote tabix: Schlosser et al.
#     2023 (GCST90265282, GCST90265283, GCST90266036, GCST90266037) and Chen et al. 2023 (GCST90200242).
#   GWAS Catalog REST API v2 study records; Open Targets Platform GraphQL API (release 26.09 when fetched): credible
#     sets that contain rs11656408, colocalisation rows of the sulfated bile acid credible sets among them and of the
#     UKB-PPP EPCAM and GPA33 credible sets at 17q11.2; GTEx Portal API v2 (GTEx v8) eQTLs of rs11656408, including
#     its effects on BLMH and TMIGD1. Responses are cached as JSON under $DL/api/.
#
# Needs curl, tabix (htslib; BB_TABIX to override, default: tabix next to BB_PYTHON, else PATH) and Python
# (BB_PYTHON, default python3).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/sulfated-bile-haplotype/dl"
PY="${BB_PYTHON:-python3}"
A=analysis/sulfated-bile-haplotype

# Remote tabix extracts and web-API records.
"$PY" "$A/00_fetch.py"
echo "fetch_data.sh: done"
