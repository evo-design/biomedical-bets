#!/usr/bin/env bash
# Download every public input used by analysis/fam117b-cystatin-c (about 340 MB, most of it the eQTLGen file).
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/fam117b-cystatin-c/dl
# Run from the repository root. Files that already exist and are non-empty are kept, so a second run downloads nothing.
# All inputs are public; none needs a login or a data access agreement.
#
#   bash analysis/fam117b-cystatin-c/fetch_data.sh
#
# Sources (URLs in 00_fetch.py):
#   Pan-UK Biobank summary statistics and phenotype manifest   https://pan-ukb-us-east-1.s3.amazonaws.com/ (remote tabix)
#   eQTLGen cis-eQTL results, 2019-12-11 release               https://download.gcc.rug.nl/downloads/eqtlgen/cis-eqtl/
#   Akbari et al. 2023 and Loya et al. 2025 summary statistics http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/ (remote tabix)
#   GWAS Catalog study metadata                                https://www.ebi.ac.uk/gwas/rest/api/v2/studies/
#   FinnGen release 12 summary statistics and manifest         https://storage.googleapis.com/finngen-public-data-r12/
#   BloodVariome supplementary tables (Europe PMC PPR1217052)  https://www.ebi.ac.uk/europepmc/webservices/rest/PPR1217052/supplementaryFiles
#
# Needs Python 3 with pysam for the remote tabix steps (BB_PYTHON, default python3).
set -euo pipefail
"${BB_PYTHON:-python3}" analysis/fam117b-cystatin-c/00_fetch.py
echo "fetch_data.sh: done"
