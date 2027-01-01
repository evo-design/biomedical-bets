#!/usr/bin/env bash
# Download every public input used by analysis/cd80-myeloid-3p21.
#
# Destination: DL = ${BB_DATA:-data}/cd80-myeloid-3p21/dl (see shared/paths.py). Run from the repository root. Files
# that already exist and are non-empty are kept, so a second run downloads nothing. All inputs are open access and need
# no login. Retrieved December 29 to 31, 2026.
#
#   bash analysis/cd80-myeloid-3p21/fetch_data.sh
#
# Sources:
#   1. Orru et al. 2020 (Nature Genetics) flow-cytometry immune traits, SardiNIA cohort. 00_orru_traits.py downloads
#      the study's Supplementary Tables (41588_2020_684_MOESM3_ESM.xlsx, from static-content.springer.com) and writes
#      the trait set (results/orru_traits.tsv: every myeloid surface-level trait, by the rule in that script) and the
#      antibody panels (results/orru_antibodies.tsv). 00_fetch_orru.py then reads the GRCh37 summary statistics of each
#      trait on the GWAS Catalog FTP (http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/). The files have no
#      tabix index, so it finds the rs758800 row (GRCh37 3:52,529,266) of each file by binary search over HTTP range
#      requests.
#   2. BloodVariome supplementary tables (Lopez de Lapuente Portilla et al. 2026, bioRxiv 10.64898/2026.03.30.715213),
#      Europe PMC preprint PPR1217052: https://www.ebi.ac.uk/europepmc/webservices/rest/PPR1217052/supplementaryFiles
#   3. UK Biobank Pharma Proteomics Project plasma CD80 (Olink; GWAS Catalog GCST90468650, harmonised GRCh38 file),
#      the rs758800 row by remote tabix.
#   4. eQTLGen phase I cis-eQTLs, release 2019-12-11 (FDR < 0.05 file,
#      https://download.gcc.rug.nl/downloads/eqtlgen/cis-eqtl/), rows for rs758800.
#   5. Open Targets Platform release 26.12 bulk tables (credible_set_variant, credible_set, study, target;
#      https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output/), filtered to the credible sets that
#      contain rs758800 by 00_fetch_ot.py. This step downloads about 4.8 GB (each file is filtered and deleted), so
#      ot.sbatch runs it on the cluster; set OT_MIRROR to read a local copy of the release's output/ folder instead.
#
# Needs Python 3 with requests, openpyxl, pandas, pysam, and pyarrow (BB_PYTHON, default python3).
set -euo pipefail
A=analysis/cd80-myeloid-3p21
DL="${BB_DATA:-data}/cd80-myeloid-3p21/dl"
PY="${BB_PYTHON:-python3}"
mkdir -p "$DL/orru"
"$PY" "$A/00_orru_traits.py"
"$PY" "$A/00_fetch_orru.py" "$A/results/orru_traits.tsv" "$DL/orru" 3 52529266 52529266 rs758800
"$PY" "$A/00_fetch_other.py"
"$PY" "$A/00_fetch_ot.py"
echo "fetch_data.sh: done"
