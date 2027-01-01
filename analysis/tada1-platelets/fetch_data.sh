#!/usr/bin/env bash
# Download every public input used by analysis/tada1-platelets.
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/tada1-platelets/dl
# Run from the repository root. Files that already exist and are non-empty are skipped, so a second run downloads
# nothing. All inputs are public summary statistics or annotations served by public web APIs or a public bucket;
# none needs a login or a data access agreement. About 25 MB in total (most of it the All of Us gene PheWAS).
#
#   bash analysis/tada1-platelets/fetch_data.sh
#
# Sources (see 00_fetch.py for every URL):
#   Genebass browser API (UK Biobank 394,841 exomes)    https://main.genebass.org/api/...
#   gnomAD GraphQL API (gnomAD v4, dataset gnomad_r4)   https://gnomad.broadinstitute.org/api
#   FinnGen R12 platelet count summary statistics       https://storage.googleapis.com/finngen-public-data-r12/
#                                                        lab_values/summary_stats/finngen_R12_3007461.gz (remote tabix)
#   IMPC statistical results (EBI SOLR)                  https://www.ebi.ac.uk/mi/impc/solr/statistical-result/
#   Ensembl REST (transcript ENST00000367874)            https://rest.ensembl.org/lookup/id/...
#   All of Us "All by All" public browser API            https://allbyall.researchallofus.org/api/...
#     (public summary statistics, All of Us Curated Data Repository version 8; no individual-level data)
#
# Needs Python 3 (standard library only; BB_PYTHON, default python3) and htslib tabix with remote (https) support
# (TABIX, default tabix).
set -euo pipefail
A=analysis/tada1-platelets
PY="${BB_PYTHON:-python3}"
"$PY" "$A/00_fetch.py"
echo "fetch_data.sh: done"
