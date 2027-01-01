#!/usr/bin/env bash
# Download every public input used by analysis/cpt1b-human-knockouts (run from the repository root).
#
# Destination: ${BB_DATA:-data}/cpt1b-human-knockouts/dl (see shared/paths.py). Existing non-empty files are kept,
# so a second run downloads nothing. All inputs are small public API answers (about 2 MB in total), saved as JSON:
#   gnomAD v4.1 GraphQL API: the CPT1B gene (loss-of-function variants, constraint, pext), its MANE Select transcript,
#                            and the two variants with homozygotes (22-50574334-C-T and 22-50574555-C-A)
#   gnomAD v2.1 GraphQL API: the same two variants by rsID (manual loss-of-function curation)
#   Genebass API: CPT1B pLoF burden results across UK Biobank exome phenotypes
#   IMPC Solr API: number of IMPC experiments on Cpt1b
#
#   bash analysis/cpt1b-human-knockouts/fetch_data.sh
# Set BB_PYTHON to choose the interpreter (standard library only).
set -euo pipefail
DATA="${BB_DATA:-data}"
"${BB_PYTHON:-python3}" -I analysis/cpt1b-human-knockouts/fetch_api.py "$DATA/cpt1b-human-knockouts/dl"
