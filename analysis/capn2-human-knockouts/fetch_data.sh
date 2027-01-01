#!/usr/bin/env bash
# Download every public input used by analysis/capn2-human-knockouts (run from the repository root).
#
# Destination: ${BB_DATA:-data}/capn2-human-knockouts/dl (see shared/paths.py). Existing non-empty files are kept,
# so a second run downloads nothing. Inputs (about 30 MB, mostly cached tabix indexes):
#   gnomAD v4.1 GraphQL API: the CAPN2 gene (loss-of-function variants, constraint, pext), its MANE Select transcript,
#                            and five variants (three loss-of-function variants with homozygotes, the exon 1
#                            duplication, and the missense p.Leu600Pro)
#   Genebass API: CAPN2 and LDLR pLoF burden results across UK Biobank exome phenotypes
#   FinnGen R12 PheWeb API: associations of the frameshift and of p.Leu600Pro across endpoints (p < 0.05 rows)
#   FinnGen LD API (SISu v4.2 panel): variants in LD with the frameshift
#   FinnGen R12 summary statistics (public bucket, remote tabix): the CAPN2 variants in nine cardiovascular endpoints
#                            and the +/- 1 Mb region in coronary atherosclerosis (I9_CORATHER)
#
#   bash analysis/capn2-human-knockouts/fetch_data.sh
# Set BB_PYTHON to choose the interpreter (needs pysam for the remote tabix step).
set -euo pipefail
DATA="${BB_DATA:-data}"
"${BB_PYTHON:-python3}" -I analysis/capn2-human-knockouts/fetch_api.py "$DATA/capn2-human-knockouts/dl"
