#!/usr/bin/env bash
# Download every public input used by analysis/fbxw8-human-knockouts (run from the repository root).
#
# Destination: ${BB_DATA:-data}/fbxw8-human-knockouts/dl (see shared/paths.py). Existing non-empty files are kept,
# so a second run downloads nothing. All inputs are small public API answers (about 4 MB in total), saved as JSON:
#   gnomAD v4.1 GraphQL API: the variant 12-117010390-CGT-C and the FBXW8 gene's variants and constraint
#   All of Us public data browser API: variant details for the same variant
#   FinnGen R12 PheWeb API: variant annotation (allele and homozygote counts)
#   Genebass API: FBXW8 pLoF burden results across UK Biobank exome phenotypes
#   IMPC Solr API: viability (IMPC_VIA) records for Fbxw8
#   Ensembl REST: FBXW8 gene lookup with transcripts and exons
#
#   bash analysis/fbxw8-human-knockouts/fetch_data.sh
# Set BB_PYTHON to choose the interpreter (standard library only).
set -euo pipefail
DATA="${BB_DATA:-data}"
"${BB_PYTHON:-python3}" -I analysis/fbxw8-human-knockouts/fetch_api.py "$DATA/fbxw8-human-knockouts/dl"

# md5 sums of the API answers behind the published numbers (fetched 2026-12-27). A mismatch prints a warning: the
# APIs serve their current release, so a later download may differ from the one used.
DL="$DATA/fbxw8-human-knockouts/dl"
while read -r sum name; do
  got=$(md5sum "$DL/$name" | cut -d' ' -f1)
  [ "$got" = "$sum" ] || echo "WARNING: md5 of $DL/$name is $got, expected $sum (file differs from the one used)" >&2
done <<'MD5'
b065bb94b51ea110ddf466956a1c9dc1 allofus_variant.json
55b0b32be13111eaceb49572d4478feb ensembl_fbxw8_lookup.json
215d95ea212b06997ac8333c1abc48a1 finngen_r12_variant.json
9beb19f1701ac2e49393404782ece384 genebass_fbxw8_plof.json
2dd1c89be15c6fa32a1a74dc6a61a8a1 gnomad_r4_fbxw8_gene.json
d05ef91d71cd2047d4ecb520e3df84a6 gnomad_r4_variant.json
45df901f7e09afad4efb66b8c258f30f impc_fbxw8_viability.json
MD5
