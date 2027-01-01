#!/usr/bin/env bash
# Download every public input used by analysis/catsper2-splice-switch (run from the repository root).
#
# Destination: ${BB_DATA:-data}/catsper2-splice-switch/dl (see shared/paths.py). Existing non-empty files are kept, so a
# second run downloads nothing. Inputs (about 26 MB), all from public APIs (see fetch_api.py): the gnomAD v4.1 record
# of rs7169097, Ensembl REST (CATSPER2 gene model, variant, reference sequence, two proteins, EPO alignments), UniProt
# Q96P56, RefSeq NM_001282309.3, the ClinVar record of the variant,
# and Snaptron gtexv2 (GTEx v8) junctions at the CATSPER2 exon 11 acceptor with the gtexv2 sample table.
set -euo pipefail
OUT="${BB_DATA:-data}/catsper2-splice-switch/dl"
mkdir -p "$OUT"
"${BB_PYTHON:-python3}" analysis/catsper2-splice-switch/fetch_api.py "$OUT"
