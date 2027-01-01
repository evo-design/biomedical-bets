#!/usr/bin/env bash
# Download every public input used by analysis/pmis2-frameshift-fathers (run from the repository root).
#
# Destination: ${BB_DATA:-data}/pmis2-frameshift-fathers/dl (see shared/paths.py). Existing non-empty files are kept,
# so a second run downloads nothing. Inputs (about 25 MB):
#   1000 Genomes 30x pedigree and population table (EBI)
#   Human Protein Atlas v26: tissue consensus RNA (nTPM) and single cell type RNA (nCPM)
#   fetch_api.py: gnomAD v4.1 GraphQL record of 19-35586327-CT-C; Ensembl REST transcripts, variant, reference, and EPO
#     alignment; UniProt A0A1W2PS18; remote-tabix windows of the 1000 Genomes 30x chr19 genotypes, Pan-UK Biobank
#     field 2405 (number of children fathered), and FinnGen R12 male and female infertility
set -euo pipefail
OUT="${BB_DATA:-data}/pmis2-frameshift-fathers/dl"
mkdir -p "$OUT"/{1kg,hpa}
PY="${BB_PYTHON:-python3}"

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ -s "$dest" ]; then return 0; fi
  curl -fsSL --retry 3 -o "$dest.part" "$url" && mv "$dest.part" "$dest"
}

get https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/20130606_g1k_3202_samples_ped_population.txt \
    "$OUT/1kg/20130606_g1k_3202_samples_ped_population.txt"
for f in rna_tissue_consensus.tsv.zip rna_single_cell_type.tsv.zip; do
  get https://v26.proteinatlas.org/download/tsv/$f "$OUT/hpa/$f"
done
"$PY" analysis/pmis2-frameshift-fathers/fetch_api.py "$OUT"
