#!/usr/bin/env bash
# Download the public inputs of the paqr7-gly272arg analysis. Run from the repository root:
#   bash analysis/paqr7-gly272arg/fetch_data.sh
# Files land under ${BB_DATA:-data}/paqr7-gly272arg/. Existing files are kept, so a second run downloads nothing.
#
# Inputs (all public):
#   - Scherer et al. 2025, Nature Genetics (GCKD exome and metabolome), Supplementary Tables (MOESM4 xlsx).
#   - NHGRI-EBI GWAS Catalog release of December 8, 2026: the full association table (zip), for the Surendran et al.
#     2022 row of rs6689014 (GCST90244971). GC_LOCAL may point to a directory holding a copy.
#   - GWAS Catalog harmonized summary statistics, GRCh38 chr1:25,855,000-25,880,000: CLSA (Chen et al. 2023; nine
#     phospholipid species) and Knight ADRC (Yang et al. 2025; PI 18:0/18:2) by tabix; GeneRISK (Ottensmann et al.
#     2023; PI 18:0/18:2 and 16:0/18:2) streamed.
#   - METSIM PheWeb variant record for 1:25863026-C-T (rs6689014), and the Ensembl GRCh37 record of rs6689014.
#   fetch_regions.py does the reads. SUPP_LOCAL, INDEP_LOCAL, and METSIM_LOCAL may point to directories holding the same
#   files; SUMSTATS_SEED may point to a directory of larger regional extracts ({acc}.h.tsv.gz.tsv), which are filtered
#   to the region instead of re-read.
set -euo pipefail
DATA="${BB_DATA:-data}"
OWN="$DATA/paqr7-gly272arg"
PY="${BB_PYTHON:-python3}"
GC_URL=http://ftp.ebi.ac.uk/pub/databases/gwas/releases/2026/12/08
mkdir -p "$OWN/gwas_catalog" "$OWN/supp" "$OWN/sumstats" "$OWN/indep" "$OWN/metsim" "$OWN/ensembl"

GC_FILE=gwas-catalog-associations_ontology-annotated-full.zip
if [ -s "$OWN/gwas_catalog/$GC_FILE" ] || [ -L "$OWN/gwas_catalog/$GC_FILE" ]; then
  echo "have $OWN/gwas_catalog/$GC_FILE"
elif [ -n "${GC_LOCAL:-}" ] && [ -s "$GC_LOCAL/$GC_FILE" ]; then
  ln -s "$(readlink -f "$GC_LOCAL/$GC_FILE")" "$OWN/gwas_catalog/$GC_FILE"; echo "link $GC_FILE"
else
  curl -fL --retry 5 --retry-delay 20 -o "$OWN/gwas_catalog/$GC_FILE.part" "$GC_URL/$GC_FILE"
  mv "$OWN/gwas_catalog/$GC_FILE.part" "$OWN/gwas_catalog/$GC_FILE"
fi

seed() {  # seed SRC_FILE DEST_FILE
  [ -n "$1" ] && [ -s "$1" ] && [ ! -s "$2" ] && { cp "$1" "$2"; echo "seeded $(basename "$2")"; }
  return 0
}
seed "${SUPP_LOCAL:+$SUPP_LOCAL/41588_2024_1965_MOESM4_ESM.xlsx}" "$OWN/supp/41588_2024_1965_MOESM4_ESM.xlsx"
for a in GCST90277362 GCST90277359; do seed "${INDEP_LOCAL:+$INDEP_LOCAL/$a.region.tsv}" "$OWN/indep/$a.region.tsv"; done
seed "${METSIM_LOCAL:+$METSIM_LOCAL/metsim_1_25863026_C_T.json}" "$OWN/metsim/metsim_1_25863026_C_T.json"

"$PY" analysis/paqr7-gly272arg/fetch_regions.py "$OWN" "${SUMSTATS_SEED:-}"
echo "inputs ready under $OWN"
