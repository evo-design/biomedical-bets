#!/usr/bin/env bash
# Download the public files used by analysis/il1a-rodent-liver.
#
# Destination follows shared/paths.py: DATA = ${BB_DATA:-data}/il1a-rodent-liver
#   arrayexpress/  Cardoso-Moreira et al. 2019 organ-development RPKM tables for human (E-MTAB-6814), rhesus macaque
#                  (E-MTAB-6813), mouse (E-MTAB-6798), rat (E-MTAB-6811), rabbit (E-MTAB-6782), and opossum (E-MTAB-6833)
#   gtex/          GTEx v8 per-sample TPM of IL1A in liver, lung, spleen, and skin (GTEx Portal API)
#   geo/GSE132040/ Tabula Muris Senis bulk RNA-seq counts and sample metadata (17 mouse organs, 1 to 27 months)
#   geo/GSE53960/  rat BodyMap per-sample FPKM tables (GEO archive) and series matrix
#   ucsc/          mm10 RefSeq gene models (exon lengths for mouse TPM)
#   cellxgene/     single-cell h5ad files from CELLxGENE Discover: Tabula Muris Senis liver (10x and Smart-seq2), the
#                  integrated healthy human liver map (single cells and nuclei, caudate lobe), and the human liver
#                  dataset of the liver cell atlas (all cells); about 2 GB
#
# Run from the repository root. Files that already exist and are non-empty are skipped.
#   bash analysis/il1a-rodent-liver/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/il1a-rodent-liver/fetch_data.sh   # only check that each URL answers
#
# CELLxGENE serves each dataset version at its own URL; the versions used are those current on December 27, 2026.
# 01_bulk.py writes the SHA-256 of every input to results/input_sha256.tsv.
set -euo pipefail
DATA="${BB_DATA:-data}/il1a-rodent-liver"
CHECK_ONLY="${CHECK_ONLY:-0}"
UA="generic-research-client/1.0 (curl)"
GEO=https://ftp.ncbi.nlm.nih.gov/geo
AE=https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-
CX=https://datasets.cellxgene.cziscience.com

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL -A "$UA" --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2 ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL -A "$UA" --retry 5 --retry-delay 10 --retry-all-errors -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
  sleep 1
}

# Cardoso-Moreira et al. 2019
get "$AE/814/E-MTAB-6814/Files/Human.RPKM.txt" "$DATA/arrayexpress/Human.RPKM.txt"
get "$AE/813/E-MTAB-6813/Files/Rhesus.RPKM.txt" "$DATA/arrayexpress/Rhesus.RPKM.txt"
get "$AE/798/E-MTAB-6798/Files/Mouse.RPKM.txt" "$DATA/arrayexpress/Mouse.RPKM.txt"
get "$AE/811/E-MTAB-6811/Files/Rat.RPKM.txt" "$DATA/arrayexpress/Rat.RPKM.txt"
get "$AE/782/E-MTAB-6782/Files/Rabbit.RPKM.txt" "$DATA/arrayexpress/Rabbit.RPKM.txt"
get "$AE/833/E-MTAB-6833/Files/Opossum.RPKM.txt" "$DATA/arrayexpress/Opossum.RPKM.txt"

# GTEx v8 liver, IL1A (GENCODE v26 ENSG00000115008.5)
get "https://gtexportal.org/api/v2/expression/geneExpression?gencodeId=ENSG00000115008.5&tissueSiteDetailId=Liver&datasetId=gtex_v8" \
    "$DATA/gtex/gtex_v8_liver_IL1A.json"
# GTEx v8 lung, spleen, and skin (two sites), IL1A: the organ comparison in 01_bulk.py
for t in Lung Spleen Skin_Sun_Exposed_Lower_leg Skin_Not_Sun_Exposed_Suprapubic; do
  get "https://gtexportal.org/api/v2/expression/geneExpression?gencodeId=ENSG00000115008.5&tissueSiteDetailId=$t&datasetId=gtex_v8" \
      "$DATA/gtex/gtex_v8_${t}_IL1A.json"
done

# Tabula Muris Senis bulk (GSE132040) and mm10 RefSeq gene models
get "$GEO/series/GSE132nnn/GSE132040/suppl/GSE132040_190214_A00111_0269_AHH3J3DSXX_190214_A00111_0270_BHHMFWDSXX.csv.gz" \
    "$DATA/geo/GSE132040/GSE132040_190214_A00111_0269_AHH3J3DSXX_190214_A00111_0270_BHHMFWDSXX.csv.gz"
get "$GEO/series/GSE132nnn/GSE132040/suppl/GSE132040_MACA_Bulk_metadata.csv.gz" "$DATA/geo/GSE132040/GSE132040_MACA_Bulk_metadata.csv.gz"
get "https://hgdownload.soe.ucsc.edu/goldenPath/mm10/database/refGene.txt.gz" "$DATA/ucsc/mm10_refGene.txt.gz"

# Rat BodyMap (GSE53960)
get "$GEO/series/GSE53nnn/GSE53960/suppl/GSE53960_RAW.tar" "$DATA/geo/GSE53960/GSE53960_RAW.tar"
get "$GEO/series/GSE53nnn/GSE53960/matrix/GSE53960_series_matrix.txt.gz" "$DATA/geo/GSE53960/GSE53960_series_matrix.txt.gz"

# Single-cell data (CELLxGENE Discover dataset versions)
get "$CX/7d2b585b-81bb-4520-a4ba-0eeeeee3bb8d.h5ad" "$DATA/cellxgene/tms_liver_10x.h5ad"
get "$CX/031294f4-aaa7-4342-9086-02aa47e7e29b.h5ad" "$DATA/cellxgene/tms_liver_smartseq2.h5ad"
get "$CX/135bdd30-d055-48fc-9578-6fe3a6df3c18.h5ad" "$DATA/cellxgene/human_liver_integrated.h5ad"
get "$CX/a2ebec68-7e59-4c44-a88f-c9ef87139d2e.h5ad" "$DATA/cellxgene/human_liver_atlas_all_cells.h5ad"
echo "fetch_data.sh done"
