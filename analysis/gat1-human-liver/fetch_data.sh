#!/usr/bin/env bash
# Download the public inputs of the gat1-human-liver analysis. Run from the repository root:
#   bash analysis/gat1-human-liver/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/gat1-human-liver/fetch_data.sh    # only check that every URL answers
# Files land under ${BB_DATA:-data}/gat1-human-liver/. Existing files (or links to cached copies of the same public
# files) are kept, so a second run downloads nothing. All inputs are open access.
# CELLxGENE: if CXG_SNAPSHOT (default /common_datasets/external/references/cellxgene when it exists) holds the
# CELLxGENE Census 2023-12-15 source h5ads named <dataset_id>.h5ad, files of the expected byte count are linked
# instead of downloaded.
set -euo pipefail
DATA="${BB_DATA:-data}"
OWN="$DATA/gat1-human-liver"
CHECK_ONLY="${CHECK_ONLY:-0}"
DEFAULT_CXG=/common_datasets/external/references/cellxgene
CXG_SNAPSHOT="${CXG_SNAPSHOT:-$([ -d "$DEFAULT_CXG" ] && echo "$DEFAULT_CXG" || true)}"
mkdir -p "$OWN"/{cm/E-MTAB-6814,cm/E-MTAB-6813,cm/E-MTAB-6798,cm/E-MTAB-6811,cm/E-MTAB-6782,cm/E-MTAB-6833,gtex,tms_bulk,rat_bodymap,hpa,expression_atlas,cellxgene}

get() {  # get <url> <destination> [local copy] [expected bytes]
  local url="$1" dest="$2" local_copy="${3:-}" bytes="${4:-}"
  if [ "$CHECK_ONLY" = "1" ]; then
    code=$(curl -sL --retry 3 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; exit 1 ;; esac
    return
  fi
  if [ -s "$dest" ]; then echo "have $dest"; return; fi
  if [ -n "$local_copy" ] && [ -s "$local_copy" ] && { [ -z "$bytes" ] || [ "$(stat -L -c %s "$local_copy")" = "$bytes" ]; }; then
    ln -s "$(readlink -f "$local_copy")" "$dest"; echo "link $dest"; return
  fi
  echo "fetch $url"
  curl -fL --retry 5 --retry-delay 10 -o "$dest.part" "$url"
  if [ -n "$bytes" ] && [ "$(stat -c %s "$dest.part")" != "$bytes" ]; then echo "size mismatch for $url" >&2; exit 1; fi
  mv "$dest.part" "$dest"
}

# --- Cardoso-Moreira et al. 2019 developmental series: RPKM tables of seven organs across development ---
EBI=https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-
get "$EBI/814/E-MTAB-6814/Files/Human.RPKM.txt" "$OWN/cm/E-MTAB-6814/Human.RPKM.txt"
get "$EBI/813/E-MTAB-6813/Files/Rhesus.RPKM.txt" "$OWN/cm/E-MTAB-6813/Rhesus.RPKM.txt"
get "$EBI/798/E-MTAB-6798/Files/Mouse.RPKM.txt" "$OWN/cm/E-MTAB-6798/Mouse.RPKM.txt"
get "$EBI/811/E-MTAB-6811/Files/Rat.RPKM.txt" "$OWN/cm/E-MTAB-6811/Rat.RPKM.txt"
get "$EBI/782/E-MTAB-6782/Files/Rabbit.RPKM.txt" "$OWN/cm/E-MTAB-6782/Rabbit.RPKM.txt"
get "$EBI/833/E-MTAB-6833/Files/Opossum.RPKM.txt" "$OWN/cm/E-MTAB-6833/Opossum.RPKM.txt"

# --- GTEx v8: median gene TPM per tissue (GTEx portal) ---
GT=https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq
get "$GT/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz" \
    "$OWN/gtex/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz"
if [ "$CHECK_ONLY" != "1" ]; then
  gzip -t "$OWN/gtex/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz" \
    || { echo "not a gzip file: GTEx median table (delete it and re-run)" >&2; exit 1; }
fi

# --- Tabula Muris Senis bulk RNA-seq (GEO GSE132040): gene counts and sample metadata ---
GEO=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE132nnn/GSE132040/suppl
F=GSE132040_190214_A00111_0269_AHH3J3DSXX_190214_A00111_0270_BHHMFWDSXX.csv.gz
get "$GEO/$F" "$OWN/tms_bulk/$F"
get "$GEO/GSE132040_MACA_Bulk_metadata.csv.gz" "$OWN/tms_bulk/GSE132040_MACA_Bulk_metadata.csv.gz"

# --- Rat BodyMap (GEO GSE53960): per-sample FPKM tables of 11 organs at four ages (read inside the tar) ---
get https://ftp.ncbi.nlm.nih.gov/geo/series/GSE53nnn/GSE53960/suppl/GSE53960_RAW.tar "$OWN/rat_bodymap/GSE53960_RAW.tar"

# --- Human Protein Atlas release 26 (versioned archive host) ---
for f in rna_tissue_consensus rna_tissue_hpa rna_tissue_gtex rna_single_cell_type normal_ihc_data; do
  get "https://v26.proteinatlas.org/download/tsv/$f.tsv.zip" "$OWN/hpa/$f.tsv.zip"
done

# --- Merkin et al. 2012 (GEO GSE41637) as reprocessed by Expression Atlas: cow, rhesus, rat and mouse tissue TPM ---
EA=https://ftp.ebi.ac.uk/pub/databases/microarray/data/atlas/experiments
for e in E-MTAB-2798 E-MTAB-2799 E-MTAB-2800 E-MTAB-2801; do
  get "$EA/$e/$e-tpms.tsv" "$OWN/expression_atlas/$e-tpms.tsv"
  get "$EA/$e/$e-configuration.xml" "$OWN/expression_atlas/$e-configuration.xml"
done

# --- CELLxGENE Census 2023-12-15 source h5ads (liver single-cell data; dataset identifier and byte count) ---
#   4546e757  Tabula Muris Senis, liver, Smart-seq2 (mouse)
#   6202a243  Tabula Muris Senis, liver, 10x droplets (mouse)
#   ddb22b3d  Andrews et al. 2022, healthy human liver, single cells and single nuclei
#   e84f2780  Guilliams et al. 2022, human liver (single nuclei and cells)
#   53d208b0  Tabula Sapiens, all cells (release 1; only liver cells are used)
CENSUS=https://cellxgene-census-public-us-west-2.s3.us-west-2.amazonaws.com/cell-census/2023-12-15/h5ads
while read -r ds bytes; do
  get "$CENSUS/$ds.h5ad" "$OWN/cellxgene/$ds.h5ad" "${CXG_SNAPSHOT:+$CXG_SNAPSHOT/$ds.h5ad}" "$bytes"
done <<'EOF'
4546e757-34d0-4d17-be06-538318925fcd 69487911
6202a243-b713-4e12-9ced-c387f8483dea 133771886
ddb22b3d-a75c-4dd1-9730-dff7fc8ca530 693198262
e84f2780-51e8-4cfa-8aa0-13bbfef677c7 1022507135
53d208b0-2cfd-4366-9866-c3c6114081bc 10023120417
EOF
echo "done"
