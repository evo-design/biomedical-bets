#!/usr/bin/env bash
# Download the public inputs of the cbs-primate-kidney analysis. Run from the repository root:
#   bash analysis/cbs-primate-kidney/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/cbs-primate-kidney/fetch_data.sh    # only check that every URL answers
# Files land under ${BB_DATA:-data}/cbs-primate-kidney/. Existing files (or links to cached copies of the same public
# files) are kept, so a second run downloads nothing. All inputs are open access.
set -euo pipefail
DATA="${BB_DATA:-data}"
OWN="$DATA/cbs-primate-kidney"
CHECK_ONLY="${CHECK_ONLY:-0}"
mkdir -p "$OWN"/{cm/E-MTAB-6814,cm/E-MTAB-6813,cm/E-MTAB-6798,cm/E-MTAB-6811,cm/E-MTAB-6782,cm/E-MTAB-6833,gtex,tms_bulk,rat_bodymap,hpa,expression_atlas}

get() {  # get <url> <destination>
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then
    code=$(curl -sL --retry 3 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; exit 1 ;; esac
    return
  fi
  if [ -s "$dest" ]; then echo "have $dest"; return; fi
  echo "fetch $url"
  curl -fL --retry 5 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# --- Cardoso-Moreira et al. 2019 developmental atlas: RPKM tables of seven organs across development (ArrayExpress) ---
EBI=https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-
get "$EBI/814/E-MTAB-6814/Files/Human.RPKM.txt" "$OWN/cm/E-MTAB-6814/Human.RPKM.txt"
get "$EBI/813/E-MTAB-6813/Files/Rhesus.RPKM.txt" "$OWN/cm/E-MTAB-6813/Rhesus.RPKM.txt"
get "$EBI/798/E-MTAB-6798/Files/Mouse.RPKM.txt" "$OWN/cm/E-MTAB-6798/Mouse.RPKM.txt"
get "$EBI/811/E-MTAB-6811/Files/Rat.RPKM.txt" "$OWN/cm/E-MTAB-6811/Rat.RPKM.txt"
get "$EBI/782/E-MTAB-6782/Files/Rabbit.RPKM.txt" "$OWN/cm/E-MTAB-6782/Rabbit.RPKM.txt"
get "$EBI/833/E-MTAB-6833/Files/Opossum.RPKM.txt" "$OWN/cm/E-MTAB-6833/Opossum.RPKM.txt"

# --- GTEx v8: median gene TPM per tissue (GTEx portal, RNA-SeQC on GRCh38) ---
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
for f in rna_tissue_consensus rna_tissue_hpa rna_tissue_gtex normal_ihc_data; do
  get "https://v26.proteinatlas.org/download/tsv/$f.tsv.zip" "$OWN/hpa/$f.tsv.zip"
done

# --- Merkin et al. 2012 (GEO GSE41637) as reprocessed by Expression Atlas: cow, rhesus, rat and mouse tissue TPM ---
EA=https://ftp.ebi.ac.uk/pub/databases/microarray/data/atlas/experiments
for e in E-MTAB-2798 E-MTAB-2799 E-MTAB-2800 E-MTAB-2801; do
  get "$EA/$e/$e-tpms.tsv" "$OWN/expression_atlas/$e-tpms.tsv"
  get "$EA/$e/$e-configuration.xml" "$OWN/expression_atlas/$e-configuration.xml"
done
if [ "$CHECK_ONLY" != "1" ]; then
  # every input must match the recorded MD5 checksums (paths in checksums.md5 are relative to the data directory)
  SUMS="$(pwd)/analysis/cbs-primate-kidney/checksums.md5"
  (cd "$DATA" && md5sum --quiet -c "$SUMS") || { echo "checksum mismatch: see above" >&2; exit 1; }
fi
echo "done"
