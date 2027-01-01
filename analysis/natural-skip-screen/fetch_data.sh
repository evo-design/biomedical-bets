#!/usr/bin/env bash
# Download every public input of the natural-skip-screen analysis. Run from the repository root:
#   bash analysis/natural-skip-screen/fetch_data.sh               # download what is missing (about 19 GB)
#   CHECK_ONLY=1 bash analysis/natural-skip-screen/fetch_data.sh  # only check that every URL answers
# Files go to ${BB_DATA:-data}/natural-skip-screen/ (the hg38 genome to ${BB_PUBLIC:-$DATA/public}/hg38/). Existing
# non-empty files are kept, so a second run downloads nothing.
#
# Local copies are linked instead of downloaded when these variables point at them:
#   R3_CACHE       a mirror of recount3 .../data_sources/gtex/ (folders junctions/ and metadata/ as on the server)
#   MANE_CACHE     a folder with MANE.GRCh38.v1.5.ensembl_genomic.gtf.gz
#   GENCC_CACHE    gencc_submissions.tsv (GenCC export)
#   CLINGEN_CACHE  clingen_gene_validity.csv (ClinGen gene-disease validity export)
#   CLINVAR_CACHE  the ClinVar GRCh38 VCF of 15 December 2026
# GenCC and ClinGen publish only their current exports; the analysis used the copies retrieved on 22 December 2026
# (GenCC server date 20 December 2026). A fresh download changes the disease-gene list slightly.
set -euo pipefail

DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
OWN="$DATA/natural-skip-screen"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0
mkdir -p "$OWN"

get() {  # get URL DEST [LOCAL_COPY]
  local url="$1" dest="$2" local_copy="${3:-}"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; FAILED=$((FAILED + 1)) ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then return 0; fi
  mkdir -p "$(dirname "$dest")"
  if [ -n "$local_copy" ] && [ -s "$local_copy" ]; then
    ln -s "$(readlink -f "$local_copy")" "$dest"
    return 0
  fi
  echo "get  $url"
  curl -fsSL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# ---------------------------------------------------------------- MANE Select v1.5 (Ensembl-style GTF, GRCh38)
MANE=https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5
get "$MANE/MANE.GRCh38.v1.5.ensembl_genomic.gtf.gz" "$OWN/mane/MANE.GRCh38.v1.5.ensembl_genomic.gtf.gz" \
    "${MANE_CACHE:+$MANE_CACHE/MANE.GRCh38.v1.5.ensembl_genomic.gtf.gz}"

# ---------------------------------------------------------------- gene-disease lists and ClinVar
get https://search.thegencc.org/download/action/submissions-export-tsv "$OWN/gencc/gencc_submissions.tsv" \
    "${GENCC_CACHE:-}"
get https://search.clinicalgenome.org/kb/gene-validity/download "$OWN/clingen/clingen_gene_validity.csv" \
    "${CLINGEN_CACHE:-}"
get https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/archive_2.0/2026/clinvar_20261215.vcf.gz \
    "$OWN/clinvar/clinvar_20261215.vcf.gz" "${CLINVAR_CACHE:-}"

# ---------------------------------------------------------------- recount3 GTEx v8 junctions (all junctions, ALL)
# Per GTEx tissue project: junction coordinates (RR), sample ids (ID), counts (MatrixMarket, MM) and the GTEx sample
# attributes (MD, with SMTSD). recount3 files each project under the last two letters of its name. The project
# STUDY_NA (samples without a tissue label) is not used.
R3=https://recount-opendata.s3.amazonaws.com/recount3/release/human/data_sources/gtex
for P in ADIPOSE_TISSUE ADRENAL_GLAND BLADDER BLOOD BLOOD_VESSEL BONE_MARROW BRAIN BREAST CERVIX_UTERI COLON \
         ESOPHAGUS FALLOPIAN_TUBE HEART KIDNEY LIVER LUNG MUSCLE NERVE OVARY PANCREAS PITUITARY PROSTATE \
         SALIVARY_GLAND SKIN SMALL_INTESTINE SPLEEN STOMACH TESTIS THYROID UTERUS VAGINA; do
  L2="${P: -2}"
  for x in ID RR MM; do
    f="junctions/$L2/$P/gtex.junctions.$P.ALL.$x.gz"
    get "$R3/$f" "$OWN/recount3/$P/gtex.junctions.$P.ALL.$x.gz" "${R3_CACHE:+$R3_CACHE/$f}"
  done
  f="metadata/$L2/$P/gtex.gtex.$P.MD.gz"
  get "$R3/$f" "$OWN/recount3/$P/gtex.gtex.$P.MD.gz" "${R3_CACHE:+$R3_CACHE/$f}"
done

# ---------------------------------------------------------------- hg38 genome (UCSC), for the junction-codon check
if [ "$CHECK_ONLY" = "1" ]; then
  get "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz" "$PUB/hg38/unused"
elif [ ! -s "$PUB/hg38/hg38.fa" ]; then
  get "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz" "$PUB/hg38/hg38.fa.gz"
  gzip -dc "$PUB/hg38/hg38.fa.gz" > "$PUB/hg38/hg38.fa"
fi

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) did not answer" >&2; exit 1; fi
echo "inputs ready under $OWN"
