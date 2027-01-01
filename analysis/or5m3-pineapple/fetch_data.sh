#!/usr/bin/env bash
# Download every public input used by analysis/or5m3-pineapple (run from the repository root).
#
# Destination: DL = ${BB_DATA:-data}/or5m3-pineapple/dl (see shared/paths.py). Files that already exist and are
# non-empty are kept, so a second run downloads nothing. The analysis used copies downloaded on December 28-29, 2026.
# All inputs are open access; none needs a login or a data access agreement.
#
#   bash analysis/or5m3-pineapple/fetch_data.sh               # download what is missing (about 40 MB kept)
#   CHECK_ONLY=1 bash analysis/or5m3-pineapple/fetch_data.sh  # only check that every source answers
#
# Inputs
#   forster/    Odor-identification GWAS meta-analysis of Forster et al. 2025 (Sniffin' Sticks, 12 odors and the
#               total score; about 18,700 Europeans; GRCh38), from the Leipzig Health Atlas (data files 628-640).
#               Each zip holds the "all", female and male files; only the chr11:55.55-57.25 Mb rows of the "all"
#               file are kept. A missing extract triggers the full zip download (about 1.3 GB per odor, deleted after).
#   g1k/        1000 Genomes phase 3 phased genotypes, chr11:55.4-57.0 Mb (GRCh37), read by remote tabix from the
#               project's AWS mirror, and the sample panel.
#   ucsc/       UCSC hg38ToHg19 liftOver chain (Forster positions to the 1000 Genomes build).
#   ensembl/    Ensembl GRCh37 REST: gene and CDS features in the window and VEP consequences of every 1000 Genomes
#               variant within 2 bases of a CDS (00_fetch_ensembl.py).
#   uniprot/    UniProt entry Q8NGP4 (OR5M3), flat-file text.
#   panukbb/    Pan-UK Biobank coffee intake (field 1498, both sexes; GRCh37), chr11:56.2-56.45 Mb, by remote tabix.
#   maywilson/  May-Wilson et al. 2022 strawberry liking (GWAS Catalog GCST90094849, harmonised, GRCh38),
#               chr11:56.4-56.6 Mb, by remote tabix.
# Needs curl, unzip, gzip, the tabix command (htslib; BB_TABIX to override) and Python (BB_PYTHON, default python3).
set -euo pipefail

A=analysis/or5m3-pineapple
DATA="${BB_DATA:-data}"
DL="$DATA/or5m3-pineapple/dl"
TABIX="${BB_TABIX:-tabix}"
PY="${BB_PYTHON:-python3}"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0
mkdir -p "$DL"/{forster,g1k,ucsc,ensembl,uniprot,panukbb,maywilson}

check() {  # check URL: a 1-byte range request must answer 200 or 206
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

get() {  # get URL DEST (whole file)
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  echo "get  $url -> $dest"
  curl -fsSL --retry 8 --retry-delay 15 --retry-all-errors --max-time 3600 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# ---- Forster et al. 2025 odor identification (Leipzig Health Atlas, assay 88)
declare -A HA=([628]=banana [629]=cinnamon [630]=cloves [631]=coffee [632]=fish [633]=leather [634]=lemon
               [635]=liquorice [636]=orange [637]=peppermint [638]=pineapple [639]=rose [640]=SCORE)
for id in $(printf '%s\n' "${!HA[@]}" | sort -n); do
  odor=${HA[$id]}
  url="https://www.health-atlas.de/data_files/$id/download"
  out="$DL/forster/GWASMA_${odor}_all.chr11_55550000_57250000.tsv.gz"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; continue; fi
  if [ -s "$out" ]; then echo "have $out"; continue; fi
  zip="$DL/forster/$odor.zip"
  get "$url" "$zip"
  member=$(unzip -Z1 "$zip" | grep -i "_all\.tsv\.gz$" | head -1)
  [ -n "$member" ] || { echo "no *_all.tsv.gz member in $zip" >&2; exit 1; }
  unzip -p "$zip" "$member" | gzip -dc | awk -F'\t' 'NR == 1 || ($1 == "11" && $2 >= 55550000 && $2 <= 57250000)' \
    | gzip -n > "$out.part"
  mv "$out.part" "$out"
  rm -f "$zip"
done

# ---- 1000 Genomes phase 3 (GRCh37), remote tabix of the region from the AWS mirror
G1K=https://1000genomes.s3.amazonaws.com/release/20130502
get "$G1K/integrated_call_samples_v3.20130502.ALL.panel" "$DL/g1k/integrated_call_samples_v3.20130502.ALL.panel"
VCF="$DL/g1k/ALL.chr11_55400000_57000000.phase3.vcf.gz"
if [ "$CHECK_ONLY" = "1" ]; then
  check "$G1K/ALL.chr11.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz"
elif [ -s "$VCF" ]; then
  echo "have $VCF"
else
  echo "tabix $G1K chr11:55400000-57000000 -> $VCF"
  ( cd "$DL/g1k" && "$TABIX" -h "$G1K/ALL.chr11.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz" \
      11:55400000-57000000 ) | gzip -n > "$VCF.part"
  [ "$(gzip -dc "$VCF.part" | grep -vc '^#')" -gt 20000 ] || { echo "too few 1000 Genomes records" >&2; exit 1; }
  mv "$VCF.part" "$VCF"
fi

# ---- UCSC liftOver chain
get https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz "$DL/ucsc/hg38ToHg19.over.chain.gz"

# ---- Ensembl GRCh37 REST: CDS features and VEP of CDS variants (cached JSON)
if [ "$CHECK_ONLY" = "1" ]; then
  check "https://grch37.rest.ensembl.org/info/ping?content-type=application/json"
else
  "$PY" -I "$A/00_fetch_ensembl.py" "$VCF" "$DL/ensembl"
fi

# ---- UniProt entry of OR5M3 (features: predicted N-glycosylation site at Asn3)
mkdir -p "$DL/uniprot"
get https://rest.uniprot.org/uniprotkb/Q8NGP4.txt "$DL/uniprot/Q8NGP4.txt"

# ---- Pan-UK Biobank coffee intake (remote tabix; every needed variant must be present)
PAN=https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files/continuous-1498-both_sexes.tsv.bgz
out="$DL/panukbb/continuous-1498-both_sexes.chr11_56200000_56450000.tsv.gz"
if [ "$CHECK_ONLY" = "1" ]; then
  check "$PAN"
elif [ -s "$out" ]; then
  echo "have $out"
else
  echo "tabix $PAN chr11:56200000-56450000 -> $out"
  { curl -fsSL -r 0-65535 --max-time 120 "$PAN" | gzip -dc 2>/dev/null | head -1 || true; \
    ( cd "$DL/panukbb" && "$TABIX" "$PAN" 11:56200000-56450000 ); } | gzip -n > "$out.part"
  first=$(gzip -dc "$out.part" | head -1 || true)
  case "$first" in chr*pos*beta_EUR*) ;; *) echo "Pan-UKBB header missing" >&2; exit 1 ;; esac
  for p in 56237722 56237966 56260651 56344260 56344843 56380546 56310356; do
    gzip -dc "$out.part" | awk -F'\t' -v p=$p '$2 == p {f = 1} END {exit !f}' \
      || { echo "Pan-UKBB extract lacks position $p (remote index gap); download the whole file instead" >&2; exit 1; }
  done
  mv "$out.part" "$out"
fi

# ---- May-Wilson et al. 2022 strawberry liking (GWAS Catalog harmonised file, remote tabix)
MW=http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90094001-GCST90095000/GCST90094849/harmonised/GCST90094849.h.tsv.gz
out="$DL/maywilson/GCST90094849.h.chr11_56400000_56600000.tsv.gz"
if [ "$CHECK_ONLY" = "1" ]; then
  check "$MW"
elif [ -s "$out" ]; then
  echo "have $out"
else
  echo "tabix $MW chr11:56400000-56600000 -> $out"
  { curl -fsSL -r 0-65535 --max-time 120 "$MW" | gzip -dc 2>/dev/null | head -1 || true; \
    ( cd "$DL/maywilson" && "$TABIX" "$MW" 11:56400000-56600000 ); } | gzip -n > "$out.part"
  first=$(gzip -dc "$out.part" | head -1 || true)
  case "$first" in *base_pair_location*) ;; *) echo "May-Wilson header missing" >&2; exit 1 ;; esac
  mv "$out.part" "$out"
fi

if [ "$FAILED" -gt 0 ]; then echo "$FAILED source(s) did not answer" >&2; exit 1; fi
echo "fetch_data: done"
