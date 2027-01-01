#!/usr/bin/env bash
# Download every public input used by analysis/akr1a1-polyols.
#
# Destinations follow shared/paths.py:
#   DL = ${BB_DATA:-data}/akr1a1-polyols/dl     inputs specific to this bet
#   PUBLIC = ${BB_PUBLIC:-${BB_DATA:-data}/public}   shared public resources (GENCODE v44, hg38)
# Run from the repository root. Files that already exist and are non-empty are skipped.
# All inputs are open access; none needs a login or a data access agreement.
#
#   bash analysis/akr1a1-polyols/fetch_data.sh                 # download what is missing (about 0.4 GB kept)
#   CHECK_ONLY=1 bash analysis/akr1a1-polyols/fetch_data.sh    # only check that every URL answers
#
# The summary-statistic lookups (00_fetch_sumstats.py) read small slices of large remote files with tabix over HTTP:
# 1,091 single-position lookups plus two regional slices, about 1.7 GB of index transfer. On our cluster this script
# runs inside a SLURM job (01_fetch.sbatch). It needs tabix (htslib) on PATH or next to the Python interpreter.
set -euo pipefail

DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/akr1a1-polyols/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
PY="${BB_PYTHON:-python3}"
FAILED=0

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; FAILED=$((FAILED + 1)) ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fL --retry 5 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# ---------------------------------------------------------------- NHGRI-EBI GWAS Catalog, release of 2026-12-08
# Study table (accessions, traits, sample sizes, summary-statistics locations) and all curated associations.
# Plain HTTP: HTTPS to ftp.ebi.ac.uk is refused from some networks.
GC=http://ftp.ebi.ac.uk/pub/databases/gwas/releases/2026/12/08
get "$GC/gwas-catalog-download-studies-v1.0.3.1.tsv"            "$DL/gwascat_20261208/gwas-catalog-download-studies-v1.0.3.1.tsv"          # 138 MB
get "$GC/gwas-catalog-associations_ontology-annotated-full.zip" "$DL/gwascat_20261208/gwas-catalog-associations_ontology-annotated-full.zip" # 74 MB

# ---------------------------------------------------------------- 1000 Genomes 30x (NYGC), GRCh38 phased panel
# Genotypes for chr1:44.5-47.0 Mb (read by remote tabix) and the sample pedigree with population labels.
KG=http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage
KGVCF=$KG/working/20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.chr1.filtered.SNV_INDEL_SV_phased_panel.vcf.gz
get "$KG/20130606_g1k_3202_samples_ped_population.txt" "$DL/kg30x/20130606_g1k_3202_samples_ped_population.txt"
if [ "$CHECK_ONLY" = "1" ]; then
  get "$KGVCF" "$DL/kg30x/unused"
elif [ ! -s "$DL/kg30x/kg_chr1_44.5_47.0.vcf.gz" ]; then
  TABIX="${TABIX:-$(command -v tabix || echo "$(dirname "$(command -v "$PY")")/tabix")}"
  tmp=$(mktemp -d)
  echo "tabix $KGVCF chr1:44500000-47000000"
  (cd "$tmp" && "$TABIX" -h "$KGVCF" chr1:44500000-47000000 | gzip -n > region.vcf.gz)
  mkdir -p "$DL/kg30x"; mv "$tmp/region.vcf.gz" "$DL/kg30x/kg_chr1_44.5_47.0.vcf.gz"; rm -rf "$tmp"
else
  echo "have $DL/kg30x/kg_chr1_44.5_47.0.vcf.gz"
fi

# ---------------------------------------------------------------- GTEx v8 single-tissue eQTLs for rs2229540 (portal API v2)
get "https://gtexportal.org/api/v2/association/singleTissueEqtl?variantId=chr1_45566639_A_G_b38&datasetId=gtex_v8" \
    "$DL/gtex/singleTissueEqtl_rs2229540_gtex_v8.json"

# ---------------------------------------------------------------- Ensembl VEP annotation of rs2229540 (REST, release current at download)
get "https://rest.ensembl.org/vep/human/id/rs2229540?content-type=application/json&canonical=1&mane=1" \
    "$DL/ensembl/vep_rs2229540.json"
# record the Ensembl release that answered (release 116 for the annotation used on the page)
get "https://rest.ensembl.org/info/software?content-type=application/json" "$DL/ensembl/rest_release.json"

# ---------------------------------------------------------------- gene annotation and reference genome (shared)
get "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz" \
    "$PUB/raw/gencode_v44_annotation.gtf.gz"
if [ "$CHECK_ONLY" = "1" ]; then
  get "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz" "$PUB/hg38/unused"
elif [ ! -s "$PUB/hg38/hg38.fa" ]; then
  get "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz" "$PUB/hg38/hg38.fa.gz"
  gzip -dc "$PUB/hg38/hg38.fa.gz" > "$PUB/hg38/hg38.fa"
else
  echo "have $PUB/hg38/hg38.fa"
fi

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) did not answer" >&2; exit 1; fi

# ---------------------------------------------------------------- GWAS Catalog harmonised summary statistics (remote tabix)
# CLSA plasma metabolome (Chen et al. 2023): all 1,091 non-ratio metabolites at rs2229540 (chr1:45,566,639, GRCh38),
# and erythritol and ribitol across chr1:44.5-47.0 Mb; GCKD plasma and urine metabolomes (Schlosser et al. 2023) at
# rs2229540. Accessions come from the study table above.
if [ "$CHECK_ONLY" = "1" ]; then
  get "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90199001-GCST90200000/GCST90199667/harmonised/GCST90199667.h.tsv.gz.tbi" "$DL/unused"
  exit 0
fi
"$PY" analysis/akr1a1-polyols/00_fetch_sumstats.py
echo "done"
