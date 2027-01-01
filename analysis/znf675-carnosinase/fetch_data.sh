#!/usr/bin/env bash
# Download every public input used by analysis/znf675-carnosinase (run from the repository root).
#
# Destination: DL = ${BB_DATA:-data}/znf675-carnosinase/dl (see shared/paths.py). Files that already exist and are
# non-empty are kept, so a second run downloads nothing. All inputs are open access; none needs a login. The analysis
# used copies downloaded on December 29, 2026.
#
#   bash analysis/znf675-carnosinase/fetch_data.sh               # download what is missing
#   CHECK_ONLY=1 bash analysis/znf675-carnosinase/fetch_data.sh  # only check that every source answers
#   OT_LOCAL=/path/to/opentargets_26.12 bash ...                 # link an existing complete copy of the release
#
# Inputs
#   Open Targets Platform release 26.12 parquet outputs (study, credible_set, credible_set_variant, colocalisation,
#     l2g_prediction, target), http://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output/<dataset>/
#     (about 17 GB; HTTP serves the same files as HTTPS)
#   GWAS Catalog harmonized summary statistics, read by remote tabix in two windows (CNDP1 +-250 kb on chr18 and
#     the ZNF675 region on chr19, GRCh38):
#       GCST90468796  plasma CNDP1, Olink, UK Biobank Pharma Proteomics Project (Loya et al. 2025)
#       GCST90264901  urine carnosine, German Chronic Kidney Disease study (Schlosser et al. 2023)
#       GCST90265347  urine homocarnosine (same study)
#       GCST90265558  urine N-acetylcarnosine (same study)
#       GCST90944972  cerebrospinal fluid CNDP1, SomaScan (Western et al. 2026)
#   GTEx v8 single-variant eQTL statistics for chosen gene-variant-tissue triples (GTEx portal API v2, dyneqtl)
#   GEO GSE78099 (Imbeault et al. 2017): ChIP-exo peak files of KRAB zinc-finger proteins (hg19), RAW tar
#   UCSC liftOver chain hg38ToHg19; NCBI MANE v1.5 summary and GTF (gene and coding coordinates, GRCh38)
#   UCSC RepeatMasker track (hg38) around CNDP1, via the UCSC REST API
#   Ensembl REST homology for human ZNF675 and CNDP1 in mouse (Ensembl release recorded in the response)
# Needs curl, gzip, tar, and tabix (htslib; BB_TABIX to override).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/znf675-carnosinase/dl"
TABIX="${BB_TABIX:-tabix}"
CHECK_ONLY="${CHECK_ONLY:-0}"
OT_LOCAL="${OT_LOCAL:-}"
FAILED=0
OTURL="http://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output"
GWC="http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics"
GTEX="https://gtexportal.org/api/v2/association/dyneqtl"
mkdir -p "$DL"/{gwascat,gtex_api,geo,ucsc,ncbi,ensembl}

check() {  # check URL: a 1-byte range request must answer 200 or 206
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

get() {  # get URL DEST (whole file)
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --retry 8 --retry-delay 15 --retry-all-errors -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
  sleep 0.5
}

region() {  # region URL REGION DEST: rows in REGION by remote tabix, the first line of the file on top, gzipped
  local url="$1" reg="$2" dest="$3" tmp t
  if [ "$CHECK_ONLY" = "1" ]; then check "$url.tbi"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  echo "tabix $url $reg -> $dest"
  tmp=$(mktemp -d)
  for t in 1 2 3 4 5 6; do
    if (cd "$tmp" && rm -f hdr.tsv rows.tsv head.gz \
        && curl -fsS --max-time 120 -r 0-262143 -o head.gz "$url" \
        && { (gzip -dc head.gz 2>/dev/null || true) | head -1 > hdr.tsv; } && [ -s hdr.tsv ] \
        && "$TABIX" "$url" "$reg" > rows.tsv); then
      break
    fi
    echo "retry $t for $url" >&2; sleep $((15 * t))
    [ "$t" = 6 ] && { echo "FAILED $url" >&2; rm -rf "$tmp"; exit 1; }
  done
  [ -s "$tmp/rows.tsv" ] || { echo "no rows in $reg for $url" >&2; rm -rf "$tmp"; exit 1; }
  cat "$tmp/hdr.tsv" "$tmp/rows.tsv" | gzip -n > "$dest.part"; mv "$dest.part" "$dest"; rm -rf "$tmp"
  sleep 1
}

# ------------------------------------------------ Open Targets Platform 26.12 (bulk parquet)
# Release 26.12 is fixed: study 2 parquet files, credible_set 1, credible_set_variant 20, colocalisation 200,
# l2g_prediction 3, target 1. With OT_LOCAL set, a missing dataset folder is linked to that copy (never written to).
mkdir -p "$DL/opentargets_26.12"
for spec in study:2 credible_set:1 credible_set_variant:20 colocalisation:200 l2g_prediction:3 target:1; do
  ds="${spec%%:*}"; n="${spec##*:}"
  if [ "$CHECK_ONLY" = "1" ]; then check "$OTURL/$ds/"; continue; fi
  if [ ! -e "$DL/opentargets_26.12/$ds" ] && [ -n "$OT_LOCAL" ] && [ -d "$OT_LOCAL/$ds" ]; then
    ln -s "$(readlink -f "$OT_LOCAL/$ds")" "$DL/opentargets_26.12/$ds"; echo "link $OT_LOCAL/$ds"
  fi
  have=0
  if [ -d "$DL/opentargets_26.12/$ds" ]; then
    have=$(find -L "$DL/opentargets_26.12/$ds" -maxdepth 1 -name '*.parquet' -size +0 | wc -l)
  fi
  if [ "$have" -lt "$n" ]; then
    if [ -L "$DL/opentargets_26.12/$ds" ]; then echo "ERROR: linked $ds is incomplete" >&2; exit 1; fi
    listing=$(curl -fsSL --retry 5 --retry-delay 20 --max-time 300 "$OTURL/$ds/")
    files=$(printf '%s\n' "$listing" | { grep -o 'href="[^"/?]*\.parquet"' || true; } | sed 's/^href="//; s/"$//' | sort -u)
    [ -n "$files" ] || { echo "ERROR: no parquet files listed at $OTURL/$ds/" >&2; exit 1; }
    for f in $files; do get "$OTURL/$ds/$f" "$DL/opentargets_26.12/$ds/$f"; done
    have=$(find -L "$DL/opentargets_26.12/$ds" -maxdepth 1 -name '*.parquet' -size +0 | wc -l)
  fi
  echo "have $DL/opentargets_26.12/$ds ($have of $n parquet files)"
  [ "$have" -ge "$n" ] || { echo "ERROR: $ds incomplete" >&2; exit 1; }
done

# ------------------------------------------------ GWAS Catalog harmonised files: two windows each (GRCh38)
gwc_url() {  # gwc_url GCST: the harmonised file of a GWAS Catalog accession
  local acc="$1" n lo
  n=${acc#GCST}; n=$((10#$n)); lo=$(( (n - 1) / 1000 * 1000 + 1 ))
  printf '%s/GCST%d-GCST%d/%s/harmonised/%s.h.tsv.gz' "$GWC" "$lo" "$((lo + 999))" "$acc" "$acc"
}
CIS="18:74284500-74837212"     # CNDP1 (MANE, 74,534,500-74,587,212) +-250 kb
TRANS="19:23680000-23770000"   # rs8102710 (23,687,308) and rs4932922 (23,762,333) near ZNF675
for acc in GCST90468796 GCST90264901 GCST90265347 GCST90265558 GCST90944972; do
  url=$(gwc_url $acc)
  region "$url" "$CIS" "$DL/gwascat/${acc}_cis.tsv.gz"
  region "$url" "$TRANS" "$DL/gwascat/${acc}_trans.tsv.gz"
done

# ------------------------------------------------ GTEx v8 single-variant eQTL statistics (portal API v2)
# Triples: ZNF675 (ENSG00000197372.9) and CNDP1 (ENSG00000150656.14) at rs8102710 (chr19_23687308_G_T_b38) in liver
# and 13 brain tissues; both genes at rs4932922 (chr19_23762333_G_A_b38) in liver; CNDP1 at its strongest plasma
# cis-pQTL lead (chr18_74542308_G_A_b38) in liver.
gtex() {  # gtex GENCODE_ID VARIANT TISSUE DEST
  local q="gencodeId=$1&variantId=$2&tissueSiteDetailId=$3&datasetId=gtex_v8"
  get "$GTEX?$q" "$DL/gtex_api/$4"
}
R1=chr19_23687308_G_T_b38; R2=chr19_23762333_G_A_b38; CL=chr18_74542308_G_A_b38
Z=ENSG00000197372.9; C=ENSG00000150656.14
gtex $Z $R1 Liver ZNF675_Liver_rs8102710.json
gtex $C $R1 Liver CNDP1_Liver_rs8102710.json
gtex $Z $R2 Liver ZNF675_Liver_rs4932922.json
gtex $C $R2 Liver CNDP1_Liver_rs4932922.json
gtex $C $CL Liver CNDP1_Liver_cislead.json
for t in Brain_Amygdala Brain_Anterior_cingulate_cortex_BA24 Brain_Caudate_basal_ganglia Brain_Cerebellar_Hemisphere \
         Brain_Cerebellum Brain_Cortex Brain_Frontal_Cortex_BA9 Brain_Hippocampus Brain_Hypothalamus \
         Brain_Nucleus_accumbens_basal_ganglia Brain_Putamen_basal_ganglia Brain_Spinal_cord_cervical_c-1 \
         Brain_Substantia_nigra; do
  gtex $Z $R1 "$t" "ZNF675_${t}_rs8102710.json"
  gtex $C $R1 "$t" "CNDP1_${t}_rs8102710.json"
done

# ------------------------------------------------ GEO GSE78099: KZFP ChIP-exo peaks (Imbeault et al. 2017, hg19)
get "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE78nnn/GSE78099/suppl/GSE78099_RAW.tar" "$DL/geo/GSE78099_RAW.tar"
if [ "$CHECK_ONLY" != "1" ] && [ ! -s "$DL/geo/beds/.done" ]; then
  mkdir -p "$DL/geo/beds"; tar -xf "$DL/geo/GSE78099_RAW.tar" -C "$DL/geo/beds"; touch "$DL/geo/beds/.done"
fi

# ------------------------------------------------ coordinates and repeats
get "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz" "$DL/ucsc/hg38ToHg19.over.chain.gz"
get "https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5/MANE.GRCh38.v1.5.summary.txt.gz" \
    "$DL/ncbi/MANE.GRCh38.v1.5.summary.txt.gz"
get "https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5/MANE.GRCh38.v1.5.ensembl_genomic.gtf.gz" \
    "$DL/ncbi/MANE.GRCh38.v1.5.ensembl_genomic.gtf.gz"
get "https://api.genome.ucsc.edu/getData/track?genome=hg38;track=rmsk;chrom=chr18;start=74470000;end=74660000" \
    "$DL/ucsc/rmsk_hg38_chr18_74470000_74660000.json"

# ------------------------------------------------ Ensembl REST: mouse orthologs of ZNF675 and CNDP1
for g in ZNF675 CNDP1; do
  get "https://rest.ensembl.org/homology/symbol/human/$g?target_species=mus_musculus;type=orthologues;sequence=none;content-type=application/json" \
      "$DL/ensembl/homology_${g}_mouse.json"
done
get "https://rest.ensembl.org/info/data?content-type=application/json" "$DL/ensembl/info_data.json"
# Linkage disequilibrium between the two ZNF675 alleles (1000 Genomes phase 3, European samples)
get "https://rest.ensembl.org/ld/human/pairwise/rs8102710/rs4932922?population_name=1000GENOMES:phase_3:EUR;content-type=application/json" \
    "$DL/ensembl/ld_rs8102710_rs4932922_EUR.json"

if [ "$CHECK_ONLY" = "1" ]; then
  [ "$FAILED" = 0 ] || { echo "$FAILED source(s) failed" >&2; exit 1; }
  echo "all sources answer"
fi
