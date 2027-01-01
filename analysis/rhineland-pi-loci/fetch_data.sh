#!/usr/bin/env bash
# Download the public inputs of the rhineland-pi-loci analysis. Run from the repository root:
#   bash analysis/rhineland-pi-loci/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/rhineland-pi-loci/fetch_data.sh    # only check that every source answers
# Files land under ${BB_DATA:-data}/rhineland-pi-loci/. Existing files are kept, so a second run downloads nothing.
#
# Inputs (all public):
#   - Open Targets Platform release 26.12 parquet outputs: credible_set, credible_set_variant, study, l2g_prediction,
#     evidence_gwas_credible_sets, colocalisation, target, disease (about 17 GB, most of it colocalisation).
#     Set OT_LOCAL to a directory holding these datasets to link them instead of downloading.
#   - NHGRI-EBI GWAS Catalog release of December 8, 2026: the study table (accessions, traits, sample sizes,
#     summary-statistics locations) and the full association table (zip). GC_LOCAL may point to a copy.
#   - UCSC hg38 genomicSuperDups and RepeatMasker tables, ENCODE blacklist v2 (hg38), and Umap k100 single-read
#     mappability (hg38). REG_LOCAL may hold any of these files.
#   - GWAS Catalog harmonised summary statistics (Landstra 2026, Chen 2023, Schlosser 2023) are not downloaded whole:
#     02_sets.py and 03_ebi_reads.py read single tabix windows over HTTP and cache them under ebi/. EBI_CACHE_LOCAL
#     may point to an earlier cache of the same reads (directories ranges/ and tbi/) to seed it.
#   - Ensembl VEP REST responses (GRCh38, gnomAD v4 frequencies) are fetched and cached under vep/ by 02_sets.py and
#     04_analyze.py; VEP_CACHE_LOCAL may hold earlier responses with the same file names.
set -euo pipefail
DATA="${BB_DATA:-data}"
OWN="$DATA/rhineland-pi-loci"
CHECK_ONLY="${CHECK_ONLY:-0}"
OT_URL=http://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output
GC_URL=http://ftp.ebi.ac.uk/pub/databases/gwas/releases/2026/12/08
UCSC=https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database
BL_URL=https://github.com/Boyle-Lab/Blacklist/raw/master/lists/hg38-blacklist.v2.bed.gz
UMAP_URL=https://bismap.hoffmanlab.org/raw/hg38/k100.umap.bed.gz
OT_SETS="credible_set credible_set_variant study l2g_prediction evidence_gwas_credible_sets colocalisation target disease"
mkdir -p "$OWN/ot" "$OWN/gwas_catalog" "$OWN/regions" "$OWN/ebi/ranges" "$OWN/ebi/tbi" "$OWN/vep" "$OWN/work"

check() {
  code=$(curl -sIL -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; exit 1 ;; esac
}
if [ "$CHECK_ONLY" = "1" ]; then
  for s in $OT_SETS; do check "$OT_URL/$s/"; done
  check "$GC_URL/gwas-catalog-download-studies-v1.0.3.1.tsv"; check "$GC_URL/gwas-catalog-associations_ontology-annotated-full.zip"
  check "$UCSC/genomicSuperDups.txt.gz"; check "$UCSC/rmsk.txt.gz"; check "$BL_URL"; check "$UMAP_URL"
  exit 0
fi

get() {  # get URL DEST [LOCAL_DIRS, colon-separated]
  local url=$1 dest=$2 locs=${3:-} loc
  if [ -s "$dest" ] || [ -L "$dest" ]; then echo "have $dest"; return; fi
  IFS=: read -ra dirs <<< "$locs"
  for loc in "${dirs[@]}"; do
    if [ -n "$loc" ] && [ -s "$loc/$(basename "$dest")" ]; then ln -s "$(readlink -f "$loc/$(basename "$dest")")" "$dest"; echo "link $dest"; return; fi
  done
  echo "fetch $url"; curl -fL --retry 5 --retry-delay 20 -o "$dest.part" "$url"; mv "$dest.part" "$dest"
}

# --- Open Targets 26.12 ---
for s in $OT_SETS; do
  d="$OWN/ot/$s"
  if [ -e "$d" ]; then echo "have $d"; continue; fi
  if [ -n "${OT_LOCAL:-}" ] && [ -d "$OT_LOCAL/$s" ]; then ln -s "$(readlink -f "$OT_LOCAL/$s")" "$d"; echo "link $d"; continue; fi
  echo "fetch $OT_URL/$s/"
  mkdir -p "$d.part"
  for f in $(curl -fsL "$OT_URL/$s/" | grep -o 'href="[^"?/]*\.parquet"' | sed 's/href="//; s/"$//'); do
    curl -fL --retry 5 --retry-delay 20 -o "$d.part/$f" "$OT_URL/$s/$f"
  done
  mv "$d.part" "$d"
done

# --- GWAS Catalog release 2026-12-08 ---
get "$GC_URL/gwas-catalog-download-studies-v1.0.3.1.tsv" "$OWN/gwas_catalog/gwas-catalog-download-studies-v1.0.3.1.tsv" "${GC_LOCAL:-}"
get "$GC_URL/gwas-catalog-associations_ontology-annotated-full.zip" "$OWN/gwas_catalog/gwas-catalog-associations_ontology-annotated-full.zip" "${GC_LOCAL:-}"

# --- genome annotation tracks (hg38) ---
get "$UCSC/genomicSuperDups.txt.gz" "$OWN/regions/genomicSuperDups.txt.gz" "${REG_LOCAL:-}"
get "$UCSC/rmsk.txt.gz" "$OWN/regions/rmsk.txt.gz" "${REG_LOCAL:-}"
get "$BL_URL" "$OWN/regions/hg38-blacklist.v2.bed.gz" "${REG_LOCAL:-}"
get "$UMAP_URL" "$OWN/regions/k100.umap.bed.gz" "${REG_LOCAL:-}"

# --- optional seeds for the HTTP caches (same public responses, cached earlier) ---
if [ -n "${EBI_CACHE_LOCAL:-}" ]; then
  cp -n "$EBI_CACHE_LOCAL"/ranges/* "$OWN/ebi/ranges/" 2>/dev/null || true
  cp -n "$EBI_CACHE_LOCAL"/tbi/* "$OWN/ebi/tbi/" 2>/dev/null || true
  echo "seeded ebi cache from $EBI_CACHE_LOCAL"
fi
if [ -n "${VEP_CACHE_LOCAL:-}" ]; then
  for f in "$VEP_CACHE_LOCAL"/*.json; do [ -e "$OWN/vep/$(basename "$f")" ] || cp "$f" "$OWN/vep/"; done
  echo "seeded vep cache from $VEP_CACHE_LOCAL"
fi
echo "inputs ready under $OWN"
