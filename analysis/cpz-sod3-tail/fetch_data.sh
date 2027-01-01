#!/usr/bin/env bash
# Download every public input used by analysis/cpz-sod3-tail (run from the repository root).
#
# Destination: DL = ${BB_DATA:-data}/cpz-sod3-tail/dl (see shared/paths.py). Files that already exist and are
# non-empty are kept, so a second run downloads nothing. A file or Open Targets dataset directory may be a symbolic
# link to an existing complete copy of the same release; links are only checked, never written to. The analysis used
# copies downloaded on December 22-29, 2026. All inputs are open access; none needs a login.
#
#   bash analysis/cpz-sod3-tail/fetch_data.sh
#
# Inputs
#   NHGRI-EBI GWAS Catalog bulk release of December 8, 2026: all associations (ontology-annotated, 73.5 MB zip) and
#     the study table v1.0.3.1 (curated Loya et al. 2025 hits for the specificity count and the random-locus null)
#   GWAS Catalog harmonised summary statistics, chr4:8,400,000-8,700,000 by remote tabix: UKB-PPP plasma SOD3 (Olink,
#     Loya et al. 2025, GCST90470706), Danish children plasma SOD3 (mass spectrometry, Niu et al. 2025, GCST90453144),
#     Qatari plasma SOD3 (SomaScan, Thareja et al. 2023, GCST90162499), cerebrospinal fluid SOD3 and CPZ (Western et
#     al. 2024 SomaScan, GCST90426436, GCST90427400, GCST90426728; Western et al. 2026 Olink, GCST90945048,
#     GCST90942032), and, streamed, plasma CPZ (SomaScan, INTERVAL, Sun et al. 2018, GCST90240599)
#   Open Targets Platform release 26.12 parquet outputs (study, credible_set, credible_set_variant, colocalisation,
#     target), http://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output/<dataset>/
#   MANE Select v1.5 summary (NCBI) and the HGNC complete set (last modified December 18, 2026): gene coordinates
#   GTEx Portal API v2: significant GTEx v8 cis-eQTLs of CPZ; Ensembl REST: 1000 Genomes phased genotypes of two
#     variants (cached as JSON by 00_fetch.py)
# Needs curl, tabix (htslib; BB_TABIX to override) and Python (BB_PYTHON, default python3).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/cpz-sod3-tail/dl"
PY="${BB_PYTHON:-python3}"
A=analysis/cpz-sod3-tail
GC=http://ftp.ebi.ac.uk/pub/databases/gwas/releases/2026/12/08
OTURL=http://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output
MANEURL=https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5/MANE.GRCh38.v1.5.summary.txt.gz
HGNCURL=https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt
mkdir -p "$DL"/{gwascat,regions,api,ref,opentargets_26.12}

get() {  # get URL DEST (whole file)
  local url="$1" dest="$2"
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  if [ -L "$(dirname "$dest")" ]; then
    echo "ERROR: $dest is missing from a linked copy; remove the link to download afresh" >&2; exit 1
  fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --retry 8 --retry-delay 15 --retry-all-errors -C - -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# ------------------------------------------------ GWAS Catalog bulk release (plain HTTP; HTTPS to this host fails
# from some compute nodes)
get "$GC/gwas-catalog-associations_ontology-annotated-full.zip" "$DL/gwascat/gwas-catalog-associations_ontology-annotated-full.zip"
get "$GC/gwas-catalog-download-studies-v1.0.3.1.tsv" "$DL/gwascat/gwas-catalog-download-studies-v1.0.3.1.tsv"

# ------------------------------------------------ gene coordinates
get "$MANEURL" "$DL/ref/MANE.GRCh38.v1.5.summary.txt.gz"
if [ ! -s "$DL/ref/hgnc_complete_set.txt.gz" ]; then
  get "$HGNCURL" "$DL/ref/hgnc_complete_set.txt"
  gzip -n "$DL/ref/hgnc_complete_set.txt"
else
  echo "have $DL/ref/hgnc_complete_set.txt.gz"
fi

# ------------------------------------------------ Open Targets Platform 26.12 (bulk parquet). Release 26.12 is fixed:
# study has 2 parquet files, credible_set 1, credible_set_variant 20, colocalisation 200, target 1.
for spec in study:2 credible_set:1 credible_set_variant:20 colocalisation:200 target:1; do
  ds="${spec%%:*}"; n="${spec##*:}"
  mkdir -p "$DL/opentargets_26.12/$ds"
  have=$(find -L "$DL/opentargets_26.12/$ds" -maxdepth 1 -name '*.parquet' -size +0 | wc -l)
  if [ "$have" -lt "$n" ]; then
    listing=$(curl -fsSL --retry 5 --retry-delay 20 --max-time 300 "$OTURL/$ds/")
    files=$(printf '%s\n' "$listing" | grep -o 'href="[^"/?]*\.parquet"' | sed 's/^href="//; s/"$//' | sort -u)
    [ -n "$files" ] || { echo "ERROR: no parquet files listed at $OTURL/$ds/" >&2; exit 1; }
    for f in $files; do
      dest="$DL/opentargets_26.12/$ds/$f"
      [ -s "$dest" ] && continue
      get "$OTURL/$ds/$f" "$dest"
    done
    have=$(find -L "$DL/opentargets_26.12/$ds" -maxdepth 1 -name '*.parquet' -size +0 | wc -l)
  fi
  echo "have $DL/opentargets_26.12/$ds ($have of $n parquet files)"
  [ "$have" -ge "$n" ] || { echo "ERROR: $ds incomplete" >&2; exit 1; }
done

# ------------------------------------------------ region extracts and web-API records
"$PY" "$A/00_fetch.py"
echo "fetch_data.sh: done"
