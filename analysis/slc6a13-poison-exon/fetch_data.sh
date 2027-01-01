#!/usr/bin/env bash
# Download every public input used by analysis/slc6a13-poison-exon (run from the repository root).
#
# Destination: DL = ${BB_DATA:-data}/slc6a13-poison-exon/dl (see shared/paths.py). Files that already exist and are
# non-empty are kept, so a second run downloads nothing. An Open Targets dataset directory may be a symbolic link to an
# existing complete copy of the same release; links are only checked, never written to. The analysis used copies
# downloaded in December 2026. All inputs are open access.
#
#   bash analysis/slc6a13-poison-exon/fetch_data.sh               # download what is missing
#   CHECK_ONLY=1 bash analysis/slc6a13-poison-exon/fetch_data.sh  # only check that every source answers
#
# Inputs
#   Open Targets Platform release 26.12 parquet outputs (study, credible_set, colocalisation), 12 GB,
#     http://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output/<dataset>/
#   GWAS Catalog harmonised summary statistics, the row at chr12:240,132 (rs10774021, GRCh38) by remote tabix:
#     GCKD plasma and urine (Schlosser et al. 2023) GCST90265007, GCST90265008, GCST90264223, GCST90264224;
#     CLSA plasma (Chen et al. 2023) GCST90199813, GCST90199717, GCST90200310 (00_fetch_gwas.py)
#   eQTLGen 2019 cis-eQTLs at FDR < 0.05 (Vosa et al. 2021), 323 MB
#   Ensembl REST (GRCh38 sequence, SLC6A13 transcripts, pairwise linkage) and the MANE Select v1.5 GTF (00_fetch_ensembl.py)
# Needs curl and a Python with pysam (BB_PYTHON to override).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/slc6a13-poison-exon/dl"
A=analysis/slc6a13-poison-exon
PY="${BB_PYTHON:-python3}"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0
OTURL="http://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output"
EQTLGEN="https://download.gcc.rug.nl/downloads/eqtlgen/cis-eqtl/2019-12-11-cis-eQTLsFDR0.05-ProbeLevel-CohortInfoRemoved-BonferroniAdded.txt.gz"
mkdir -p "$DL"/{gwas,eqtlgen,ensembl}

check() {  # check URL: a 1-byte range request must answer 200 or 206
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

get() {  # get URL DEST (whole file)
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  if [ -L "$(dirname "$dest")" ]; then
    echo "ERROR: $dest is missing from a linked copy; remove the link to download afresh" >&2; exit 1
  fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --retry 8 --retry-delay 15 --retry-all-errors -C - -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# ------------------------------------------------ Open Targets Platform 26.12 (bulk parquet)
# Release 26.12 is fixed: study has 2 parquet files, credible_set 1, colocalisation 200. A dataset that already has all
# its files is not listed again; otherwise the server directory is listed and every missing file is downloaded.
for spec in study:2 credible_set:1 colocalisation:200; do
  ds="${spec%%:*}"; n="${spec##*:}"
  if [ "$CHECK_ONLY" = "1" ]; then check "$OTURL/$ds/"; continue; fi
  mkdir -p "$DL/opentargets_26.12/$ds"   # on a clean checkout the directory does not exist yet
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

# ------------------------------------------------ eQTLGen 2019 cis-eQTLs (FDR < 0.05)
get "$EQTLGEN" "$DL/eqtlgen/2019-12-11-cis-eQTLsFDR0.05-ProbeLevel-CohortInfoRemoved-BonferroniAdded.txt.gz"

if [ "$CHECK_ONLY" = "1" ]; then
  check "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90265001-GCST90266000/GCST90265007/harmonised/GCST90265007.h.tsv.gz.tbi"
  check "https://rest.ensembl.org/info/ping"
  check "https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5/MANE.GRCh38.v1.5.ensembl_genomic.gtf.gz"
  [ "$FAILED" = 0 ] || { echo "$FAILED source(s) did not answer" >&2; exit 1; }
  echo "all sources answer"
  exit 0
fi

# ------------------------------------------------ GWAS Catalog rows at rs10774021 (remote tabix)
$PY $A/00_fetch_gwas.py GCST90265007 GCST90265008 GCST90264223 GCST90264224 GCST90199813 GCST90199717 GCST90200310

# ------------------------------------------------ Ensembl REST and MANE v1.5
$PY $A/00_fetch_ensembl.py "$DL/ensembl"
echo "fetch_data.sh done"
