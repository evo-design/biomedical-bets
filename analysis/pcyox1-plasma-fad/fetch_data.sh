#!/usr/bin/env bash
# Download every public input used by analysis/pcyox1-plasma-fad.
#
# Destination (shared/paths.py): DL = ${BB_DATA:-data}/pcyox1-plasma-fad/dl. Run from the repository root. Files that
# already exist and are non-empty are kept, so a second run only checks. All inputs are open access.
#
#   bash analysis/pcyox1-plasma-fad/fetch_data.sh               # download what is missing (about 17 GB, mostly Open Targets)
#   CHECK_ONLY=1 bash analysis/pcyox1-plasma-fad/fetch_data.sh  # only check that every source answers
#
# Inputs
#   Open Targets Platform release 26.12, parquet outputs (study, credible_set, credible_set_variant, colocalisation):
#     http://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output/<dataset>/<file>.parquet
#     If OT_MIRROR names a directory with a complete mirror of the same release, each dataset directory is linked to it.
#   GWAS Catalog harmonised summary statistics:
#     CLSA plasma FAD (Chen et al. 2023, GCST90200376), whole file (about 400 MB).
#     CSF PCYOX1, SomaScan (Western et al. 2024, GCST90426696) and plasma PCYOX1, mass spectrometry (Niu et al. 2025,
#     GCST90453398): rows at the ten variants of common.VARIANTS, read by remote tabix.
#   GWAS Catalog association table, release of 2026-12-08 (zip of 73,553,699 bytes, md5 checked below).
#   eQTLGen phase I cis-eQTLs, whole blood (Vosa et al. 2021), FDR < 0.05 file.
#   Human Protein Atlas release 26, proteinatlas.tsv (plasma protein concentrations), md5 checked below.
#   Ensembl REST pairwise linkage disequilibrium, 1000 Genomes phase 3 EUR, for three variant pairs.
# Needs curl, gzip, and the tabix command (htslib; BB_TABIX to override).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/pcyox1-plasma-fad/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
TABIX="${BB_TABIX:-tabix}"
OTURL="http://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output"
OT_MIRROR="${OT_MIRROR:-}"
GWAS=http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics
FAILED=0
mkdir -p "$DL"/{opentargets_26.12,gwas,gwascat,eqtlgen,hpa,rows,ensembl_ld}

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
    echo "ERROR: $dest is missing from a linked mirror; remove the link to download the dataset afresh" >&2; exit 1
  fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --retry 5 --retry-delay 30 --retry-all-errors -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

md5check() {  # md5check FILE MD5
  [ "$CHECK_ONLY" = "1" ] && return 0
  local got
  got=$(md5sum < "$1" | cut -d' ' -f1)
  [ "$got" = "$2" ] || { echo "ERROR: $1 has md5 $got, expected $2" >&2; exit 1; }
}

gwas_url() {  # GWAS Catalog harmonised file for an accession
  local acc="$1" n lo
  n=$((10#${acc#GCST})); lo=$(( (n - 1) / 1000 * 1000 + 1 ))
  printf '%s/GCST%08d-GCST%08d/%s/harmonised/%s.h.tsv.gz' "$GWAS" "$lo" $((lo + 999)) "$acc" "$acc"
}

# GRCh38 positions of the variants (common.VARIANTS)
REGIONS="2:70261338-70261338 2:70200444-70200444 2:70272461-70272461 6:31461735-31461735 6:31403268-31403268
19:19268740-19268740 19:19285807-19285807 2:21068657-21068657 19:44912921-44912921 11:61813163-61813163"
# (rs12371, the QSOX1 missense, is read from the CLSA file, and from the QSOX1 mass-spectrometry file below, whose
# GWAS Catalog row gives no allele)

tabix_rows() {  # tabix_rows URL DEST: header line plus the rows at REGIONS, by remote tabix
  local url="$1" dest="$2" tmp t
  if [ "$CHECK_ONLY" = "1" ]; then check "$url.tbi"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  echo "tabix $url -> $dest"
  tmp=$(mktemp -d)
  for t in 1 2 3 4 5; do
    # shellcheck disable=SC2086
    if (cd "$tmp" && rm -f hdr.tsv rows.tsv && curl -fsS --max-time 120 -r 0-262143 -o head.gz "$url" \
        && { (gzip -dc head.gz 2>/dev/null || true) | head -1 > hdr.tsv; } && [ -s hdr.tsv ] \
        && "$TABIX" "$url" $REGIONS > rows.tsv); then
      break
    fi
    echo "retry $t for $url" >&2; sleep $((20 * t))
    [ "$t" = 5 ] && { echo "FAILED $url" >&2; rm -rf "$tmp"; exit 1; }
  done
  [ -s "$tmp/rows.tsv" ] || { echo "no rows for $url" >&2; rm -rf "$tmp"; exit 1; }
  sort -k1,1V -k2,2n "$tmp/rows.tsv" | cat "$tmp/hdr.tsv" - > "$dest.part"; mv "$dest.part" "$dest"; rm -rf "$tmp"
}

# ---------------------------------------------------------------- Open Targets Platform 26.12
for ds in study credible_set credible_set_variant colocalisation; do
  if [ "$CHECK_ONLY" = "1" ]; then check "$OTURL/$ds/"; continue; fi
  # the file list of each dataset is fetched once and kept next to it, so later runs do not need the server
  flist="$DL/opentargets_26.12/$ds.files.txt"
  if [ ! -s "$flist" ]; then
    listing=$(curl -fsSL --retry 5 --retry-delay 20 --retry-all-errors --max-time 300 "$OTURL/$ds/")
    printf '%s\n' "$listing" | grep -o 'href="[^"/?]*\.parquet"' | sed 's/^href="//; s/"$//' | sort -u > "$flist.part"
    mv "$flist.part" "$flist"
  fi
  files=$(cat "$flist")
  n=$(printf '%s\n' "$files" | grep -c . || true)
  [ "$n" -gt 0 ] || { echo "ERROR: no parquet files listed at $OTURL/$ds/ (remove $flist to fetch the list again)" >&2; exit 1; }
  dest="$DL/opentargets_26.12/$ds"
  if [ ! -e "$dest" ] && [ -n "$OT_MIRROR" ] && [ -d "$OT_MIRROR/$ds" ]; then
    ln -s "$OT_MIRROR/$ds" "$dest"; echo "link $dest -> $OT_MIRROR/$ds"
  fi
  for f in $files; do get "$OTURL/$ds/$f" "$dest/$f"; done
  have=$(find -L "$dest" -maxdepth 1 -name '*.parquet' -size +0 | wc -l)
  echo "have $dest ($have of $n parquet files)"
  [ "$have" -ge "$n" ] || { echo "ERROR: $ds incomplete" >&2; exit 1; }
done

# ---------------------------------------------------------------- GWAS Catalog summary statistics
get "$(gwas_url GCST90200376)" "$DL/gwas/GCST90200376.h.tsv.gz"
tabix_rows "$(gwas_url GCST90426696)" "$DL/rows/GCST90426696_csf_somascan_pcyox1.tsv"
tabix_rows "$(gwas_url GCST90453398)" "$DL/rows/GCST90453398_plasma_ms_pcyox1.tsv"
REGIONS="1:180194255-180194255" tabix_rows "$(gwas_url GCST90453008)" "$DL/rows/GCST90453008_plasma_ms_qsox1.tsv"

# ---------------------------------------------------------------- GWAS Catalog association table (release 2026-12-08)
get "http://ftp.ebi.ac.uk/pub/databases/gwas/releases/2026/12/08/gwas-catalog-associations_ontology-annotated-full.zip" \
    "$DL/gwascat/gwas-catalog-associations_ontology-annotated-full.zip"
md5check "$DL/gwascat/gwas-catalog-associations_ontology-annotated-full.zip" 317066459bfa72543b574cc314ec9710

# ---------------------------------------------------------------- eQTLGen cis-eQTLs (whole blood)
get "https://download.gcc.rug.nl/downloads/eqtlgen/cis-eqtl/2019-12-11-cis-eQTLsFDR0.05-ProbeLevel-CohortInfoRemoved-BonferroniAdded.txt.gz" \
    "$DL/eqtlgen/2019-12-11-cis-eQTLsFDR0.05-ProbeLevel-CohortInfoRemoved-BonferroniAdded.txt.gz"

# ---------------------------------------------------------------- Human Protein Atlas release 26
get "https://v26.proteinatlas.org/download/tsv/proteinatlas.tsv.zip" "$DL/hpa/proteinatlas.tsv.zip"
md5check "$DL/hpa/proteinatlas.tsv.zip" 2f76a5a567cff6971f58ea5d6b0f9980

# ---------------------------------------------------------------- Ensembl REST linkage disequilibrium (1000G EUR)
for pair in rs62395307:rs17200081 rs72902450:rs2706762 rs72902450:rs12614299; do
  a=${pair%%:*}; b=${pair##*:}
  url="https://rest.ensembl.org/ld/human/pairwise/$a/$b?population_name=1000GENOMES:phase_3:EUR;content-type=application/json"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; continue; fi
  dest="$DL/ensembl_ld/${a}_${b}.json"
  [ -s "$dest" ] && { echo "have $dest"; continue; }
  curl -fsSL --retry 5 --retry-delay 10 --max-time 120 -o "$dest.part" "$url"; mv "$dest.part" "$dest"; sleep 1
done

if [ "$CHECK_ONLY" = "1" ]; then
  if [ "$FAILED" -gt 0 ]; then echo "$FAILED source(s) failed" >&2; exit 1; fi
  echo "all sources answered"
fi
