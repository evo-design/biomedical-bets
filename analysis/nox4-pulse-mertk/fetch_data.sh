#!/usr/bin/env bash
# Download every public input used by analysis/nox4-pulse-mertk.
#
# Destination (shared/paths.py): DL = ${BB_DATA:-data}/nox4-pulse-mertk/dl
# Run from the repository root. Files that already exist and are non-empty are kept.
#
#   bash analysis/nox4-pulse-mertk/fetch_data.sh               # download what is missing (about 16 GB, mostly colocalisation)
#   CHECK_ONLY=1 bash analysis/nox4-pulse-mertk/fetch_data.sh  # only check that the sources answer
#
# Inputs
#   Open Targets Platform release 26.12, parquet outputs (Buniello et al. 2025), from the EBI FTP server over HTTP:
#     http://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output/<dataset>/<file>.parquet
#     datasets: target, study, credible_set, credible_set_variant, colocalisation
#     (the HTTPS address of the same server was unreachable from our cluster in December 2026; HTTP serves identical files)
#   Ensembl REST (release current at download), pairwise linkage disequilibrium in 1000 Genomes phase 3 Europeans:
#     https://rest.ensembl.org/ld/human/pairwise/<rsid1>/<rsid2>?population_name=1000GENOMES:phase_3:EUR
#
# A dataset directory may be a symbolic link to an existing complete mirror of the same release; such links are only
# checked, never written to.
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/nox4-pulse-mertk/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
OTURL="http://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output"
FAILED=0

check() {  # check URL: 1-byte range request
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ -s "$dest" ]; then return 0; fi
  if [ -L "$(dirname "$dest")" ]; then
    echo "ERROR: $dest is missing from a linked mirror; remove the link to download the dataset afresh" >&2
    exit 1
  fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --retry 5 --retry-delay 20 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# ---------------------------------------------------------------- Open Targets Platform 26.12
# ot_files.tsv lists the parquet files of each dataset (name and size) as downloaded for this analysis. When every
# listed file is present with that size, the dataset is taken as complete without asking the server for its listing,
# so a re-run from cached inputs needs no network (the EBI FTP server was unreachable from our cluster at times).
MANIFEST="$(dirname "$0")/ot_files.tsv"
for ds in target study credible_set credible_set_variant colocalisation; do
  if [ "$CHECK_ONLY" = "1" ]; then check "$OTURL/$ds/"; continue; fi
  if [ -s "$MANIFEST" ]; then
    want=0; ok=0
    while IFS=$'\t' read -r mds mf mb; do
      [ "$mds" = "$ds" ] || continue
      want=$((want + 1))
      f="$DL/opentargets_26.12/$ds/$mf"
      [ -s "$f" ] && [ "$(stat -L -c %s "$f")" = "$mb" ] && ok=$((ok + 1))
    done < <(tail -n +2 "$MANIFEST")
    if [ "$want" -gt 0 ] && [ "$ok" -eq "$want" ]; then
      echo "have $DL/opentargets_26.12/$ds ($ok of $want parquet files in ot_files.tsv, sizes match)"
      continue
    fi
    echo "warning: $ds has $ok of $want files in ot_files.tsv with matching sizes; checking the server listing" >&2
  fi
  listing=$(curl -fsSL --retry 5 --retry-delay 20 --max-time 300 "$OTURL/$ds/")
  files=$(printf '%s\n' "$listing" | grep -o 'href="[^"/?]*\.parquet"' | sed 's/^href="//; s/"$//' | sort -u)
  n=$(printf '%s\n' "$files" | grep -c . || true)
  if [ "$n" -eq 0 ]; then echo "ERROR: no parquet files listed at $OTURL/$ds/" >&2; exit 1; fi
  for f in $files; do get "$OTURL/$ds/$f" "$DL/opentargets_26.12/$ds/$f"; done
  have=$(find -L "$DL/opentargets_26.12/$ds" -maxdepth 1 -name '*.parquet' -size +0 | wc -l)
  echo "have $DL/opentargets_26.12/$ds ($have of $n parquet files)"
  [ "$have" -ge "$n" ] || { echo "ERROR: $ds incomplete" >&2; exit 1; }
done

# ---------------------------------------------------------------- Ensembl REST: pairwise LD, 1000 Genomes phase 3 EUR
ENS="https://rest.ensembl.org/ld/human/pairwise"
for pair in rs564699/rs2289125 rs494144/rs2289125 rs494144/rs564699; do
  url="$ENS/$pair?population_name=1000GENOMES:phase_3:EUR;content-type=application/json"
  dest="$DL/ensembl/ld_$(echo "$pair" | tr '/' '_').json"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; continue; fi
  get "$url" "$dest"
  grep -q '"r2"' "$dest" || { echo "ERROR: no r2 in $dest" >&2; exit 1; }
  echo "have $dest"
done

if [ "$CHECK_ONLY" = "1" ]; then
  [ "$FAILED" = "0" ] || { echo "$FAILED URL(s) failed" >&2; exit 1; }
fi
echo "fetch_data.sh done"
