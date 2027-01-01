#!/usr/bin/env bash
# Download the public files used by analysis/gck-arg63-gkrp.
#
# Destinations follow shared/paths.py: DATA = ${BB_DATA:-data}/gck-arg63-gkrp
#   mavedb/   three MaveDB score sets for human glucokinase (GCK), all measured in yeast, with their metadata:
#               urn:mavedb:00000096-a-1  activity (functional complementation of a hexokinase-deficient strain)
#               urn:mavedb:00000096-b-1  abundance (DHFR protein-fragment complementation)
#               urn:mavedb:00001247-a-1  interaction with GKRP (reverse two-hybrid)
#   pdb/      RCSB PDB entry 4LC9 (human GCK bound to rat GKRP)
#   clinvar/  ClinVar variant_summary.txt.gz (NCBI FTP; the analysis used the copy downloaded on December 22, 2026,
#             which is linked from ${BB_PUBLIC:-data/public}/raw/ when present)
#   gnomad/   gnomAD v4.1 GraphQL response for GCK c.187C>T (p.Arg63Cys; 7-44153322-G-A, GRCh38)
# Run from the repository root. Files that already exist and are non-empty are skipped.
#   bash analysis/gck-arg63-gkrp/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/gck-arg63-gkrp/fetch_data.sh   # only check that each URL answers
#
# The MaveDB files used here were downloaded on December 26, 2026 (score sets last modified December 4 and
# December 20, 2026); 02_scores.py records the SHA-256 of the MaveDB and PDB inputs in results/input_sha256.tsv
# (not of the ClinVar file or the gnomAD response). ClinVar is
# updated weekly and gnomAD occasionally, so a fresh download may differ slightly from the cached copies.
set -euo pipefail
DATA="${BB_DATA:-data}/gck-arg63-gkrp"
PUBLIC="${BB_PUBLIC:-${BB_DATA:-data}/public}"
CHECK_ONLY="${CHECK_ONLY:-0}"
MAVE=https://api.mavedb.org/api/v1/score-sets
CLINVAR=https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2 ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

for urn in 00000096-a-1 00000096-b-1 00001247-a-1; do
  get "$MAVE/urn:mavedb:$urn/scores" "$DATA/mavedb/$urn.csv"
  get "$MAVE/urn:mavedb:$urn" "$DATA/mavedb/$urn.meta.json"
done
get "https://files.rcsb.org/download/4LC9.pdb" "$DATA/pdb/4LC9.pdb"

# ClinVar: reuse the shared public copy when it exists, otherwise download.
if [ "$CHECK_ONLY" != "1" ] && [ ! -s "$DATA/clinvar/variant_summary.txt.gz" ] && [ -s "$PUBLIC/raw/clinvar_variant_summary.txt.gz" ]; then
  mkdir -p "$DATA/clinvar"
  ln -s "$(cd "$PUBLIC/raw" && pwd)/clinvar_variant_summary.txt.gz" "$DATA/clinvar/variant_summary.txt.gz"
  echo "link $PUBLIC/raw/clinvar_variant_summary.txt.gz -> $DATA/clinvar/variant_summary.txt.gz"
fi
get "$CLINVAR" "$DATA/clinvar/variant_summary.txt.gz"

# gnomAD v4.1 allele counts for Arg63Cys (GraphQL API).
dest="$DATA/gnomad/7-44153322-G-A.json"
if [ "$CHECK_ONLY" = "1" ]; then
  echo "skip gnomAD GraphQL check (POST endpoint https://gnomad.broadinstitute.org/api)"
elif [ -s "$dest" ]; then
  echo "have $dest"
else
  mkdir -p "$DATA/gnomad"
  echo "post gnomAD GraphQL -> $dest"
  curl -fsS --retry 3 --retry-delay 10 --max-time 120 -H 'Content-Type: application/json' \
    -d '{"query":"{ variant(variantId: \"7-44153322-G-A\", dataset: gnomad_r4) { variant_id rsids exome { ac an af } genome { ac an af } } }"}' \
    https://gnomad.broadinstitute.org/api -o "$dest.part"
  mv "$dest.part" "$dest"
fi
