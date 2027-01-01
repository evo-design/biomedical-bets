#!/usr/bin/env bash
# Download every public input used by analysis/bat-alox15b-loss.
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/bat-alox15b-loss/dl
# Run from the repository root. Files that already exist and are non-empty are skipped, so a second run downloads
# nothing. All inputs are public and need no login.
#
#   bash analysis/bat-alox15b-loss/fetch_data.sh               # download what is missing (about 15 GB)
#   CHECK_ONLY=1 bash analysis/bat-alox15b-loss/fetch_data.sh  # only check that the URLs answer
#   TOGA_MIRROR=/path/to/human_hg38_reference bash ...         # link TOGA files from a local copy of the server tree
#
# Inputs
#   1. TOGA gene-loss tables, human (hg38) reference (Kirilenko et al. 2023, Science): overview.table.tsv, and for
#      each of the 681 query assemblies listed in toga_assemblies.tsv, loss_summ_data.tsv.gz (gene, transcript, and
#      projection status calls). For the 64 bat assemblies (Chiroptera), also geneInactivatingMutations.tsv.gz.
#   2. Seventeen genome assemblies from NCBI (genomes.tsv): fourteen bats from eleven families, plus human, dog, and pig
#      as controls that carry an intact ALOX15B, as *_genomic.fna.gz.
#   3. Eight human query proteins from UniProt (queries.tsv): ALOX15B, its neighbors and paralogs ALOX12B, ALOXE3,
#      ALOX15, ALOX12, and ALOX5, and the flanking genes GUCY2D and CNTROB.
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/bat-alox15b-loss/dl"
A=analysis/bat-alox15b-loss
CHECK_ONLY="${CHECK_ONLY:-0}"
TOGA_MIRROR="${TOGA_MIRROR:-}"
FAILED=0
NCBI=https://ftp.ncbi.nlm.nih.gov/genomes/all
TOGA=https://genome.senckenberg.de/download/TOGA/human_hg38_reference

check() {
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --retry 10 --retry-delay 20 --retry-connrefused --retry-all-errors -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

toga_get() {  # toga_get RELATIVE_PATH (relative to the human_hg38_reference directory)
  local rel="$1" dest="$DL/toga/$1"
  if [ "$CHECK_ONLY" != "1" ] && [ ! -s "$dest" ] && [ -n "$TOGA_MIRROR" ] && [ -s "$TOGA_MIRROR/$rel" ]; then
    mkdir -p "$(dirname "$dest")"; ln -s "$TOGA_MIRROR/$rel" "$dest"; return 0
  fi
  get "$TOGA/$rel" "$dest"
}

# 1. TOGA tables
toga_get overview.table.tsv
n=0
while IFS=$'\t' read -r order dir; do
  case "$order" in order|"#"*|"") continue ;; esac
  if [ "$CHECK_ONLY" = "1" ] && [ "$n" -ge 3 ]; then n=$((n + 1)); continue; fi   # spot-check a few URLs only
  toga_get "$order/$dir/loss_summ_data.tsv.gz"
  [ "$order" = "Chiroptera" ] && toga_get "$order/$dir/geneInactivatingMutations.tsv.gz"
  n=$((n + 1))
done < "$A/toga_assemblies.tsv"
echo "TOGA assemblies: $n"

# 2. genomes
n=0
while IFS=$'\t' read -r label group family acc dir; do
  case "$label" in "#"*|"") continue ;; esac
  p="${acc:0:3}/${acc:4:3}/${acc:7:3}/${acc:10:3}"
  get "$NCBI/$p/$dir/${dir}_genomic.fna.gz" "$DL/genomes/$label.fna.gz"
  n=$((n + 1))
done < "$A/genomes.tsv"
echo "genomes: $n"

# 3. query proteins (UniProt canonical sequences)
while IFS=$'\t' read -r label acc gene note; do
  case "$label" in "#"*|"") continue ;; esac
  get "https://rest.uniprot.org/uniprotkb/$acc.fasta" "$DL/uniprot/$acc.fasta"
done < "$A/queries.tsv"

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "fetch_data.sh: done"
