#!/usr/bin/env bash
# Download every public input used by analysis/wild-mammal-knockouts/angptl3_rousettes.
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/wild-mammal-knockouts/angptl3_rousettes/dl
# Run from the repository root. Files that already exist and are non-empty are skipped, so a second run downloads
# nothing. All inputs are public and need no login.
#
#   bash analysis/wild-mammal-knockouts/angptl3_rousettes/fetch_data.sh               # download what is missing (about 4 GB)
#   CHECK_ONLY=1 bash analysis/wild-mammal-knockouts/angptl3_rousettes/fetch_data.sh  # only check that the URLs answer
#   TOGA_MIRROR=/path/to/human_hg38_reference bash ...           # link TOGA files from a local copy of the server tree
#
# Inputs
#   1. TOGA gene-loss tables, human (hg38) reference (Kirilenko et al. 2023, Science): overview.table.tsv, and for each
#      of the 64 bat (Chiroptera) assemblies in toga_bats.tsv, loss_summ_data.tsv.gz (gene, transcript, and
#      projection calls) and geneInactivatingMutations.tsv.gz (each inactivating mutation per projection).
#   2. Five fruit bat (Pteropodidae) genome assemblies from NCBI (genomes.tsv): a second Egyptian fruit bat individual
#      (Raegyp2.0), the two rousette assemblies TOGA used, and Pteropus alecto and Eidolon dupreanum as intact controls.
#   3. Seven query proteins (queries.tsv): human ANGPTL3, ANGPTL8, ANGPTL4, DOCK7, and USP1 (UniProt) and Pteropus
#      alecto ANGPTL3 and ANGPTL8 (NCBI RefSeq).
#   4. NCBI RefSeq protein models of three of the assemblies (Raegyp2.0, mRouAeg1, and Pteropus alecto).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/wild-mammal-knockouts/angptl3_rousettes/dl"
A=analysis/wild-mammal-knockouts/angptl3_rousettes
CHECK_ONLY="${CHECK_ONLY:-0}"
TOGA_MIRROR="${TOGA_MIRROR:-}"
FAILED=0
NCBI=https://ftp.ncbi.nlm.nih.gov/genomes/all
TOGA=https://genome.senckenberg.de/download/TOGA/human_hg38_reference
EFETCH="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&rettype=fasta&retmode=text&id="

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

# 1. TOGA tables (the local mirror keeps the per-order folders under species_tables/)
if [ -n "$TOGA_MIRROR" ] && [ -d "$TOGA_MIRROR/species_tables" ]; then
  MIRROR_ROOT="$TOGA_MIRROR"; TOGA_MIRROR="$TOGA_MIRROR/species_tables"
  if [ "$CHECK_ONLY" != "1" ] && [ ! -s "$DL/toga/overview.table.tsv" ]; then
    mkdir -p "$DL/toga"; ln -s "$MIRROR_ROOT/overview.table.tsv" "$DL/toga/overview.table.tsv"
  fi
fi
get "$TOGA/overview.table.tsv" "$DL/toga/overview.table.tsv"
n=0
while IFS=$'\t' read -r order dir; do
  case "$order" in order|"#"*|"") continue ;; esac
  if [ "$CHECK_ONLY" = "1" ] && [ "$n" -ge 2 ]; then n=$((n + 1)); continue; fi   # spot-check a few URLs only
  toga_get "$order/$dir/loss_summ_data.tsv.gz"
  toga_get "$order/$dir/geneInactivatingMutations.tsv.gz"
  n=$((n + 1))
done < "$A/toga_bats.tsv"
echo "TOGA bat assemblies: $n"

# 2. genomes (named by accession; an identical file already downloaded for a sibling analysis is linked instead)
n=0
while IFS=$'\t' read -r label group family acc dir note; do
  case "$label" in "#"*|"") continue ;; esac
  dest="$DL/genomes/$acc.fna.gz"
  if [ "$CHECK_ONLY" != "1" ] && [ ! -s "$dest" ]; then
    for other in "$DATA"/*/dl/genomes/"$acc.fna.gz"; do
      if [ -s "$other" ] && [ ! -L "$other" ]; then mkdir -p "$DL/genomes"; ln -s "$(realpath "$other")" "$dest"; break; fi
    done
  fi
  p="${acc:0:3}/${acc:4:3}/${acc:7:3}/${acc:10:3}"
  get "$NCBI/$p/$dir/${dir}_genomic.fna.gz" "$dest"
  n=$((n + 1))
done < "$A/genomes.tsv"
echo "genomes: $n"

# 3. query proteins
while IFS=$'\t' read -r label src acc note; do
  case "$label" in "#"*|"") continue ;; esac
  if [ "$src" = "uniprot" ]; then get "https://rest.uniprot.org/uniprotkb/$acc.fasta" "$DL/queries/$acc.fasta"
  else get "$EFETCH$acc" "$DL/queries/$acc.fasta"; fi
done < "$A/queries.tsv"

# 4. NCBI RefSeq protein models
for x in GCF_001466805.2_Raegyp2.0 GCF_014176215.1_mRouAeg1.p GCF_000325575.1_ASM32557v1; do
  acc="${x:0:15}"
  p="${acc:0:3}/${acc:4:3}/${acc:7:3}/${acc:10:3}"
  get "$NCBI/$p/$x/${x}_protein.faa.gz" "$DL/refseq/${acc}_protein.faa.gz"
done

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "fetch_data.sh: done"
