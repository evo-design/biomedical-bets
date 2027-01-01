#!/usr/bin/env bash
# Download every public input used by analysis/wild-mammal-knockouts/f11_bats.
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/wild-mammal-knockouts/f11_bats/dl
# Run from the repository root. Files that already exist and are non-empty are skipped, so a second run downloads
# nothing. All inputs are public and need no login.
#
#   bash analysis/wild-mammal-knockouts/f11_bats/fetch_data.sh               # download what is missing (about 12 GB)
#   CHECK_ONLY=1 bash analysis/wild-mammal-knockouts/f11_bats/fetch_data.sh  # only check that the URLs answer
#   TOGA_MIRROR=/path/to/human_hg38_reference bash ...           # link TOGA files from a local copy of the server tree
#
# Inputs
#   1. TOGA gene-loss tables, human (hg38) reference (Kirilenko et al. 2023, Science): overview.table.tsv, and for each
#      of the 64 bat (Chiroptera) assemblies in toga_bats.tsv, loss_summ_data.tsv.gz (gene, transcript, and
#      projection calls) and geneInactivatingMutations.tsv.gz (each inactivating mutation per projection).
#   2. Sixteen bat genome assemblies from NCBI (genomes.tsv): nine from families in which TOGA calls F11 lost, none of
#      them an assembly that TOGA used, and seven leaf-nosed bats (Phyllostomidae) as intact controls.
#   3. Four query proteins (queries.tsv): human F11 and KLKB1 (UniProt) and Phyllostomus discolor F11 and KLKB1
#      (NCBI RefSeq).
#   4. NCBI RefSeq protein models of the Raegyp2.0 Egyptian fruit bat assembly, and the GenPept record XP_087669555
#      (the F11 model of Miniopterus natalensis).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/wild-mammal-knockouts/f11_bats/dl"
A=analysis/wild-mammal-knockouts/f11_bats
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

# 4. NCBI RefSeq records: the protein models of the second Egyptian fruit bat assembly (Raegyp2.0, annotation
#    release 100) and the GenPept record of the Miniopterus natalensis F11 model
get "$NCBI/GCF/001/466/805/GCF_001466805.2_Raegyp2.0/GCF_001466805.2_Raegyp2.0_protein.faa.gz" "$DL/refseq/GCF_001466805.2_protein.faa.gz"
get "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&rettype=gp&retmode=text&id=XP_087669555" "$DL/refseq/XP_087669555.gp"

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "fetch_data.sh: done"
