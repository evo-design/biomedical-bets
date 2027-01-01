#!/usr/bin/env bash
# Download every public input used by analysis/wild-mammal-knockouts/htra4_placentals.
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/wild-mammal-knockouts/htra4_placentals/dl
# Run from the repository root. Files that already exist and are non-empty are skipped, so a second run downloads
# nothing. All inputs are public and need no login.
#
#   bash analysis/wild-mammal-knockouts/htra4_placentals/fetch_data.sh               # download what is missing (about 30 GB)
#   CHECK_ONLY=1 bash analysis/wild-mammal-knockouts/htra4_placentals/fetch_data.sh  # only check that the URLs answer
#   TOGA_MIRROR=/path/to/copy bash ...   # link TOGA files from a local copy (server layout, or species under species_tables/)
#
# Inputs
#   1. TOGA gene-loss tables, human (hg38) reference (Kirilenko et al. 2023, Science): overview.table.tsv, and for
#      each of the 681 query assemblies in toga_assemblies.tsv, loss_summ_data.tsv.gz (gene-level calls). For the
#      assemblies of the orders that hold the clades examined here (Whippomorpha, Carnivora, Afrotheria, Primates), also
#      geneInactivatingMutations.tsv.gz.
#   2. Twenty-five genome assemblies from NCBI (genomes.tsv), as *_genomic.fna.gz. Local copies of the same assemblies
#      may be placed at DL/genomes/<label>.fna.gz beforehand; our run used copies split into gap-free pieces, which
#      changes contig names and coordinates; alignments that end at a gap between pieces (four partial ones, see
#      README) may differ on unsplit downloads.
#   3. Seven human proteins from UniProt (queries.tsv): HTRA4, its paralogs HTRA1 to HTRA3, and the flanking genes
#      PLEKHA2, TM2D2, and ADAM9.
#   4. Human Protein Atlas v26 consensus tissue RNA, gnomAD v4.1 constraint metrics, and the NCBI RefSeq record of the
#      Bornean orangutan HTRA4 model (XP_054353714.2).
set -euo pipefail

DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/wild-mammal-knockouts/htra4_placentals/dl"
A=analysis/wild-mammal-knockouts/htra4_placentals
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
  if [ "$CHECK_ONLY" != "1" ] && [ ! -s "$dest" ] && [ -n "$TOGA_MIRROR" ]; then
    for m in "$TOGA_MIRROR/$rel" "$TOGA_MIRROR/species_tables/$rel"; do
      if [ -s "$m" ]; then mkdir -p "$(dirname "$dest")"; ln -s "$m" "$dest"; return 0; fi
    done
  fi
  get "$TOGA/$rel" "$dest"
}

toga_get_optional() {  # as toga_get, but skip a file the server does not have (some T2T assemblies lack mutation tables)
  local rel="$1" code
  if [ -s "$DL/toga/$rel" ]; then return 0; fi
  if [ -n "$TOGA_MIRROR" ] && { [ -s "$TOGA_MIRROR/$rel" ] || [ -s "$TOGA_MIRROR/species_tables/$rel" ]; }; then toga_get "$rel"; return 0; fi
  code=$(curl -sIL --retry 3 -o /dev/null -w '%{http_code}' --max-time 60 "$TOGA/$rel" || true)
  if [ "$code" = "404" ]; then echo "note: no $rel on the TOGA server (skipped)"; return 0; fi
  toga_get "$rel"
}

# 1. TOGA tables
toga_get overview.table.tsv
n=0
while IFS=$'\t' read -r order dir; do
  case "$order" in order|"#"*|"") continue ;; esac
  if [ "$CHECK_ONLY" = "1" ] && [ "$n" -ge 3 ]; then n=$((n + 1)); continue; fi   # spot-check a few URLs only
  toga_get "$order/$dir/loss_summ_data.tsv.gz"
  case "$order" in Whippomorpha|Carnivora|Afrotheria|Primates) toga_get_optional "$order/$dir/geneInactivatingMutations.tsv.gz" ;; esac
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

# 4. context: expression, constraint, and the orangutan RefSeq model
get https://v26.proteinatlas.org/download/tsv/rna_tissue_consensus.tsv.zip "$DL/hpa/rna_tissue_consensus.tsv.zip"
get https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/constraint/gnomad.v4.1.constraint_metrics.tsv \
    "$PUB/data/gnomad/gnomad.v4.1.constraint_metrics.tsv"
get "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&id=XP_054353714.2&rettype=gp&retmode=text" \
    "$DL/refseq/XP_054353714.2.gp"

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "fetch_data.sh: done"
