#!/usr/bin/env bash
# Download every public input used by analysis/spiny-mouse-cst7.
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/spiny-mouse-cst7/dl
# Run from the repository root. Files that already exist and are non-empty are skipped, so a second run downloads
# nothing. All inputs are public and need no login.
#
#   bash analysis/spiny-mouse-cst7/fetch_data.sh               # download what is missing (about 13 GB)
#   CHECK_ONLY=1 bash analysis/spiny-mouse-cst7/fetch_data.sh  # only check that the URLs answer
#   TOGA_MIRROR=/path/to/human_hg38_reference bash ...      # link TOGA files from a local copy of the server tree
#
# Inputs
#   1. Seventeen rodent genome assemblies from NCBI (assemblies.tsv): eight spiny-mouse (Acomys) assemblies of six
#      species, five gerbils, and four murines (mouse GRCm39, rat GRCr8, Mastomys coucha, Arvicanthis niloticus), as
#      *_genomic.fna.gz.
#   2. RefSeq annotation (GFF3) and protein sequences of the two annotated spiny-mouse assemblies, A. russatus
#      GCF_903995435.1 and A. minous GCF_964271855.1.
#   3. TOGA gene-loss tables, human (hg38) reference (Kirilenko et al. 2023, Science): overview.table.tsv and, for the
#      53 Muroidea assemblies listed in toga_assemblies.tsv, loss_summ_data.tsv.gz and orthologsClassification.tsv.gz.
#   4. Six mouse query proteins from UniProt (queries.tsv): Cst7 and the flanking genes Syndig1, Apmap, Acss1, Mapre1,
#      and Vsx1.
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/spiny-mouse-cst7/dl"
A=analysis/spiny-mouse-cst7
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

ncbi_dir() {  # accession, assembly name -> FTP directory URL
  local acc="$1" name="$2"
  echo "$NCBI/${acc:0:3}/${acc:4:3}/${acc:7:3}/${acc:10:3}/${acc}_${name}"
}

toga_get() {  # toga_get RELATIVE_PATH (relative to the human_hg38_reference directory)
  local rel="$1" dest="$DL/toga/$1"
  if [ "$CHECK_ONLY" != "1" ] && [ ! -s "$dest" ] && [ -n "$TOGA_MIRROR" ] && [ -s "$TOGA_MIRROR/$rel" ]; then
    mkdir -p "$(dirname "$dest")"; ln -s "$TOGA_MIRROR/$rel" "$dest"; return 0
  fi
  get "$TOGA/$rel" "$dest"
}

# 1. genomes
n=0
while IFS=$'\t' read -r label species group acc name note; do
  case "$label" in "#"*|"") continue ;; esac
  d=$(ncbi_dir "$acc" "$name")
  get "$d/${acc}_${name}_genomic.fna.gz" "$DL/genomes/$label.fna.gz"
  n=$((n + 1))
done < "$A/assemblies.tsv"
echo "genomes: $n"

# 2. RefSeq annotation and proteins of the two annotated spiny-mouse assemblies
for x in "Aco_russatus GCF_903995435.1 mAcoRus1.1" "Aco_minous GCF_964271855.1 mAcoMin1.4"; do
  set -- $x
  d=$(ncbi_dir "$2" "$3")
  get "$d/${2}_${3}_genomic.gff.gz" "$DL/refseq/$1.gff.gz"
  get "$d/${2}_${3}_protein.faa.gz" "$DL/refseq/$1.protein.faa.gz"
done

# 3. TOGA tables
toga_get overview.table.tsv
n=0
while IFS=$'\t' read -r order dir; do
  case "$order" in order|"#"*|"") continue ;; esac
  if [ "$CHECK_ONLY" = "1" ] && [ "$n" -ge 2 ]; then n=$((n + 1)); continue; fi   # spot-check a few URLs only
  toga_get "$order/$dir/loss_summ_data.tsv.gz"
  toga_get "$order/$dir/orthologsClassification.tsv.gz"
  n=$((n + 1))
done < "$A/toga_assemblies.tsv"
echo "TOGA assemblies: $n"

# 4. query proteins (UniProt canonical sequences)
while IFS=$'\t' read -r label acc gene note; do
  case "$label" in "#"*|"") continue ;; esac
  get "https://rest.uniprot.org/uniprotkb/$acc.fasta" "$DL/uniprot/$acc.fasta"
done < "$A/queries.tsv"

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "fetch_data.sh: done"
