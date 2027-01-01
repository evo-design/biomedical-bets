#!/usr/bin/env bash
# Download (or check) every input of analysis/bowhead-leverage.
#   bash analysis/bowhead-leverage/fetch_data.sh                 # download what is missing
#   CHECK_ONLY=1 bash analysis/bowhead-leverage/fetch_data.sh    # only check that every URL answers
# Destination follows shared/paths.py: DL = ${BB_DATA:-data}/bowhead-leverage/dl. Existing non-empty files are kept,
# so cached copies may be linked in place. All inputs are open access.
#
# Inputs
#   1. UCSC 447-way species tree (Zoonomia and primate genomes).
#   2. AnAge build 15 (maximum longevity and adult body mass); the URL is unversioned, so the file is checked against
#      the md5 of build 15.
#   3. Bowhead whale genome project (bowhead-whale.org, 2015 release): predicted proteins and genome scaffolds.
#   4. Right whale genomes from NCBI: Eubalaena japonica GCA_004363455.1 (EubJap_v1_BIUU) and Eubalaena glacialis
#      GCF_028564815.1 (mEubGla1.1.hap2.+ XY); md5 checked against NCBI's md5checksums.txt.
#   5. Inputs of the projected protein alignments, which 00_build_inputs.py builds (see README): human MANE v1.5
#      (summary and Ensembl protein FASTA, NCBI) and the proteomes and feature tables of 62 annotations (NCBI RefSeq
#      and GenBank, and the bowhead 2015 protein set). The proteome URLs are resolved from the assembly accessions in
#      species_panel.tsv, so this step runs the builder's "species" and "fetch" stages.
set -euo pipefail
cd "$(dirname "$0")/../.."   # repository root
# relative BB_DATA and BB_PUBLIC are taken from the repository root and exported as absolute paths, so that the
# Python step below (run from analysis/bowhead-leverage) finds the same folders
DATA="$(realpath -ms "${BB_DATA:-data}")"
PUB="$(realpath -ms "${BB_PUBLIC:-$DATA/public}")"
export BB_DATA="$DATA" BB_PUBLIC="$PUB"
DL="$DATA/bowhead-leverage/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0
UA="Mozilla/5.0 (X11; Linux x86_64)"

check() {
  local code
  code=$(curl -sL -A "$UA" --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL -A "$UA" --retry 8 --retry-delay 15 --retry-all-errors -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

md5_ncbi() {  # md5_ncbi DIR_URL FILE DEST: compare DEST with NCBI's md5checksums.txt (once; stamp file)
  local dir="$1" file="$2" dest="$3"
  if [ "$CHECK_ONLY" = "1" ] || [ -e "$dest.md5ok" ]; then return 0; fi
  local want have
  want=$(curl -fsSL -A "$UA" --retry 5 "$dir/md5checksums.txt" | awk -v f="./$file" '$2 == f {print $1}')
  have=$(md5sum "$dest" | cut -d' ' -f1)
  [ -n "$want" ] && [ "$want" = "$have" ] || { echo "md5 mismatch for $dest ($have vs $want)" >&2; exit 1; }
  echo "$have" > "$dest.md5ok"
}

md5_fixed() {  # md5_fixed DEST MD5: compare DEST with the md5 of the release used here (unversioned URLs)
  local dest="$1" want="$2" have
  if [ "$CHECK_ONLY" = "1" ]; then return 0; fi
  have=$(md5sum "$dest" | cut -d' ' -f1)
  [ "$have" = "$want" ] || { echo "md5 mismatch for $dest ($have vs $want): not the release used here" >&2; exit 1; }
}

# 1. UCSC 447-way tree
get "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/cactus447way/hg38.447way.scientificNames.nh.txt" \
  "$DL/ucsc/hg38.447way.scientificNames.nh.txt"

# 2. AnAge build 15 (shared copy)
get https://genomics.senescence.info/species/dataset.zip "$PUB/raw/anage_species_dataset.zip"
md5_fixed "$PUB/raw/anage_species_dataset.zip" 7ec4d19f6c8f57b22595a9ffd50ea66b

# 3. Bowhead whale (2015 assembly and annotation; cached copies may be linked). The site serves no valid HTTPS
#    certificate, so the files come over HTTP and are checked against the md5 of the 2015 release used here.
BW=http://www.bowhead-whale.org/static/downloads
get "$BW/bowhead_whale_proteins.zip" "$DL/bowhead/bowhead_whale_proteins.zip"
md5_fixed "$DL/bowhead/bowhead_whale_proteins.zip" a6cb32f073c85ce55dd6b6c5c491b5b9
get "$BW/bowhead_whale_scaffolds.zip" "$DL/bowhead/bowhead_whale_scaffolds.zip"
md5_fixed "$DL/bowhead/bowhead_whale_scaffolds.zip" 0314ecd0c4ceb47906ec025d00ee2097

# 4. Right whale genomes (NCBI)
EJ=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/004/363/455/GCA_004363455.1_EubJap_v1_BIUU
EG=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/028/564/815/GCF_028564815.1_mEubGla1.1.hap2._XY
get "$EJ/GCA_004363455.1_EubJap_v1_BIUU_genomic.fna.gz" "$DL/genomes/GCA_004363455.1_EubJap_v1_BIUU_genomic.fna.gz"
md5_ncbi "$EJ" GCA_004363455.1_EubJap_v1_BIUU_genomic.fna.gz "$DL/genomes/GCA_004363455.1_EubJap_v1_BIUU_genomic.fna.gz"
get "$EG/GCF_028564815.1_mEubGla1.1.hap2._XY_genomic.fna.gz" "$DL/genomes/GCF_028564815.1_mEubGla1.1.hap2._XY_genomic.fna.gz"
md5_ncbi "$EG" GCF_028564815.1_mEubGla1.1.hap2._XY_genomic.fna.gz "$DL/genomes/GCF_028564815.1_mEubGla1.1.hap2._XY_genomic.fna.gz"

# 5. MANE v1.5 and the 62 proteomes with their feature tables (00_build_inputs.py stages species and fetch)
PY="${BB_PYTHON:-python3}"
(cd analysis/bowhead-leverage && $PY 00_build_inputs.py species)
if [ "$CHECK_ONLY" = "1" ]; then
  MANE=https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5
  check "$MANE/MANE.GRCh38.v1.5.summary.txt.gz"
  check "$MANE/MANE.GRCh38.v1.5.ensembl_protein.faa.gz"
  for u in $(tail -n +2 "$DATA/bowhead-leverage/build/scan_species.tsv" | cut -f7 | sort -u); do
    check "$u"
    case "$u" in *_protein.faa.gz) check "${u%_protein.faa.gz}_feature_table.txt.gz" ;; esac
  done
else
  (cd analysis/bowhead-leverage && $PY 00_build_inputs.py fetch)
fi

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) did not answer" >&2; exit 1; fi
echo "fetch_data.sh: done"
