#!/usr/bin/env bash
# Download every public input used by analysis/lost-genes-lifespan.
#
# Destinations follow shared/paths.py:
#   PUBLIC = ${BB_PUBLIC:-${BB_DATA:-data}/public}       shared public resources (HGNC)
#   DL     = ${BB_DATA:-data}/lost-genes-lifespan/dl     inputs specific to this bet
# Run from the repository root. Files that already exist and are non-empty are skipped, so local copies of the same
# public files can be placed there first to avoid downloading them again. All inputs are open access.
#
#   bash analysis/lost-genes-lifespan/fetch_data.sh               # download what is missing (about 1.1 GB)
#   CHECK_ONLY=1 bash analysis/lost-genes-lifespan/fetch_data.sh  # only check that a sample of URLs answers
#
# Versions: TOGA human (hg38) reference release as served on December 26, 2026 (681 assemblies, listed in
# toga_assemblies.txt); AnAge build 15; Upham et al. 2019 MamPhy node-dated DNA-only MCC tree (v2); HGNC complete set
# retrieved December 22, 2026. md5 checksums of the copies used are in the README. The NCBI responses used by step 04
# come from ncbi_responses_20261227.tar.xz and ncbi_responses_20261228.tar.xz in this folder (unpacked below).
set -euo pipefail

A=analysis/lost-genes-lifespan
DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/lost-genes-lifespan/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  ${url:0:110}" ;; *) echo "FAIL $code  ${url:0:110}" >&2; exit 1 ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  ${url:0:110} -> $dest"
  curl -fsSL --retry 5 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# ---------------------------------------------------------------- TOGA, human hg38 reference (Kirilenko et al. 2023)
# Per assembly: loss_summ_data.tsv.gz (gene-level classes I, PI, UL, L, M, PM, PG); overview.table.tsv has species
# names and assembly contig N50.
TOGA=https://genome.senckenberg.de/download/TOGA/human_hg38_reference
get "$TOGA/overview.table.tsv" "$DL/toga_hg38/overview.table.tsv"
n=0
while read -r p; do
  [ -z "$p" ] && continue
  if [ "$CHECK_ONLY" = "1" ] && [ "$n" -ge 3 ]; then break; fi
  get "$TOGA/$p/loss_summ_data.tsv.gz" "$DL/toga_hg38/$p/loss_summ_data.tsv.gz"
  n=$((n + 1))
done < "$A/toga_assemblies.txt"
echo "TOGA assemblies listed: $(grep -c . "$A/toga_assemblies.txt")"
# TOGA's list of genes present in the placental ancestor (used for the ancestral-gene restriction)
get "https://raw.githubusercontent.com/hillerlab/TOGA/master/TOGAInput/human_hg38/Ancestral_placental.txt" \
    "$DL/toga_ref/Ancestral_placental.txt"

# ---------------------------------------------------------------- AnAge build 15 (Human Ageing Genomic Resources)
get "https://genomics.senescence.info/species/dataset.zip" "$DL/anage/dataset.zip"
if [ "$CHECK_ONLY" != "1" ] && [ ! -s "$DL/anage/anage_data.txt" ]; then
  unzip -o -q "$DL/anage/dataset.zip" anage_data.txt -d "$DL/anage"
fi

# ---------------------------------------------------------------- Upham, Esselstyn and Jetz 2019 mammal time tree
MP=https://raw.githubusercontent.com/n8upham/MamPhy_v1/master/_DATA
get "$MP/MamPhy_fullPosterior_BDvr_DNAonly_4098sp_topoFree_NDexp_MCC_v2_target.tre" \
    "$DL/upham2019/MamPhy_fullPosterior_BDvr_DNAonly_4098sp_topoFree_NDexp_MCC_v2_target.tre"
get "$MP/taxonomy_mamPhy_5911species_toPublish.csv" "$DL/upham2019/taxonomy_mamPhy_5911species_toPublish.csv"

# ---------------------------------------------------------------- HGNC complete set (gene symbols)
get "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt" \
    "$PUB/data/hgnc/hgnc_complete_set.tsv"

# ---------------------------------------------------------------- NCBI responses for the RefSeq check (step 04)
# The NCBI Datasets v2 and E-utilities responses are kept in the analysis folder, because RefSeq changes over time:
# 58 retrieved on December 27, 2026, and 4 for IL40 retrieved on December 28, 2026. Step 04 reads only these local
# copies (NCBI_REFRESH=1 re-queries NCBI).
# Each archive is checked and unpacked when one of its files is missing.
unpack_ncbi() {  # unpack_ncbi ARCHIVE SHA256 MEMBER
  local archive="$1" sha="$2" member="$3"
  if [ "$CHECK_ONLY" != "1" ] && [ ! -s "$DATA/lost-genes-lifespan/$member" ]; then
    echo "$sha  $archive" | sha256sum -c -
    mkdir -p "$DATA/lost-genes-lifespan"
    tar -xJf "$archive" -C "$DATA/lost-genes-lifespan"
  fi
}
unpack_ncbi "$A/ncbi_responses_20261227.tar.xz" 75d729147e96c61fa6ddd6a6e5f40d60263b6ccc206a43522f70a0e746d73655 \
  ncbi/fasta_XP_004921277.2_12.txt
unpack_ncbi "$A/ncbi_responses_20261228.tar.xz" c367a9b1e4c56baa127a6846c11138a1454445d326fb9e7d746f509dc4b3d7d1 \
  ncbi/orthologs_100141515.json

echo "fetch_data: done"
