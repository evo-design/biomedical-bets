#!/usr/bin/env bash
# Download every public input used by analysis/dcr3-lifespan.
#
# Destinations follow shared/paths.py:
#   PUBLIC = ${BB_PUBLIC:-${BB_DATA:-data}/public}       shared public resources (HGNC)
#   DL     = ${BB_DATA:-data}/dcr3-lifespan/dl           inputs specific to this bet
# Run from the repository root. Files that already exist and are non-empty are skipped, so local copies of the same
# public files can be placed there first to avoid downloading them again. All inputs are open access.
#
#   bash analysis/dcr3-lifespan/fetch_data.sh               # download what is missing (about 1.1 GB)
#   CHECK_ONLY=1 bash analysis/dcr3-lifespan/fetch_data.sh  # only check that a sample of URLs answers
#
# Versions: TOGA human (hg38) reference release as served on December 26, 2026 (681 assemblies, listed in
# toga_assemblies.txt); NCBI Datasets v2 and E-utilities responses of December 27, 2026; AnAge build 15; Upham et al. 2019 MamPhy node-dated DNA-only MCC tree (v2); HGNC complete set
# retrieved December 22, 2026; UCSC 447-way tree; Vincze et al. 2022 data.csv (GitHub). md5 checksums of the copies used are in the README.
set -euo pipefail

A=analysis/dcr3-lifespan
DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/dcr3-lifespan/dl"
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

# ---------------------------------------------------------------- Zoonomia 447-way substitution-scaled tree (UCSC)
get "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/cactus447way/hg38.447way.scientificNames.nh.txt" \
    "$DL/zoonomia/hg38.447way.scientificNames.nh.txt"

# ---------------------------------------------------------------- Vincze et al. 2022 zoo life expectancy (data.csv)
get "https://raw.githubusercontent.com/OrsolyaVincze/VinczeEtal2021Nature/main/data.csv" "$DL/vincze2022/data.csv"

# ---------------------------------------------------------------- HGNC complete set (gene symbols)
get "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt" \
    "$PUB/data/hgnc/hgnc_complete_set.tsv"

# ---------------------------------------------------------------- NCBI RefSeq responses for the check in step 05
# Ortholog lists of TNFRSF6B (Gene ID 8771) and ARL5A (26225), product reports of human TNFRSF6B and of the TNFRSF6B
# gene models in the five TOGA-lost species that NCBI annotates, and the FASTA headers of their proteins (retrieved
# December 27, 2026). NCBI revises these lists, so a new download may differ; 05_refseq.py checks each file against
# the md5 of the copy used for the page and stops if it differs.
NCBI="$DATA/dcr3-lifespan/ncbi"
DS=https://api.ncbi.nlm.nih.gov/datasets/v2
for gid in 8771 26225; do
  get "$DS/gene/id/$gid/orthologs?page_size=1000" "$NCBI/orthologs_$gid.json"; sleep 0.4
done
for gid in 8771 102544787 103069573 105886771 116147336 143680703; do
  get "$DS/gene/id/$gid/product_report" "$NCBI/product_$gid.json"; sleep 0.4
done
get "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&id=XP_006209772.3,XP_007462333.1,XP_023367764.1,XP_031289276.2,XP_077013275.1&rettype=fasta" \
    "$NCBI/fasta_tnfrsf6b_lost_5.txt"

echo "fetch_data: done"
