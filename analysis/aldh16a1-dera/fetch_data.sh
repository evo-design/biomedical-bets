#!/usr/bin/env bash
# Download every public input used by analysis/aldh16a1-dera.
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/aldh16a1-dera/dl
# Run from the repository root. Files that already exist and are non-empty are skipped, so a second run downloads
# nothing. All inputs are open access; none needs a login or a data access agreement. About 5.6 GB in all, 4.9 GB of
# it the CPTAC RNA archive (only its gene TPM table and sample sheet are read).
#
#   bash analysis/aldh16a1-dera/fetch_data.sh               # download what is missing
#   CHECK_ONLY=1 bash analysis/aldh16a1-dera/fetch_data.sh  # only check that the sources answer
#
# Optional local copies, linked instead of downloaded when the file is there (the analysis used copies downloaded
# between December 22 and 29, 2026):
#   CPTAC_CACHE    directory holding the PDC pan-cancer archives Proteome_BCM_GENCODE_v34_harmonized_v1.zip and
#                  RNA_Broad_v1.zip
#   TC_CACHE       directory holding depmap_24Q4/raw/, ccle_proteomics_nusinow2020/raw/, procan_depmapsanger_2022/raw/,
#                  hgnc_20261218/, mane_v1.5/, opencell_2022/raw/, and humap3_20240922/raw/
#   HIPSCI_CACHE   directory holding the eLife 2020 HipSci source data (elife-57390-fig*-data*.xls) and subset.zip
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/aldh16a1-dera/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
CPTAC_CACHE="${CPTAC_CACHE:-}"
TC_CACHE="${TC_CACHE:-}"
HIPSCI_CACHE="${HIPSCI_CACHE:-}"
FAILED=0

check() {  # check URL: ask for the first byte
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

get() {  # get URL DEST [CACHED_COPY]: link the cached copy if present, else download
  local url="$1" dest="$2" cache="${3:-}"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  if [ -n "$cache" ] && [ -s "$cache" ]; then ln -sfn "$cache" "$dest"; echo "link $cache -> $dest"; return 0; fi
  echo "get  $url -> $dest"
  curl -fsSL --retry 10 --retry-delay 20 --retry-connrefused --retry-all-errors -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
  sleep 0.5
}

pdc() {  # pdc FILE_UUID DEST [CACHED_COPY]: Proteomic Data Commons public file (signed URL fetched first)
  local uuid="$1" dest="$2" cache="${3:-}" api="https://pdc.cancer.gov/pdcapi/file/signedURLFromUuid/$1"
  if [ "$CHECK_ONLY" = "1" ]; then check "$api"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  if [ -n "$cache" ] && [ -s "$cache" ]; then ln -sfn "$cache" "$dest"; echo "link $cache -> $dest"; return 0; fi
  local url
  url=$(curl -fsSL --retry 5 --max-time 120 "$api" | python3 -c 'import json,sys; print(json.load(sys.stdin)["data"])')
  echo "get  PDC $uuid -> $dest"
  curl -fsSL --retry 10 --retry-delay 20 --retry-connrefused --retry-all-errors -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# ---------------------------------------------- CPTAC pan-cancer data (Proteomic Data Commons, PDC pan-cancer files)
# Harmonized BCM proteome (GENCODE v34 gene-level log2 abundance; ten tumor cohorts and eight adjacent normal sets),
# Broad RNA-seq (RSEM gene TPM and sample descriptions), and BCM whole-exome gene-level copy-number log2 ratios.
pdc 06d29d79-6b87-41ab-9e7c-6e3da1ba9ca9 "$DL/pdc/Proteome_BCM_GENCODE_v34_harmonized_v1.zip" \
    "$CPTAC_CACHE/Proteome_BCM_GENCODE_v34_harmonized_v1.zip"
pdc 27c810b4-3654-4bb3-97aa-19b14577601a "$DL/pdc/RNA_Broad_v1.zip" "$CPTAC_CACHE/RNA_Broad_v1.zip"
pdc cd687734-6edb-46b6-bbf5-68d9b9720013 "$DL/pdc/CNV_BCM_v1.zip"

# ---------------------------------------------- Gene references
# MANE Select v1.5 summary (NCBI RefSeq / EMBL-EBI): Ensembl gene to symbol for the RNA table
get "https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5/MANE.GRCh38.v1.5.summary.txt.gz" \
    "$DL/ref/MANE.GRCh38.v1.5.summary.txt.gz" "$TC_CACHE/mane_v1.5/MANE.GRCh38.v1.5.summary.txt.gz"
# HGNC complete set (snapshot of December 18, 2026; the live file is uncompressed and changes over time)
if [ "$CHECK_ONLY" = "1" ]; then
  check "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"
elif [ ! -s "$DL/ref/hgnc_complete_set.txt.gz" ]; then
  mkdir -p "$DL/ref"
  if [ -s "$TC_CACHE/hgnc_20261218/hgnc_complete_set.txt.gz" ]; then
    ln -sfn "$TC_CACHE/hgnc_20261218/hgnc_complete_set.txt.gz" "$DL/ref/hgnc_complete_set.txt.gz"
  else
    curl -fsSL --retry 10 "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt" \
      | gzip -n > "$DL/ref/hgnc_complete_set.txt.gz"
  fi
fi

# ---------------------------------------------- DepMap 24Q4 (figshare 27993248)
FS=https://ndownloader.figshare.com/files
get "$FS/51065297" "$DL/depmap/Model.csv" "$TC_CACHE/depmap_24Q4/raw/Model.csv"
get "$FS/51065489" "$DL/depmap/OmicsExpressionProteinCodingGenesTPMLogp1.csv" \
    "$TC_CACHE/depmap_24Q4/raw/OmicsExpressionProteinCodingGenesTPMLogp1.csv"
get "$FS/51065324" "$DL/depmap/OmicsCNGene.csv" "$TC_CACHE/depmap_24Q4/raw/OmicsCNGene.csv"
get "$FS/51065303" "$DL/depmap/OmicsAbsoluteCNGene.csv" "$TC_CACHE/depmap_24Q4/raw/OmicsAbsoluteCNGene.csv"
get "$FS/51064667" "$DL/depmap/CRISPRGeneEffect.csv" "$TC_CACHE/depmap_24Q4/raw/CRISPRGeneEffect.csv"   # Chronos

# ---------------------------------------------- Cell-line proteomes
# CCLE TMT proteome (Nusinow et al. 2020, Gygi lab), 378 samples in 42 ten-plexes
get "https://gygi.hms.harvard.edu/data/ccle/protein_quant_current_normalized.csv.gz" \
    "$DL/ccle/protein_quant_current_normalized.csv.gz" \
    "$TC_CACHE/ccle_proteomics_nusinow2020/raw/protein_quant_current_normalized.csv.gz"
# ProCan-DepMapSanger DIA proteome (Goncalves et al. 2022; figshare 19345397), 949 cell lines
get "$FS/34411172" "$DL/procan/ProCan-DepMapSanger_protein_matrix_8498_averaged.txt" \
    "$TC_CACHE/procan_depmapsanger_2022/raw/ProCan-DepMapSanger_protein_matrix_8498_averaged.txt"

# ---------------------------------------------- HipSci (Mirauta et al. 2020, eLife 9:e57390)
# Source data of Figures 1, 2, and 4 (PMC open-access copies) and the public genotype subset of the authors' repository
PMC=https://pmc-oa-opendata.s3.amazonaws.com/PMC7447446.1
for f in fig1-data1 fig1-data2 fig1-data3 fig2-data2; do
  get "$PMC/elife-57390-$f.xls" "$DL/hipsci/elife-57390-$f.xls" "$HIPSCI_CACHE/elife-57390-$f.xls"
done
get "https://raw.githubusercontent.com/hipsci/Elife2020/de97b0ea569fbc3326d580f81de1aeffc33eb8b7/data/Hipsci_genotype_subset.zip" \
    "$DL/hipsci/Hipsci_genotype_subset.zip" "$HIPSCI_CACHE/subset.zip"

# ---------------------------------------------- Complex resources
get "https://opencell.czbiohub.org/data/datasets/opencell-protein-interactions.csv" \
    "$DL/context/opencell-protein-interactions.csv" "$TC_CACHE/opencell_2022/raw/opencell-protein-interactions.csv"
get "https://humap3.proteincomplexes.org/static/downloads/humap3/hu.MAP3.0_complexes_wConfidenceScores_total15326_wGenenames_20240922.csv" \
    "$DL/context/hu.MAP3.0_complexes_wConfidenceScores_total15326_wGenenames_20240922.csv" \
    "$TC_CACHE/humap3_20240922/raw/hu.MAP3.0_complexes_wConfidenceScores_total15326_wGenenames_20240922.csv"

# ---------------------------------------------- Plasma DERA protein GWAS (Suhre et al. 2025, mass spectrometry)
# GWAS Catalog GCST90571175 (harmonised GRCh38), read remotely with tabix for two windows: around ALDH16A1 on
# chromosome 19 (rs13394) and the DERA cis window on chromosome 12. Plain HTTP (HTTPS to ftp.ebi.ac.uk is refused from
# some networks). The extracted rows are kept; tabix also leaves the file's index next to them.
GW=http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90571001-GCST90572000/GCST90571175/harmonised/GCST90571175.h.tsv.gz
PYBIN="$(dirname "$(command -v "${BB_PYTHON:-python3}")")"
TABIX="${BB_TABIX:-$( [ -x "$PYBIN/tabix" ] && echo "$PYBIN/tabix" || command -v tabix )}"
if [ "$CHECK_ONLY" = "1" ]; then
  check "$GW"
else
  mkdir -p "$DL/plasma"
  for reg in 19:49300000-49600000 12:15400000-16550000; do
    out="$DL/plasma/GCST90571175_${reg//[:-]/_}.tsv"
    if [ -s "$out" ]; then echo "have $out"; continue; fi
    echo "tabix $reg"
    ( cd "$DL/plasma" && "$TABIX" "$GW" "$reg" > "$(basename "$out").part" && mv "$(basename "$out").part" "$(basename "$out")" )
    sleep 1
  done
fi

if [ "$CHECK_ONLY" = "1" ]; then
  [ "$FAILED" = "0" ] || { echo "$FAILED sources did not answer" >&2; exit 1; }
  echo "all sources answered"
fi
