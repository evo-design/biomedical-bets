#!/usr/bin/env bash
# Download every public input used by analysis/igip-fibroblast-arrest.
#
# Destination: DL = ${BB_DATA:-data}/igip-fibroblast-arrest/dl (see shared/paths.py). Run from the repository root.
# Files that already exist and are non-empty are kept, so a second run downloads nothing. All inputs are open-access
# public files (GEO, PubMed Central, and journal supplements); none needs a login. About 165 MB in total.
#
#   bash analysis/igip-fibroblast-arrest/fetch_data.sh               # download what is missing
#   CHECK_ONLY=1 bash analysis/igip-fibroblast-arrest/fetch_data.sh  # only check that the URLs answer
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/igip-fibroblast-arrest/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0
GEO=https://ftp.ncbi.nlm.nih.gov/geo

check() {  # check URL: ask for the first byte
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

get() {  # get URL DEST [SHA256]
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ ! -s "$dest" ]; then
    mkdir -p "$(dirname "$dest")"
    echo "get  $url -> $dest"
    curl -fsSL --retry 10 --retry-delay 20 --retry-connrefused -o "$dest.part" "$url"
    mv "$dest.part" "$dest"
  fi
  if [ -n "${3:-}" ]; then echo "$3  $dest" | sha256sum -c --quiet; fi
}

# ------------------------------------------------ GEO series (count tables and series matrices)
# GSE130727 (Casella et al. 2019): IMR-90, WI-38, HAEC, and HUVEC, eight senescence models, gene counts
get "$GEO/series/GSE130nnn/GSE130727/suppl/GSE130727_RAW.tar" "$DL/GSE130727/GSE130727_RAW.tar"
get "$GEO/series/GSE130nnn/GSE130727/matrix/GSE130727-GPL16791_series_matrix.txt.gz" "$DL/GSE130727/GSE130727-GPL16791_series_matrix.txt.gz"
get "$GEO/series/GSE130nnn/GSE130727/matrix/GSE130727-GPL20301_series_matrix.txt.gz" "$DL/GSE130727/GSE130727-GPL20301_series_matrix.txt.gz"
# GSE63577 (Marthandan et al. 2016): replicative senescence of BJ, IMR-90, WI-38, HFF, and MRC-5 (Excel 97 counts)
get "$GEO/series/GSE63nnn/GSE63577/suppl/GSE63577_counts_rpkm_exvivo_jenage_data.xls.gz" "$DL/GSE63577/GSE63577_counts_rpkm_exvivo_jenage_data.xls.gz"
# GSE268487: LF1 lung fibroblasts, proliferating, quiescent, and replicatively senescent (HTSeq counts)
get "$GEO/series/GSE268nnn/GSE268487/suppl/GSE268487_pro_qui_sen_ft_counts.txt.gz" "$DL/GSE268487/GSE268487_pro_qui_sen_ft_counts.txt.gz"
# GSE227766: IMR-90 cycling, contact-inhibited, irradiated, and etoposide-treated, RNA-seq and ribosome profiling
get "$GEO/series/GSE227nnn/GSE227766/suppl/GSE227766_RAW.tar" "$DL/GSE227766/GSE227766_RAW.tar"
# GSE56293: BJ young and late passage (gene counts)
get "$GEO/series/GSE56nnn/GSE56293/suppl/GSE56293_RAW.tar" "$DL/GSE56293/GSE56293_RAW.tar"
get "$GEO/series/GSE56nnn/GSE56293/matrix/GSE56293_series_matrix.txt.gz" "$DL/GSE56293/GSE56293_series_matrix.txt.gz"
# GSE61130: IMR-90 ER:RAS, empty-vector arms with and without 4-hydroxytamoxifen (FPKM)
get "$GEO/series/GSE61nnn/GSE61130/suppl/GSE61130_FPKM_BRF1_RNASeq.xlsx" "$DL/GSE61130/GSE61130_FPKM_BRF1_RNASeq.xlsx" \
    bee72119d2cd6d170eabb7fbaedd556d9586a24f2734d37ae0ed53182e20d435
# GSE19018: IMR-90 young, senescent, and old non-senescent (Affymetrix HG-U133 Plus 2.0) and the GPL570 annotation
get "$GEO/series/GSE19nnn/GSE19018/matrix/GSE19018_series_matrix.txt.gz" "$DL/GSE19018/GSE19018_series_matrix.txt.gz"
get "$GEO/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz" "$DL/GPL570/GPL570.annot.gz"
# GSE226189: RNA-seq of dermal fibroblasts from 82 donors (gene counts), the lines of the donor proteome below
get "$GEO/series/GSE226nnn/GSE226189/suppl/GSE226189_RAW.tar" "$DL/GSE226189/GSE226189_RAW.tar"
get "$GEO/series/GSE226nnn/GSE226189/matrix/GSE226189_series_matrix.txt.gz" "$DL/GSE226189/GSE226189_series_matrix.txt.gz"

# ------------------------------------------------ Supplements
# Da Silva Fernandes et al. 2026, Nature Communications (PMC13582980): Supplementary Data 1 (proteome, including the
# equal-cell-number sheet) and 2 (transcriptome), IMR-90 replicative senescence stages
get "https://pmc-oa-opendata.s3.amazonaws.com/PMC13582980.1/41467_2026_77686_MOESM3_ESM.xlsx" \
    "$DL/dasilvafernandes2026/41467_2026_77686_MOESM3_ESM.xlsx" 07a16c4314d489041a3218fed299debb409d5d74bb20be457fba7222d5b552bd
get "https://pmc-oa-opendata.s3.amazonaws.com/PMC13582980.1/41467_2026_77686_MOESM4_ESM.xlsx" \
    "$DL/dasilvafernandes2026/41467_2026_77686_MOESM4_ESM.xlsx" 8b70b0e7a7328c1a3767f798433bb9e6635613e0270139b62d35303a0dfc23f2
# Tsitsipatis et al. 2022, Aging Cell (PMC9124301): Table S2, proteome of 82 donors' dermal fibroblasts
get "https://pmc-oa-opendata.s3.amazonaws.com/PMC9124301.1/ACEL-21-e13609-s002.xlsx" \
    "$DL/tsitsipatis2022/ACEL-21-e13609-s002.xlsx" 570876469dbda31f1f27c31ce3aa36cf5c096a9ee89a3a0e35f1138df2209dee
# GTEx v8 median TPM per tissue
get "https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz" \
    "$DL/gtex/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz" ee7201ff2f280b0de5657d4b08e9a240362d9757efed7f7bd5dba35a5f8617b8

# ------------------------------------------------ Protein database entries (JSON; these entries are updated over time,
# so they carry no checksum)
get "https://rest.uniprot.org/uniprotkb/A6NJ69.json" "$DL/uniprot/A6NJ69.json"
get "https://www.proteinatlas.org/ENSG00000182700.json" "$DL/hpa/ENSG00000182700.json"

# ------------------------------------------------ xlrd 2.0.1 (pure Python) reads the Excel 97 table of GSE63577; the
# pinned wheel is imported directly by 01_rna_contrasts.py
get "https://files.pythonhosted.org/packages/a6/0c/c2a72d51fe56e08a08acc85d13013558a2d793028ae7385448a6ccdfae64/xlrd-2.0.1-py2.py3-none-any.whl" \
    "$DL/pylib/xlrd-2.0.1-py2.py3-none-any.whl" 6a33ee89877bd9abc1158129f6e94be74e2679636b8a205b43b85206c3f0bbdd

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "fetch_data.sh: done"
