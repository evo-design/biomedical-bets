#!/usr/bin/env bash
# Download every public input used by analysis/stk10-lymphocytes.
#
# Destination: DL = ${BB_DATA:-data}/stk10-lymphocytes/dl (see shared/paths.py). Run from the repository root.
# Files that already exist and are non-empty are kept, so a second run downloads nothing. Every input is an open
# public resource (web API, public bucket or FTP); none needs a login. About 30 MB in total.
#
#   bash analysis/stk10-lymphocytes/fetch_data.sh
#
# Large summary-statistic files are bgzipped and tabix-indexed, so only the rows around STK10 (or PCSK9, the
# calibration control) are read, by remote tabix query. The FinnGen release 13 loss-of-function burden file
# (550 MB) is streamed once and only the STK10 rows are kept.
#
# Needs curl, the tabix command (htslib; BB_TABIX to override, default: tabix next to BB_PYTHON, else PATH) and
# Python (BB_PYTHON, default python3) for the API queries in 01_fetch_api.py.
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/stk10-lymphocytes/dl"
A=analysis/stk10-lymphocytes
PY="${BB_PYTHON:-python3}"
PYBIN="$(dirname "$(command -v "$PY")")"
TABIX="${BB_TABIX:-$( [ -x "$PYBIN/tabix" ] && echo "$PYBIN/tabix" || command -v tabix )}"

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --compressed --retry 10 --retry-delay 20 --retry-connrefused --retry-all-errors --max-time 1800 \
       -o "$dest.part" "$url"
  [ -s "$dest.part" ] || { echo "empty download: $url" >&2; exit 1; }
  mv "$dest.part" "$dest"
}

region() {  # region URL DEST CHROM START END: remote tabix query; the file's first line (column names) goes on top
  local url="$1" dest="$2" chrom="$3" start="$4" end="$5"
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "tabix $url $chrom:$start-$end -> $dest"
  local tmp; tmp=$(mktemp -d)
  curl -fsSL --retry 10 --retry-delay 20 --retry-connrefused --retry-all-errors -r 0-65535 -o "$tmp/head.gz" "$url"
  "$PY" -I -c "import sys,zlib; d=zlib.decompressobj(31).decompress(open(sys.argv[1],'rb').read()); print(d.split(b'\n')[0].decode().lstrip('#'))" \
    "$tmp/head.gz" > "$dest.part"
  local ok=0
  for attempt in 1 2 3 4 5; do
    # tabix saves the remote index in the working directory, so it runs inside the temporary folder.
    if ( cd "$tmp" && "$TABIX" "$url" "$chrom:$start-$end" > rows.tsv ); then ok=1; break; fi
    echo "  tabix attempt $attempt failed; retrying" >&2; sleep $((attempt * 20))
  done
  [ "$ok" = 1 ] || { echo "remote tabix failed for $url" >&2; exit 1; }
  [ -s "$tmp/rows.tsv" ] || { echo "remote tabix returned no rows for $url $chrom:$start-$end" >&2; exit 1; }
  cat "$tmp/rows.tsv" >> "$dest.part"
  rm -rf "$tmp"
  mv "$dest.part" "$dest"
}

# STK10 (ENSG00000072786) window on GRCh38, as used for every cohort: chr5:172,042,079-172,188,411.
LO=172042079; HI=172188411

# ---------------------------------------------------------------- Genebass (UK Biobank exomes; Karczewski et al. 2022)
GB=https://main.genebass.org/api
get "$GB/phewas/ENSG00000072786?burdenSet=pLoF" "$DL/genebass/phewas_STK10_pLoF.json"
get "$GB/gene/ENSG00000072786/variant-qc" "$DL/genebass/variant_qc_STK10.json"
get "$GB/gene/ENSG00000072786/variant-associations/continuous-30120-both_sexes--irnt" \
    "$DL/genebass/variant_assoc_STK10_30120.json"

# ---------------------------------------------------------------- FinnGen release 12 lab values (Kanta) and LD
G12=https://storage.googleapis.com/finngen-public-data-r12
region "$G12/lab_values/summary_stats/finngen_R12_3019198.gz" "$DL/finngen/r12_3019198_lymphocyte_count_STK10.tsv" 5 $LO $HI
region "$G12/lab_values/summary_stats/finngen_R12_3002030.gz" "$DL/finngen/r12_3002030_lymphocyte_pct_STK10.tsv" 5 $LO $HI
# LD server, SISu v4.2 panel: variants with r2 >= 0.5 to the frameshift 5:172093772 AG>A within 200 kb.
get "https://api.finngen.fi/api/ld?variant=5:172093772:AG:A&panel=sisu42&window=200000&r2_thresh=0.5" \
    "$DL/finngen/ld_172093772_sisu42_w200k_r2ge0.5.json"

# ---------------------------------------------------------------- FinnGen release 13 loss-of-function burden
G13=https://storage.googleapis.com/finngen-public-data-r13/lof
get "$G13/data/finngen_R13_lof_variants.txt" "$DL/finngen/r13_lof_variants.txt"
get "$G13/finngen_R13_lof_readme" "$DL/finngen/r13_lof_readme.txt"
if [ -s "$DL/finngen/r13_lof_STK10_rows.tsv" ]; then
  echo "have $DL/finngen/r13_lof_STK10_rows.tsv"
else
  echo "stream $G13/data/finngen_R13_lof.txt.gz (STK10 rows only)"
  curl -fsS --retry 10 --retry-delay 20 "$G13/data/finngen_R13_lof.txt.gz" | zcat \
    | awk -F'\t' 'NR==1 || $4 ~ /^STK10\./' > "$DL/finngen/r13_lof_STK10_rows.tsv.part"
  [ "$(wc -l < "$DL/finngen/r13_lof_STK10_rows.tsv.part")" -gt 1 ] || { echo "no STK10 rows in R13 LoF file" >&2; exit 1; }
  mv "$DL/finngen/r13_lof_STK10_rows.tsv.part" "$DL/finngen/r13_lof_STK10_rows.tsv"
fi

# ---------------------------------------------------------------- Genes & Health exomes (GWAS Catalog harmonised files)
# Kim et al. 2026: lymphocyte count GCST90727334, neutrophil count GCST90727339, white cell count GCST90727370,
# and LDL cholesterol GCST90727331 for the PCSK9 calibration control (PCSK9 window chr1:55,039,445-55,064,852).
GC=http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90727001-GCST90728000
for acc in GCST90727334 GCST90727339 GCST90727370; do
  region "$GC/$acc/harmonised/$acc.h.tsv.gz" "$DL/gh/${acc}_STK10.tsv" 5 $LO $HI
done
region "$GC/GCST90727331/harmonised/GCST90727331.h.tsv.gz" "$DL/gh/GCST90727331_PCSK9.tsv" 1 55039445 55064852

# ---------------------------------------------------------------- BioBank Japan lymphocyte count (pheweb.jp, GRCh37)
get "https://pheweb.jp/api/region/Lym/lz-results/?filter=analysis%20in%203%20and%20chromosome%20in%20%20'5'%20and%20position%20ge%20171469077%20and%20position%20le%20171615390" \
    "$DL/bbj/Lym_STK10_region.json"
get "https://pheweb.jp/api/phenotypes.json" "$DL/bbj/phenotypes.json"   # sample size of each phenotype

# ---------------------------------------------------------------- IMPC (Stk10 knockout, CCP-IMG)
IM=https://www.ebi.ac.uk/mi/impc/solr
get "$IM/statistical-result/select?q=marker_symbol:Stk10&rows=20000&wt=json" "$DL/impc/stat_results_Stk10.json"

# ---------------------------------------------------------------- API queries that depend on the files above:
# IMPC per-animal haematology, Ensembl VEP annotation (LOFTEE) of the cohort variants, ChEMBL STK10 binding data.
"$PY" "$A/01_fetch_api.py"

echo "fetch_data.sh done"
