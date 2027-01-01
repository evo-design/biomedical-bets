#!/usr/bin/env bash
# Download the public inputs of the adipose-klb analysis. Run from the repository root:
#   bash analysis/adipose-klb/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/adipose-klb/fetch_data.sh    # only check that every URL answers
# Files land under ${BB_DATA:-data}/adipose-klb/{geo,emont,loft}/. Existing files are kept (a second run downloads
# nothing), so large files already on disk may be placed or linked there by hand. All inputs are open access.
# Sizes: GEO bulk series and platform tables about 200 MB; Emont et al. human single-nucleus counts (GSE176171) about
# 800 MB; Loft et al. single-nucleus archive on OSF 1.8 GB compressed (3.8 GB count matrix after unzipping).
set -euo pipefail
DATA="${BB_DATA:-data}/adipose-klb"
CHECK_ONLY="${CHECK_ONLY:-0}"
mkdir -p "$DATA/geo" "$DATA/emont" "$DATA/loft"
FTP=https://ftp.ncbi.nlm.nih.gov/geo

get() {  # get <url> <destination>
  if [ "$CHECK_ONLY" = "1" ]; then
    code=$(curl -sL --retry 3 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
    case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; exit 1 ;; esac
    return
  fi
  if [ -s "$2" ]; then echo "have $2"; return; fi
  echo "fetch $1"
  curl -fL --retry 5 --retry-delay 10 -o "$2.part" "$1"
  mv "$2.part" "$2"
}
series() {  # series <GSE> <file name> <matrix|suppl> <destination folder>
  local stub="${1:0:${#1}-3}nnn"
  get "$FTP/series/$stub/$1/$3/$2" "$4/$2"
}
platform() {  # platform <GPL> <annot|soft|table>: GEO annotation file, SOFT family file, or the platform table alone
  local stub="${1:0:${#1}-3}nnn"
  case "$2" in
    annot) get "$FTP/platforms/$stub/$1/annot/$1.annot.gz" "$DATA/geo/$1.annot.gz" ;;
    soft) get "$FTP/platforms/$stub/$1/soft/$1_family.soft.gz" "$DATA/geo/$1_family.soft.gz" ;;
    table) get "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=$1&targ=self&form=text&view=data" "$DATA/geo/$1_table.txt" ;;
  esac
}

# Early surgical cohort: subcutaneous fat RNA-seq before and 3 months after bypass or banding (Poitou et al. 2015)
series GSE65540 GSE65540_SAT_processed_counts.txt.gz suppl "$DATA/geo"
# Yoyo diet trial: baseline, after weight loss, after 4 weeks at stable weight (Vink et al. 2017; HuGene 1.1 ST)
series GSE77962 GSE77962_series_matrix.txt.gz matrix "$DATA/geo"
platform GPL11532 annot
# DiOGenes qPCR panel: baseline, after 8-week restriction, after 26-week maintenance (Montastier et al. 2015)
series GSE60946 GSE60946_series_matrix.txt.gz matrix "$DATA/geo"
platform GPL19141 table
# Prague two-colour arrays: basal, energy restriction, weight stabilisation (Capel et al. 2009)
series GSE11975 GSE11975_series_matrix.txt.gz matrix "$DATA/geo"
platform GPL1708 annot
# Late surgical cohort: women before and 2 and 5 years after gastric bypass (Clariom D)
series GSE199063 GSE199063_series_matrix.txt.gz matrix "$DATA/geo"
# Clariom D platform table is about 1 GB as text; keep only the probe set ID and gene_assignment columns (1 and 8)
if [ "$CHECK_ONLY" = "1" ]; then
  get "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL23126&targ=self&form=text&view=data" "$DATA/geo/GPL23126_genes.txt.gz"
elif [ ! -s "$DATA/geo/GPL23126_genes.txt.gz" ]; then
  echo "fetch GPL23126 platform table (ID and gene_assignment columns)"
  curl -fsL --retry 5 --retry-delay 10 "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL23126&targ=self&form=text&view=data" \
    | awk -F'\t' '{print $1 "\t" $8}' | gzip > "$DATA/geo/GPL23126_genes.txt.gz.part"
  mv "$DATA/geo/GPL23126_genes.txt.gz.part" "$DATA/geo/GPL23126_genes.txt.gz"
else
  echo "have $DATA/geo/GPL23126_genes.txt.gz"
fi
# Other late surgical series: 1 year after surgery (Illumina HT-12) and 2 years after bypass (Agilent two-colour)
series GSE72158 GSE72158_series_matrix.txt.gz matrix "$DATA/geo"
platform GPL10558 annot
series GSE66921 GSE66921_series_matrix.txt.gz matrix "$DATA/geo"
platform GPL13607 table

# Emont et al. 2022 human white adipose single-nucleus atlas
for f in GSE176171_Hs10X.counts.mtx.gz GSE176171_Hs10X.counts.barcodes.tsv.gz GSE176171_Hs10X.counts.features.tsv.gz \
         GSE176171_cell_metadata.tsv.gz; do
  series GSE176171 "$f" suppl "$DATA/emont"
done

# Loft et al. 2026 single-nucleus data (adipocytes, adipose progenitors and myeloid cells, three visits), OSF
# project gqdfz linked from the authors' code repository (github.com/madsen-lab/weight-loss-study). The archive is one
# zip; we keep only the five members used here.
LOFT_FILES="all_cells.visits aspc_adi_macro.cells aspc_adi_macro.genes aspc_adi_macro.annotation aspc_adi_macro.mtx"
need=0
for f in $LOFT_FILES; do [ -s "$DATA/loft/$f" ] || need=1; done
if [ "$CHECK_ONLY" = "1" ]; then
  get https://osf.io/gqdfz/download "$DATA/loft/loft_osf.zip"
elif [ "$need" = "1" ]; then
  get https://osf.io/gqdfz/download "$DATA/loft/loft_osf.zip"
  for f in $LOFT_FILES; do
    [ -s "$DATA/loft/$f" ] || unzip -o -j "$DATA/loft/loft_osf.zip" "*$f" -d "$DATA/loft/"
  done
else
  echo "have Loft single-nucleus files in $DATA/loft/"
fi
# Byte sizes of the five members used (OSF project gqdfz as downloaded on December 22, 2026; md5 sums in README.md).
if [ "$CHECK_ONLY" != "1" ]; then
  while read -r f bytes; do
    [ "$(stat -L -c %s "$DATA/loft/$f")" = "$bytes" ] \
      || { echo "Loft file $f differs in size from the version analyzed ($bytes bytes)" >&2; exit 1; }
  done <<'SIZES'
all_cells.visits 6162404
aspc_adi_macro.cells 3205194
aspc_adi_macro.genes 379257
aspc_adi_macro.annotation 4164351
aspc_adi_macro.mtx 3795290849
SIZES
fi
