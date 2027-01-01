#!/usr/bin/env bash
# Download every public input used by analysis/spp1-aortic-aneurysm (run from the repository root).
#
# Destination: DL = ${BB_DATA:-data}/spp1-aortic-aneurysm/dl (see shared/paths.py). Files that already exist and are
# non-empty are kept, so a second run downloads nothing. All inputs are open access.
#
#   bash analysis/spp1-aortic-aneurysm/fetch_data.sh               # download what is missing
#   CHECK_ONLY=1 bash analysis/spp1-aortic-aneurysm/fetch_data.sh  # only check that every source answers
#
# Variant of interest: rs1471401, chr4:87,853,188 A>G on GRCh38 (4:88,774,340 on GRCh37), 122 kb upstream of SPP1.
# Summary statistics are tabix-indexed on their public servers, so only the needed windows are read by remote tabix.
# Needs curl, gzip, awk, the tabix command (htslib; BB_TABIX to override), and for the eQTL Catalogue windows a
# Python with pyarrow, fsspec, and aiohttp (BB_PYTHON).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/spp1-aortic-aneurysm/dl"
A=analysis/spp1-aortic-aneurysm
TABIX="${BB_TABIX:-tabix}"
PY="${BB_PYTHON:-python3}"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0
FG=https://storage.googleapis.com/finngen-public-data-r12/summary_stats
PU=https://pan-ukb-us-east-1.s3.amazonaws.com
AAAGEN=https://csg.sph.umich.edu/willer/public/AAAgen2023/results/meta-AAAgen-final-sumstat.txt.gz
# eQTL Catalogue release 8 dataset metadata, pinned to the eQTL-Catalogue-resources commit of 7 December 2026 (the
# copy used here; md5 f9ebf7d4a92b6035a04a436b8a68c14e), so a later release cannot change the dataset selection.
EQ=https://raw.githubusercontent.com/eQTL-Catalogue/eQTL-Catalogue-resources/b7b994c85e1abed201b849f6515617cffed91604/data_tables/dataset_metadata_r8.tsv
OTURL="http://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output"
mkdir -p "$DL"/{finngen,panukb,aaagen,eqtlcat,ensembl,opentargets_26.12}

check() {  # check URL: a 1-byte range request must answer 200 or 206
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

get() {  # get URL DEST (whole file)
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  echo "get  $url -> $dest"
  curl -fsSL --retry 8 --retry-delay 15 --retry-all-errors --max-time 600 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

region() {  # region URL REGION DEST MODE: rows in REGION by remote tabix, with the header line on top, gzipped.
  # MODE = hash: the header is the '#' line printed by tabix -H (FinnGen); MODE = first: the header is the first line
  # of the bgzip stream (Pan-UKB flat files).
  local url="$1" reg="$2" dest="$3" mode="$4" tmp t
  if [ "$CHECK_ONLY" = "1" ]; then check "$url.tbi"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  echo "tabix $url $reg -> $dest"
  tmp=$(mktemp -d)
  for t in 1 2 3 4 5 6; do
    if (cd "$tmp" && rm -f hdr.tsv rows.tsv && case "$mode" in
          hash)  "$TABIX" -H "$url" | tail -1 > hdr.tsv && [ -s hdr.tsv ] ;;
          first) curl -fsS --max-time 120 -r 0-262143 -o head.gz "$url" \
                   && { (gzip -dc head.gz 2>/dev/null || true) | head -1 > hdr.tsv; } && [ -s hdr.tsv ] ;;
        esac && "$TABIX" "$url" "$reg" > rows.tsv); then
      break
    fi
    echo "retry $t for $url" >&2; sleep $((15 * t))
    [ "$t" = 6 ] && { echo "FAILED $url" >&2; rm -rf "$tmp"; exit 1; }
  done
  [ -s "$tmp/rows.tsv" ] || { echo "no rows in $reg for $url" >&2; rm -rf "$tmp"; exit 1; }
  cat "$tmp/hdr.tsv" "$tmp/rows.tsv" | gzip -n > "$dest.part"; mv "$dest.part" "$dest"; rm -rf "$tmp"
}

# ------------------------------------------------ FinnGen release R12, abdominal aortic aneurysm (I9_ABAORTANEUR)
# GRCh38; beta is for the ALT allele. Window chr4:87.70-88.25 Mb around SPP1 and its neighbors.
get "$FG/finngen_R12_manifest.tsv" "$DL/finngen/finngen_R12_manifest.tsv"
region "$FG/release/finngen_R12_I9_ABAORTANEUR.gz" "4:87700000-88250000" "$DL/finngen/I9_ABAORTANEUR_spp1_region.tsv.gz" hash

# ------------------------------------------------ Pan-UK Biobank (release 2020, GRCh37): phecode 442.11, AAA
get "$PU/sumstats_release/phenotype_manifest.tsv.bgz" "$DL/panukb/phenotype_manifest.tsv.bgz"
region "$PU/sumstats_flat_files/phecode-442.11-both_sexes.tsv.bgz" "4:88774340-88774340" \
       "$DL/panukb/phecode-442.11_rs1471401.tsv.gz" first

# ------------------------------------------------ AAAgen meta-analysis (Roychowdhury et al. 2023), GRCh37
# The public file is not indexed, so it is streamed once (about 1 GB) and only the window 4:88.70-88.95 Mb is kept.
if [ "$CHECK_ONLY" = "1" ]; then check "$AAAGEN"
elif [ -s "$DL/aaagen/aaagen_spp1_region_hg19.tsv.gz" ]; then echo "have $DL/aaagen/aaagen_spp1_region_hg19.tsv.gz"
else
  echo "stream $AAAGEN -> $DL/aaagen/aaagen_spp1_region_hg19.tsv.gz"
  curl -fsSL --retry 5 --retry-delay 30 --max-time 6000 "$AAAGEN" | gzip -dc \
    | awk -F'\t' 'NR==1{print; next} ($1=="4"||$1=="chr4") && $2>=88700000 && $2<=88950000' \
    | gzip -n > "$DL/aaagen/aaagen_spp1_region_hg19.tsv.gz.part"
  [ "$(gzip -dc "$DL/aaagen/aaagen_spp1_region_hg19.tsv.gz.part" | wc -l)" -gt 1000 ] \
    || { echo "AAAgen window has too few rows" >&2; exit 1; }
  mv "$DL/aaagen/aaagen_spp1_region_hg19.tsv.gz.part" "$DL/aaagen/aaagen_spp1_region_hg19.tsv.gz"
fi

# ------------------------------------------------ eQTL Catalogue release 8, SPP1 window, all bulk gene-level datasets
# fetch_eqtlcat.py selects the 171 bulk datasets of the release 8 metadata with gene-level quantification (RNA-seq
# gene expression, microarray, aptamer), reads chr4:87.70-88.25 Mb of each from its release 8 Parquet file
# (r8/sumstats/<study>/<dataset>/<dataset>.all.parquet, by HTTP range requests), keeps rows for SPP1, MEPE, IBSP, and
# DMP1, and writes the status of every dataset to eqtl_datasets.tsv. All 171 were read on 30 December 2026 (about
# 10 minutes with 6 threads); the run stops if any dataset is unavailable.
get "$EQ" "$DL/eqtlcat/dataset_metadata_r8.tsv"
if [ "$CHECK_ONLY" = "1" ]; then check "http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8/sumstats/QTS000019/QTD000356/QTD000356.all.parquet"
elif [ -s "$DL/eqtlcat/eqtlcat_r8_spp1_region.tsv.gz" ]; then echo "have $DL/eqtlcat/eqtlcat_r8_spp1_region.tsv.gz"
else "$PY" -I "$A/fetch_eqtlcat.py" "$DL/eqtlcat/dataset_metadata_r8.tsv" \
       "$DL/eqtlcat/eqtlcat_r8_spp1_region.tsv.gz" "$A/eqtl_datasets.tsv"
fi

# ------------------------------------------------ Ensembl REST (GRCh38): gene spans for the regional figure
for g in SPP1 MEPE IBSP DMP1 PKD2; do
  get "https://rest.ensembl.org/lookup/symbol/homo_sapiens/$g?content-type=application/json" "$DL/ensembl/gene_$g.json"
done

# ------------------------------------------------ Open Targets Platform 26.12 (bulk parquet)
# Release 26.12 is fixed: study has 2 parquet files, credible_set 1, credible_set_variant 20, colocalisation 200.
for spec in study:2 credible_set:1 credible_set_variant:20 colocalisation:200; do
  ds="${spec%%:*}"; n="${spec##*:}"
  if [ "$CHECK_ONLY" = "1" ]; then check "$OTURL/$ds/"; continue; fi
  mkdir -p "$DL/opentargets_26.12/$ds"
  have=$(find -L "$DL/opentargets_26.12/$ds" -maxdepth 1 -name '*.parquet' -size +0 2>/dev/null | wc -l)
  if [ "$have" -lt "$n" ]; then
    listing=$(curl -fsSL --retry 5 --retry-delay 20 --max-time 300 "$OTURL/$ds/")
    files=$(printf '%s\n' "$listing" | grep -o 'href="[^"/?]*\.parquet"' | sed 's/^href="//; s/"$//' | sort -u)
    [ -n "$files" ] || { echo "ERROR: no parquet files listed at $OTURL/$ds/" >&2; exit 1; }
    for f in $files; do
      dest="$DL/opentargets_26.12/$ds/$f"
      [ -s "$dest" ] && continue
      get "$OTURL/$ds/$f" "$dest"
    done
    have=$(find -L "$DL/opentargets_26.12/$ds" -maxdepth 1 -name '*.parquet' -size +0 | wc -l)
  fi
  echo "have $DL/opentargets_26.12/$ds ($have of $n parquet files)"
  [ "$have" -ge "$n" ] || { echo "ERROR: $ds incomplete" >&2; exit 1; }
done

if [ "$CHECK_ONLY" = "1" ]; then
  [ "$FAILED" = 0 ] || { echo "$FAILED source(s) did not answer" >&2; exit 1; }
  echo "all sources answer"
fi
