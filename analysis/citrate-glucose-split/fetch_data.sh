#!/usr/bin/env bash
# Download every public input used by analysis/citrate-glucose-split.
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/citrate-glucose-split/dl
# Run from the repository root. Files that already exist and are non-empty are skipped, so a second run downloads
# nothing. All inputs are open-access summary statistics, supplementary tables or public web APIs; none needs a login.
#
#   bash analysis/citrate-glucose-split/fetch_data.sh               # download what is missing
#   CHECK_ONLY=1 bash analysis/citrate-glucose-split/fetch_data.sh  # only check that the large files answer
#
# Optional local copies (used instead of downloading when the file is there):
#   MAGIC_CACHE   directory holding MAGIC1000G_FG_EUR.tsv.gz and MAGIC1000G_2hGlu_EUR.tsv.gz
#   SUPP_CACHE    directory holding 41588_2025_2355_MOESM4_ESM.xlsx (or zoodsma_MOESM4_ESM.xlsx)
#
# Needs curl, tabix (htslib with remote-file support; BB_TABIX to override) and Python 3 (BB_PYTHON).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/citrate-glucose-split/dl"
A=analysis/citrate-glucose-split
CHECK_ONLY="${CHECK_ONLY:-0}"
PY="${BB_PYTHON:-python3}"
PYBIN="$(dirname "$(command -v "$PY")")"
TABIX="${BB_TABIX:-$( [ -x "$PYBIN/tabix" ] && echo "$PYBIN/tabix" || command -v tabix )}"
FAILED=0
mkdir -p "$DL"/{panukb,magic,supp,gwascat,api}

check() {  # check URL: ask for the first byte
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 -A "Mozilla/5.0" "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

rtabix() {  # rtabix URL DEST REGION...: remote tabix query, retried; the file's first line is kept as the header
  local url="$1" dest="$2" ok=0 tmp; shift 2
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; check "$url.tbi"; return 0; fi
  [ -s "$dest" ] && return 0
  echo "tabix $url -> $dest"
  tmp=$(mktemp -d)
  # Both file types keep column names as an unprefixed first line, which tabix does not return: read the first
  # compressed block and keep its first line.
  curl -fsSL --retry 10 --retry-delay 20 --retry-connrefused -r 0-65535 -o "$tmp/head.gz" "$url"
  "$PY" -I -c "import sys,zlib; d=zlib.decompressobj(31).decompress(open(sys.argv[1],'rb').read()); print(d.split(b'\n')[0].decode())" \
    "$tmp/head.gz" > "$tmp/out.tsv"
  for attempt in 1 2 3 4 5 6; do
    if ( cd "$tmp" && "$TABIX" "$url" "$@" > rows.tsv ); then ok=1; break; fi
    echo "  tabix attempt $attempt failed; retrying" >&2; sleep $((attempt * 15))
  done
  [ "$ok" = 1 ] || { echo "remote tabix failed for $url" >&2; exit 1; }
  [ -s "$tmp/rows.tsv" ] || { echo "remote tabix returned no rows for $url" >&2; exit 1; }
  cat "$tmp/rows.tsv" >> "$tmp/out.tsv"
  mv "$tmp/out.tsv" "$dest"; rm -rf "$tmp"
}

# ---------------------------------------------------------------- Pan-UK Biobank (GRCh37), per-phenotype flat files
# glucose (biomarker field 30740), HbA1c (30750), mean corpuscular haemoglobin (30050), ICD-10 E11 (type 2 diabetes).
# Regions: chr16:200,000-400,000 (FAM234A, alpha-globin cluster) and chr5:14,600,000-15,400,000 (ANKH). Narrow remote
# windows can come back empty on these files, so whole regions are read and filtered later.
PANUKB=https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files
for t in biomarkers-30740-both_sexes-irnt biomarkers-30750-both_sexes-irnt continuous-30050-both_sexes-irnt \
         icd10-E11-both_sexes; do
  rtabix "$PANUKB/$t.tsv.bgz" "$DL/panukb/$t.regions.tsv" 16:200000-400000 5:14600000-15400000
done

# ---------------------------------------------------------------- Exome-wide citrate GWAS (UK Biobank, GRCh38)
# GCST90497196 (Zoodsma et al. 2025, harmonised): rows at ANKH p.Arg187Gln (rs146886108, chr5:14,751,196) and
# rs17250977 (chr5:14,753,636).
EBI=http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics
rtabix "$EBI/GCST90497001-GCST90498000/GCST90497196/harmonised/GCST90497196.h.tsv.gz" \
  "$DL/gwascat/GCST90497196_points.tsv" 5:14751196-14751196 5:14753636-14753636

# ---------------------------------------------------------------- MAGIC 2021 European summary statistics
# Fasting glucose and two-hour glucose (Chen et al. 2021); about 0.65 GB each, read once and reduced to the variants
# used here.
SNPS='rs190196077|rs17250977|rs146886108|rs9940149'
for tr in FG 2hGlu; do
  f=MAGIC1000G_${tr}_EUR.tsv.gz
  dest="$DL/magic/${tr}_points.tsv"
  if [ "$CHECK_ONLY" = "1" ]; then check "https://www.magicinvestigators.org/downloads/$f"; continue; fi
  [ -s "$dest" ] && continue
  if [ -n "${MAGIC_CACHE:-}" ] && [ -s "$MAGIC_CACHE/$f" ]; then src="$MAGIC_CACHE/$f"
  else
    src="$DL/magic/$f"
    [ -s "$src" ] || curl -fsSL --retry 5 --retry-delay 20 -o "$src.part" "https://www.magicinvestigators.org/downloads/$f"
    [ -s "$src" ] || mv "$src.part" "$src"
  fi
  echo "reduce $src -> $dest"
  gzip -dc "$src" | awk -F'\t' -v re="^($SNPS)\$" 'NR == 1 || $1 ~ re' > "$dest.part"
  [ "$(wc -l < "$dest.part")" -ge 2 ] || { echo "no rows for the variants in $src" >&2; exit 1; }
  mv "$dest.part" "$dest"
done

# ---------------------------------------------------------------- Supplementary tables of Zoodsma et al. 2025
# Supplementary Data (MOESM4, 38 MB): Supplementary Table 5 (fine-mapping) and Supplementary Table 8 (gene burden).
SUPP=https://static-content.springer.com/esm/art%3A10.1038%2Fs41588-025-02355-3/MediaObjects/41588_2025_2355_MOESM4_ESM.xlsx
dest="$DL/supp/41588_2025_2355_MOESM4_ESM.xlsx"
if [ "$CHECK_ONLY" = "1" ]; then check "$SUPP"
elif [ ! -s "$dest" ]; then
  if [ -n "${SUPP_CACHE:-}" ] && [ -s "$SUPP_CACHE/41588_2025_2355_MOESM4_ESM.xlsx" ]; then
    cp "$SUPP_CACHE/41588_2025_2355_MOESM4_ESM.xlsx" "$dest"
  elif [ -n "${SUPP_CACHE:-}" ] && [ -s "$SUPP_CACHE/zoodsma_MOESM4_ESM.xlsx" ]; then
    cp "$SUPP_CACHE/zoodsma_MOESM4_ESM.xlsx" "$dest"
  else
    curl -fsSL --retry 5 --retry-delay 20 -A "Mozilla/5.0" -o "$dest.part" "$SUPP"
    mv "$dest.part" "$dest"
  fi
fi

# ---------------------------------------------------------------- public web APIs (Genebass, All of Us all-by-all)
if [ "$CHECK_ONLY" != "1" ]; then
  "$PY" -I "$A/00_fetch_api.py"
fi

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "fetch_data.sh: done"
