#!/usr/bin/env bash
# Download every public input used by analysis/gypb-hba1c.
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/gypb-hba1c/dl
# Run from the repository root. Files that already exist and are non-empty are skipped, so a second run downloads
# nothing. All inputs are open-access public summary statistics or public web APIs; none needs a login or a data
# access agreement.
#
#   bash analysis/gypb-hba1c/fetch_data.sh               # download what is missing (about 1.5 GB, mostly MAGIC)
#   CHECK_ONLY=1 bash analysis/gypb-hba1c/fetch_data.sh  # only check that the file URLs answer
#
# Million Veteran Program (MVP), FinnGen and Pan-UK Biobank files are bgzipped and tabix-indexed on their public
# servers, so only the rows needed are read by remote tabix query at the exact variant positions. The MAGIC 2021
# files have no index, so they are downloaded whole (kept) and the target rows are extracted to small *_rows.tsv
# files.
#
# Needs curl, tabix (htslib; BB_TABIX to override), awk, zcat and Python (BB_PYTHON, default python3).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/gypb-hba1c/dl"
PY="${BB_PYTHON:-python3}"
TABIX="${BB_TABIX:-tabix}"
CHECK_ONLY="${CHECK_ONLY:-0}"
A=analysis/gypb-hba1c
FAILED=0

check() {  # check URL: ask for the first byte
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

get() {  # get URL DEST   (resumes partial downloads; checks the final size against Content-Length)
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  local size have
  size=$(curl -sIL --max-time 120 "$url" | awk 'tolower($1)=="content-length:"{s=$2+0} END{print s+0}')
  for attempt in $(seq 1 60); do
    have=$([ -f "$dest.part" ] && stat -c %s "$dest.part" || echo 0)
    if [ "$size" -gt 0 ] && [ "$have" -ge "$size" ]; then break; fi
    curl -sL -C - --retry 5 --retry-delay 10 --max-time 1800 -o "$dest.part" "$url" || echo "  curl attempt $attempt stopped; resuming" >&2
    if [ "$size" -eq 0 ]; then break; fi
    sleep 3
  done
  have=$(stat -c %s "$dest.part")
  if [ "$size" -gt 0 ] && [ "$have" -ne "$size" ]; then echo "download incomplete: $dest ($have of $size bytes)" >&2; exit 1; fi
  mv "$dest.part" "$dest"
}

region() {  # region URL DEST REGION...   remote tabix query; the file's first line (column names) goes on top
  local url="$1" dest="$2"; shift 2
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; check "$url.tbi"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "tabix $url $* -> $dest"
  local tmp; tmp=$(mktemp -d)
  curl -fsSL --retry 10 --retry-delay 20 --retry-connrefused --retry-all-errors -r 0-65535 -o "$tmp/head.gz" "$url"
  "$PY" -I -c "import sys,zlib; d=zlib.decompressobj(31).decompress(open(sys.argv[1],'rb').read()); print(d.split(b'\n')[0].decode().lstrip('#'))" \
    "$tmp/head.gz" > "$dest.part"
  local ok=0
  for attempt in 1 2 3 4 5 6 7 8; do   # public servers sometimes refuse connections; retry with back-off
    if ( cd "$tmp" && "$TABIX" "$url" "$@" > rows.tsv ); then ok=1; break; fi
    echo "  tabix attempt $attempt failed; retrying" >&2; sleep $((attempt * 15))
  done
  [ "$ok" = 1 ] || { echo "remote tabix failed for $url" >&2; exit 1; }
  [ -s "$tmp/rows.tsv" ] || { echo "remote tabix returned no rows for $url $*" >&2; exit 1; }
  cat "$tmp/rows.tsv" >> "$dest.part"
  rm -rf "$tmp"
  mv "$dest.part" "$dest"
}

# Variants (GRCh38 / GRCh37), with the allele that raises HbA1c:
#   rs7679687   4:144024031 / 4:144945184  G>T  T   the GYPB-region allele studied here
#   rs13134327  4:143738642 / 4:144659795  G>A  A   the published lead of the same HbA1c signal (Wheeler et al. 2017)
#   rs113373052 17:82739582 / 17:80697458  C>T  T   FN3K, non-glycaemic HbA1c variant (comparison)
#   rs17476364  10:69334748 / 10:71094504  T>C  T   HK1, red-cell HbA1c variant (calibrator)
#   rs857691    1:158656588 / 1:158626378  C>T  T   SPTA1, red-cell (calibrator)
#   rs4737009   8:41772887 / 8:41630405    G>A  A   ANK1, red-cell (calibrator)
#   rs855791    22:37066896 / 22:37462936  A>G  A   TMPRSS6, iron (calibrator)
#   rs1800562   6:26092913 / 6:26093141    G>A  G   HFE, iron (calibrator)
#   rs10830963  11:92975544 / 11:92708710  C>G  G   MTNR1B, glycaemic (calibrator)
#   rs7903146   10:112998590 / 10:114758349 C>T T   TCF7L2, glycaemic (calibrator)
#   rs4607517   7:44196069 / 7:44235668    G>A  A   GCK, glycaemic (calibrator)
POS38="4:144024031-144024031 4:143738642-143738642 17:82739582-82739582 10:69334748-69334748 1:158656588-158656588 8:41772887-41772887 22:37066896-37066896 6:26092913-26092913 11:92975544-92975544 10:112998590-112998590 7:44196069-44196069"
POS37="4:144945184-144945184 4:144659795-144659795 17:80697458-80697458 10:71094504-71094504 1:158626378-158626378 8:41630405-41630405 22:37462936-37462936 6:26093141-26093141 11:92708710-92708710 10:114758349-114758349 7:44235668-44235668"
KEYS37="4:144945184,4:144659795,17:80697458,10:71094504,1:158626378,8:41630405,22:37462936,6:26093141,11:92708710,10:114758349,7:44235668"

# ------------------------------------------------ MVP (Verma et al. 2024), GWAS Catalog harmonised files (GRCh38)
# European-ancestry analyses: HbA1c, glucose (fasting status unknown), phecode 250.2 type 2 diabetes, phecode 250.23
# type 2 diabetes with ophthalmic manifestations, and red-cell indices (MCH, MCV, RDW, red-cell count, haemoglobin,
# MCHC, haematocrit).
EBI=http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics
MVP_EUR="GCST90475094 GCST90475332 GCST90475667 GCST90475673 GCST90475446 GCST90475470 GCST90476361 GCST90476349 GCST90475376 GCST90475458 GCST90475341"
for acc in $MVP_EUR; do
  n=${acc#GCST}; lo=$(( (10#$n - 1) / 1000 * 1000 + 1 )); hi=$(( lo + 999 ))
  M=$(printf "%s/GCST%08d-GCST%08d/%s/harmonised" "$EBI" "$lo" "$hi" "$acc")
  get    "$M/$acc.h.tsv.gz-meta.yaml" "$DL/mvp/$acc.h.tsv.gz-meta.yaml"
  region "$M/$acc.h.tsv.gz" "$DL/mvp/${acc}_rows.tsv" $POS38
done

# ------------------------------------------------ FinnGen release 12 (Kurki et al. 2023), public bucket (GRCh38)
FG=https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release
region "$FG/finngen_R12_T2D.gz" "$DL/finngen/finngen_R12_T2D_rows.tsv" $POS38
get "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/finngen_R12_manifest.tsv" "$DL/finngen/finngen_R12_manifest.tsv"

# ------------------------------------------------ Pan-UK Biobank (2020 release, flat files on AWS, GRCh37)
# European-ancestry columns: HbA1c (30750), glucose (30740), MCV (30040), haemoglobin (30020), phecode 250.2.
PAN=https://pan-ukb-us-east-1.s3.amazonaws.com
get "$PAN/sumstats_release/phenotype_manifest.tsv.bgz" "$DL/panukbb/phenotype_manifest.tsv.bgz"
for ph in biomarkers-30750-both_sexes-irnt biomarkers-30740-both_sexes-irnt continuous-30040-both_sexes-irnt continuous-30020-both_sexes-irnt phecode-250.2-both_sexes; do
  region "$PAN/sumstats_flat_files/$ph.tsv.bgz" "$DL/panukbb/${ph}_rows.tsv" $POS37
done

# ------------------------------------------------ MAGIC 2021 (Chen et al. 2021), European-ancestry files (GRCh37)
# GCST90002244 HbA1c; GCST90002232 fasting glucose; GCST90002238 fasting insulin. Whole files (no tabix index);
# target rows extracted below.
MG=$EBI/GCST90002001-GCST90003000
for acc in GCST90002244 GCST90002232 GCST90002238; do
  get "$MG/$acc/${acc}_buildGRCh37.tsv.gz-meta.yaml" "$DL/magic/${acc}_buildGRCh37.tsv.gz-meta.yaml"
  get "$MG/$acc/${acc}_buildGRCh37.tsv.gz" "$DL/magic/${acc}_buildGRCh37.tsv.gz"
  if [ "$CHECK_ONLY" != "1" ] && [ ! -s "$DL/magic/${acc}_rows.tsv" ]; then
    gzip -t "$DL/magic/${acc}_buildGRCh37.tsv.gz"
    zcat "$DL/magic/${acc}_buildGRCh37.tsv.gz" | awk -v keys="$KEYS37" \
      'BEGIN{FS=OFS="\t"; n=split(keys,a,","); for(i=1;i<=n;i++) k[a[i]]=1} NR==1{print; next} (($1":"$2) in k){print}' \
      > "$DL/magic/${acc}_rows.tsv.part"
    mv "$DL/magic/${acc}_rows.tsv.part" "$DL/magic/${acc}_rows.tsv"
    echo "rows $DL/magic/${acc}_rows.tsv ($(($(wc -l < "$DL/magic/${acc}_rows.tsv") - 1)) rows)"
  fi
done

# ------------------------------------------------ public web APIs (Ensembl REST LD)
if [ "$CHECK_ONLY" != "1" ]; then
  "$PY" "$A/00_fetch_api.py"
fi

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "fetch_data.sh: done"
