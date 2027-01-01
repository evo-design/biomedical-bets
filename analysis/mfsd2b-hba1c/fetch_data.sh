#!/usr/bin/env bash
# Download every public input used by analysis/mfsd2b-hba1c.
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/mfsd2b-hba1c/dl
# Run from the repository root. Files that already exist and are non-empty are skipped, so a second run downloads
# nothing. All inputs are open-access public summary statistics or public web APIs; none needs a login or a data
# access agreement.
#
#   bash analysis/mfsd2b-hba1c/fetch_data.sh               # download what is missing (about 1.4 GB, mostly MAGIC)
#   CHECK_ONLY=1 bash analysis/mfsd2b-hba1c/fetch_data.sh  # only check that the file URLs answer
#
# Million Veteran Program (MVP) and Pan-UK Biobank files are bgzipped and tabix-indexed on their public servers, so
# only the rows needed are read by remote tabix query. Pan-UK Biobank files return no rows for very narrow queries,
# so they are queried with a 600-kb window and the scripts pick the variant out of it. The MAGIC 2021 files have no
# index, so they are downloaded whole (kept) and the target rows are extracted to small *_rows.tsv files.
#
# Needs curl, tabix (htslib; BB_TABIX to override), awk, zcat and Python (BB_PYTHON, default python3).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/mfsd2b-hba1c/dl"
PY="${BB_PYTHON:-python3}"
TABIX="${BB_TABIX:-tabix}"
CHECK_ONLY="${CHECK_ONLY:-0}"
A=analysis/mfsd2b-hba1c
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
    rc=0
    curl -sL -C - --retry 5 --retry-delay 10 --max-time 1800 -o "$dest.part" "$url" || rc=$?
    if [ "$size" -eq 0 ]; then   # no Content-Length: a failed transfer cannot be checked by size, so stop here
      [ "$rc" -eq 0 ] || { echo "download failed (curl exit $rc) for $url" >&2; exit 1; }
      break
    fi
    [ "$rc" -eq 0 ] || echo "  curl attempt $attempt stopped (exit $rc); resuming" >&2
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

# Variants (GRCh38 / GRCh37):
#   rs145091408 2:24058053 / 2:24280923 C>G     the haplotype tag (G lowers HbA1c)
#   rs11887523  2:24013366 / 2:24236236 G>A     MFSD2B p.A60T, on the same haplotype
#   rs114686503 2:23885811 / 2:24108681 T>C     a third tag of the haplotype
#   rs7903146   10:112998590 / 10:114758349 C>T TCF7L2, glycaemic control
#   rs10830963  11:92975544 / 11:92708710 C>G   MTNR1B, glycaemic control
#   rs334       11:5227002 / 11:5248232 T>A     HBB sickle variant (HbS), red-cell control
#   rs1050828   X:153764217 (GRCh37) C>T        G6PD A- (G202A), red-cell control (MAGIC only; MVP files are autosomal)
POS38="2:23885811-23885811 2:24013366-24013366 2:24058053-24058053 10:112998590-112998590 11:5227002-5227002 11:92975544-92975544"
WIN37="2:23980000-24580000"

# ------------------------------------------------ MVP (Verma et al. 2024), GWAS Catalog harmonised files (GRCh38)
# African-ancestry analyses: HbA1c, glucose (fasting status unknown), phecode 250.2 type 2 diabetes, phecode 250.23
# type 2 diabetes with ophthalmic manifestations, and red-cell indices.
EBI=http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics
MVP_AFR="GCST90475093 GCST90475331 GCST90475666 GCST90475672 GCST90475375 GCST90475445 GCST90475457 GCST90475340 GCST90476348 GCST90476360"
for acc in $MVP_AFR; do
  n=${acc#GCST}; lo=$(( (10#$n - 1) / 1000 * 1000 + 1 )); hi=$(( lo + 999 ))
  M=$(printf "%s/GCST%08d-GCST%08d/%s/harmonised" "$EBI" "$lo" "$hi" "$acc")
  get    "$M/$acc.h.tsv.gz-meta.yaml" "$DL/mvp/$acc.h.tsv.gz-meta.yaml"
  region "$M/$acc.h.tsv.gz" "$DL/mvp/${acc}_rows.tsv" $POS38
done

# ------------------------------------------------ Pan-UK Biobank (2020 release, flat files on AWS, GRCh37)
# African-ancestry columns: HbA1c (30750), glucose (30740), total bilirubin (30840), phecode 250.2.
PAN=https://pan-ukb-us-east-1.s3.amazonaws.com
get "$PAN/sumstats_release/phenotype_manifest.tsv.bgz" "$DL/panukbb/phenotype_manifest.tsv.bgz"
for ph in biomarkers-30750-both_sexes-irnt biomarkers-30740-both_sexes-irnt biomarkers-30840-both_sexes-irnt phecode-250.2-both_sexes; do
  region "$PAN/sumstats_flat_files/$ph.tsv.bgz" "$DL/panukbb/${ph}_rows.tsv" $WIN37
done

# ------------------------------------------------ MAGIC 2021 (Chen et al. 2021), ancestry-specific files (GRCh37)
# GCST90002242 African-American HbA1c; GCST90002248 Ugandan HbA1c; GCST90002230 African-American fasting glucose;
# GCST90002225 African-American 2-h glucose. Whole files (no tabix index); target rows extracted below.
MG=$EBI/GCST90002001-GCST90003000
KEYS37="2:24280923,2:24236236,2:24108681,10:114758349,11:92708710,11:5248232,X:153764217,23:153764217"
for acc in GCST90002242 GCST90002248 GCST90002230 GCST90002225; do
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

# ------------------------------------------------ public web APIs (Ensembl REST LD; GWAS Catalog study records)
if [ "$CHECK_ONLY" != "1" ]; then
  "$PY" "$A/00_fetch_api.py"
fi

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "fetch_data.sh: done"
