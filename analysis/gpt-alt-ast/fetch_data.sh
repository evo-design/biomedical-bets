#!/usr/bin/env bash
# Download every public input used by analysis/gpt-alt-ast.
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/gpt-alt-ast/dl
# Run from the repository root. Files that already exist and are non-empty are skipped, so a second run downloads
# nothing. All inputs are open-access public summary statistics or public web APIs; none needs a login or a data
# access agreement.
#
#   bash analysis/gpt-alt-ast/fetch_data.sh               # download what is missing (a few MB)
#   CHECK_ONLY=1 bash analysis/gpt-alt-ast/fetch_data.sh  # only check that the file URLs answer
#
# Million Veteran Program (MVP) and Pan-UK Biobank files are bgzipped and tabix-indexed on their public servers, so
# only the rows needed are read by remote tabix query. Pan-UK Biobank files return no rows for very narrow queries,
# so they are queried with a 600-kb window and the scripts pick the variant out of it. The Uganda Genome Resource
# liver-enzyme files (2.4-2.8 GB each) have no index but are BGZF files sorted by variant identifier, so
# 00_uganda_rows.py reads only the rows needed by HTTP range requests and a binary search (whole files can be
# downloaded from the same URLs instead).
#
# Needs curl, tabix (htslib; BB_TABIX to override) and Python (BB_PYTHON, default python3).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/gpt-alt-ast/dl"
PY="${BB_PYTHON:-python3}"
TABIX="${BB_TABIX:-tabix}"
CHECK_ONLY="${CHECK_ONLY:-0}"
A=analysis/gpt-alt-ast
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

# Variants (GRCh38 / GRCh37):
#   rs73716220  8:144493557 / 8:145718940 G>A     GPT-region haplotype tag (A lowers ALT)
#   rs201082887 8:144507115 / 8:145732498 T>G     the MVP lead at the locus, same haplotype (G lowers ALT)
#   rs738409    22:43928847 / 22:44324727 C>G     PNPLA3 I148M, liver-fat and injury control (G raises ALT and AST)
#   rs6834314   4:87292656 / 4:88213808 A>G       HSD17B13 region, protective control (G lowers ALT and AST)
#   Allele-orientation controls for the Uganda files (MVP ALT loci): rs61730509 7:87412017 (ABCB4),
#   rs4841132 8:9326086 (PPP1R3B), rs1621388 12:121184760 (P2RX7), rs13395911 2:232655544 (EFHD1).
POS38="8:144493557-144493557 8:144507115-144507115 22:43928847-43928847 4:87292656-87292656 7:87412017-87412017 8:9326086-9326086 12:121184760-121184760 2:232655544-232655544"
WIN37="8:145420000-146020000"

# ------------------------------------------------ MVP (Verma et al. 2024), GWAS Catalog harmonised files (GRCh38)
# African-ancestry analyses: ALT and AST (mean and maximum), albumin, and liver phecodes 573.7 (abnormal liver function
# study), 573.6 (nonspecific transaminase elevation), 571, 571.5, 571.51 (cirrhosis), 572 (ascites), 155.1 (liver cancer).
EBI=http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics
MVP_AFR="GCST90475111 GCST90475120 GCST90475108 GCST90475117 GCST90475102 GCST90476096 GCST90478462 GCST90476080 GCST90476083 GCST90478453 GCST90478457 GCST90477185"
for acc in $MVP_AFR; do
  n=${acc#GCST}; lo=$(( (10#$n - 1) / 1000 * 1000 + 1 )); hi=$(( lo + 999 ))
  M=$(printf "%s/GCST%08d-GCST%08d/%s/harmonised" "$EBI" "$lo" "$hi" "$acc")
  get    "$M/$acc.h.tsv.gz-meta.yaml" "$DL/mvp/$acc.h.tsv.gz-meta.yaml"
  region "$M/$acc.h.tsv.gz" "$DL/mvp/${acc}_rows.tsv" $POS38
done

# ------------------------------------------------ Pan-UK Biobank (2020 release, flat files on AWS, GRCh37)
# African-ancestry columns: ALT (30620), AST (30650), GGT (30730).
PAN=https://pan-ukb-us-east-1.s3.amazonaws.com
get "$PAN/sumstats_release/phenotype_manifest.tsv.bgz" "$DL/panukbb/phenotype_manifest.tsv.bgz"
for ph in biomarkers-30620-both_sexes-irnt biomarkers-30650-both_sexes-irnt biomarkers-30730-both_sexes-irnt; do
  region "$PAN/sumstats_flat_files/$ph.tsv.bgz" "$DL/panukbb/${ph}_rows.tsv" $WIN37
done

# ------------------------------------------------ Uganda Genome Resource (Gurdasani et al. 2019), GWAS Catalog
# GCST009047 (ALT) and GCST009046 (AST): Ugandan estimates plus three other African cohorts (DCC, DDS, AADM) and
# their meta-analysis, GRCh37 identifiers chr:pos:allele1:allele2.
UG=$EBI/GCST009001-GCST010000
if [ "$CHECK_ONLY" = "1" ]; then
  check "$UG/GCST009047/alanineannotated.txt.gz"; check "$UG/GCST009046/aspartateannotated.txt.gz"
else
  "$PY" "$A/00_uganda_rows.py" "$UG/GCST009047/alanineannotated.txt.gz" "$DL/uganda/ALT_rows.tsv"
  "$PY" "$A/00_uganda_rows.py" "$UG/GCST009046/aspartateannotated.txt.gz" "$DL/uganda/AST_rows.tsv"
fi

# ------------------------------------------------ public web APIs (Ensembl REST LD; gnomAD allele frequencies)
if [ "$CHECK_ONLY" != "1" ]; then
  "$PY" "$A/00_fetch_api.py"
fi

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "fetch_data.sh: done"
