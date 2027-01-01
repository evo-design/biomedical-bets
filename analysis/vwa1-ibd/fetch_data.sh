#!/usr/bin/env bash
# Download every public input used by analysis/vwa1-ibd.
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/vwa1-ibd/dl
# Run from the repository root. Files that already exist and are non-empty are skipped, so a second run downloads
# nothing. All inputs are open-access public summary statistics or public web APIs; none needs a login.
#
#   bash analysis/vwa1-ibd/fetch_data.sh               # download what is missing (about 15 MB kept; two SomaScan
#                                                      # files are read through their first 20 MB only)
#   CHECK_ONLY=1 bash analysis/vwa1-ibd/fetch_data.sh  # only check that the file URLs answer
#
# Bgzipped, tabix-indexed files are read by remote tabix query for the 1p36.33 window only (htslib fetches the index
# and the compressed blocks covering the region). Needs curl, tabix (htslib; BB_TABIX to override, default: tabix
# next to BB_PYTHON, else PATH) and Python (BB_PYTHON, default python3).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/vwa1-ibd/dl"
PY="${BB_PYTHON:-python3}"
PYBIN="$(dirname "$(command -v "$PY")")"
TABIX="${BB_TABIX:-$( [ -x "$PYBIN/tabix" ] && echo "$PYBIN/tabix" || command -v tabix )}"
CHECK_ONLY="${CHECK_ONLY:-0}"
A=analysis/vwa1-ibd
FAILED=0

# The window: chr1:700,000-2,100,000 on GRCh38 (600,000-2,100,000 on GRCh37 for Pan-UKBB). It holds every VWA1 and
# MXRA8 cis credible set of UKB-PPP (leads between 1.22 and 1.44 Mb) with at least 500 kb on each side.
R38=1:700000-2100000
R37=1:600000-2100000

check() {  # check URL: ask for the first byte
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --retry 10 --retry-delay 20 --retry-connrefused --retry-all-errors -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

region() {  # region URL DEST REGION [headerline]   remote tabix query; column names go on top
  local url="$1" dest="$2" reg="$3" hdr="${4:-firstline}"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; check "$url.tbi"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "tabix $url $reg -> $dest"
  local tmp; tmp=$(mktemp -d)
  if [ "$hdr" = "firstline" ]; then
    # GWAS-SSF files keep column names as an unprefixed first line, which tabix does not return.
    curl -fsSL --retry 10 --retry-delay 20 --retry-connrefused --retry-all-errors -r 0-65535 -o "$tmp/head.gz" "$url"
    "$PY" -I -c "import sys,zlib; d=zlib.decompressobj(31).decompress(open(sys.argv[1],'rb').read()); print(d.split(b'\n')[0].decode())" \
      "$tmp/head.gz" > "$dest.part"
  else
    : > "$dest.part"   # header lines start with '#' and are returned by tabix -h
  fi
  local ok=0
  for attempt in 1 2 3 4 5 6; do   # the EBI server sometimes refuses connections; retry with back-off
    if [ "$hdr" = "firstline" ]; then
      if ( cd "$tmp" && "$TABIX" "$url" "$reg" > rows.tsv ); then ok=1; break; fi
    else
      if ( cd "$tmp" && "$TABIX" -h "$url" "$reg" > rows.tsv ); then ok=1; break; fi
    fi
    echo "  tabix attempt $attempt failed; retrying" >&2; sleep $((attempt * 15))
  done
  [ "$ok" = 1 ] || { echo "remote tabix failed for $url" >&2; exit 1; }
  [ -s "$tmp/rows.tsv" ] || { echo "remote tabix returned no rows for $url $reg" >&2; exit 1; }
  cat "$tmp/rows.tsv" >> "$dest.part"
  rm -rf "$tmp"
  mv "$dest.part" "$dest"
}

headregion() {  # headregion URL DEST   for gzipped files without a tabix index that are sorted by chromosome
  # and position with chromosome 1 first: download only the first 20 MB (one range request), decompress what
  # arrived, and keep rows with hm_chrom 1 and hm_pos 700,000-2,100,000. The filter fails unless the downloaded
  # part reaches chromosome 1 beyond 3 Mb, so the window is complete.
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "head-range $url -> $dest (rows with hm_chrom 1 and hm_pos 700,000-2,100,000)"
  local tmp ok=0; tmp=$(mktemp -d)
  for attempt in 1 2 3 4 5 6; do   # the EBI server sometimes drops connections; retry with back-off
    if curl -fsSL --retry 3 --retry-delay 20 --max-time 900 -r 0-19999999 -o "$tmp/head.gz" "$url"; then ok=1; break; fi
    echo "  range download attempt $attempt failed; retrying" >&2; sleep $((attempt * 15))
  done
  [ "$ok" = 1 ] || { echo "range download failed for $url" >&2; exit 1; }
  "$PY" -I - "$tmp/head.gz" "$dest.part" <<'EOF'
import sys, zlib
raw = open(sys.argv[1], "rb").read()
text = zlib.decompressobj(31).decompress(raw).decode()
lines = text.split("\n")[:-1]          # the last line may be cut by the byte range
head = lines[0].split("\t"); c = head.index("hm_chrom"); p = head.index("hm_pos")
keep, maxpos = [lines[0]], 0
for ln in lines[1:]:
    f = ln.split("\t")
    if f[c] != "1" or f[p] in ("NA", ""):
        continue
    pos = int(float(f[p])); maxpos = max(maxpos, pos)
    if 700000 <= pos <= 2100000:
        keep.append(ln)
if maxpos < 3000000 or len(keep) < 100:
    sys.exit(f"range download does not cover the window (max chr1 position {maxpos}, {len(keep) - 1} rows)")
open(sys.argv[2], "w").write("\n".join(keep) + "\n")
EOF
  rm -rf "$tmp"
  mv "$dest.part" "$dest"
}

# ------------------------------------------------ FinnGen release R12 (Kurki et al. 2023), GRCh38
# K11_IBD_STRICT (inflammatory bowel disease, strict definition) and the release manifest (case and control counts).
FG=https://storage.googleapis.com/finngen-public-data-r12/summary_stats
get    "$FG/finngen_R12_manifest.tsv" "$DL/finngen/finngen_R12_manifest.tsv"
region "$FG/release/finngen_R12_K11_IBD_STRICT.gz" "$DL/finngen/K11_IBD_STRICT_chr1_0.7-2.1Mb.tsv" "$R38" tabixheader

# ------------------------------------------------ Pan-UK Biobank, phecode 555 (inflammatory bowel disease), GRCh37
PU=https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files
region "$PU/phecode-555-both_sexes.tsv.bgz" "$DL/panukbb/phecode-555_chr1_0.6-2.1Mb.tsv" "$R37"
# Phenotype manifest (case and control counts per ancestry).
get "https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_release/phenotype_manifest.tsv.bgz" \
    "$DL/panukbb/phenotype_manifest.tsv.bgz"

# ------------------------------------------------ GWAS Catalog harmonised summary statistics, GRCh38
EBI=http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics
# Marginal UKB-PPP Olink pQTLs (Loya et al. 2025; 47,745 people): VWA1 (GCST90471061) and MXRA8 (GCST90469968).
region "$EBI/GCST90471001-GCST90472000/GCST90471061/harmonised/GCST90471061.h.tsv.gz" "$DL/gwascat/GCST90471061_VWA1.tsv" "$R38"
region "$EBI/GCST90469001-GCST90470000/GCST90469968/harmonised/GCST90469968.h.tsv.gz" "$DL/gwascat/GCST90469968_MXRA8.tsv" "$R38"
# IBD: UK Biobank plus published meta-analysis (Shigesi et al. 2025; GCST90558090) and multi-ancestry IBD
# (Liu et al. 2023; GCST90292538).
region "$EBI/GCST90558001-GCST90559000/GCST90558090/harmonised/GCST90558090.h.tsv.gz" "$DL/gwascat/GCST90558090_IBD.tsv" "$R38"
region "$EBI/GCST90292001-GCST90293000/GCST90292538/harmonised/GCST90292538.h.tsv.gz" "$DL/gwascat/GCST90292538_IBD.tsv" "$R38"
# SomaScan VWA1 pQTLs, second platform: Fenland (Pietzner et al. 2020; GCST90019464) and AGES (Gudjonsson et al.
# 2022; GCST90089386). These harmonised files have no tabix index; chromosome 1 comes first, so only the leading 20 MB are read.
headregion "$EBI/GCST90019001-GCST90020000/GCST90019464/harmonised/33328453-GCST90019464-EFO_0004629.h.tsv.gz" "$DL/gwascat/GCST90019464_VWA1_Fenland.tsv"
headregion "$EBI/GCST90089001-GCST90090000/GCST90089386/harmonised/35078996-GCST90089386-EFO_0007937.h.tsv.gz" "$DL/gwascat/GCST90089386_VWA1_AGES.tsv"

# ------------------------------------------------ GENCODE v44 gene annotation (locus map), shared public resource
PUB="${BB_PUBLIC:-$DATA/public}"
get "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz" \
    "$PUB/raw/gencode_v44_annotation.gtf.gz"

# ------------------------------------------------ Zhu et al. 2025, Briefings in Bioinformatics 26(6): bbaf633
# Supplementary workbook (PMC12659791 open-access copy, version .1, the only version listed on 2026-12-25).
get "https://pmc-oa-opendata.s3.amazonaws.com/PMC12659791.1/supplementary_table_bbaf633.xlsx" \
    "$DL/zhu2025/supplementary_table_bbaf633.xlsx"

# ------------------------------------------------ public web APIs: Open Targets Platform GraphQL (UKB-PPP credible
# sets and colocalisation rows), Ensembl REST (1000 Genomes LD, VEP), CrossRef (correction check for Zhu et al. 2025).
# Each response is cached as JSON under $DL/api/.
if [ "$CHECK_ONLY" != "1" ]; then
  "$PY" "$A/00_fetch_api.py"
fi

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "fetch_data.sh: done"
