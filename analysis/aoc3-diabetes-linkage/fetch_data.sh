#!/usr/bin/env bash
# Download every public input used by analysis/aoc3-diabetes-linkage.
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/aoc3-diabetes-linkage/dl
# Run from the repository root. Files that already exist and are non-empty are skipped, so a second run downloads
# nothing (the analysis used copies downloaded on 2026-12-25). All inputs are open access; none needs a login or a
# data access agreement.
#
#   bash analysis/aoc3-diabetes-linkage/fetch_data.sh               # download what is missing (about 16 GB, mostly Open Targets)
#   CHECK_ONLY=1 bash analysis/aoc3-diabetes-linkage/fetch_data.sh  # only check that every URL answers
#
# FinnGen and Pan-UK Biobank summary statistics are bgzipped and tabix-indexed on public buckets, so only the rows of
# the MLX-AOC3 region of chromosome 17 are read by remote tabix query.
#
# Needs curl, the tabix command (htslib; BB_TABIX to override) and Python (BB_PYTHON, default python3).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/aoc3-diabetes-linkage/dl"
PY="${BB_PYTHON:-python3}"
TABIX="${BB_TABIX:-tabix}"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0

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
  sleep 0.5   # be polite to the REST servers
}

region() {  # region URL DEST REGION   remote tabix query; the file's first line (column names) goes on top
  local url="$1" dest="$2"; shift 2
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; check "$url.tbi"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "tabix $url $* -> $dest"
  local tmp; tmp=$(mktemp -d)
  curl -fsSL --retry 10 --retry-delay 20 --retry-connrefused --retry-all-errors -r 0-65535 -o "$tmp/head.gz" "$url"
  "$PY" -I -c "import sys,zlib; d=zlib.decompressobj(31).decompress(open(sys.argv[1],'rb').read()); print(d.split(b'\n')[0].decode())" \
    "$tmp/head.gz" > "$dest.part"
  local ok=0
  for attempt in 1 2 3 4 5 6; do
    if ( cd "$tmp" && "$TABIX" "$url" "$@" > rows.tsv ); then ok=1; break; fi
    echo "  tabix attempt $attempt failed; retrying" >&2; sleep $((attempt * 15))
  done
  [ "$ok" = 1 ] || { echo "remote tabix failed for $url" >&2; exit 1; }
  [ -s "$tmp/rows.tsv" ] || { echo "remote tabix returned no rows for $url $*" >&2; exit 1; }
  cat "$tmp/rows.tsv" >> "$dest.part"
  rm -rf "$tmp"
  mv "$dest.part" "$dest"
}

REG38=17:40700000-43950000     # GRCh38: every AOC3 cis pQTL credible set and 500 kb either side of the pQTL lead
REG37=17:40621042-40822029     # GRCh37: 100 kb either side of rs650558 and rs665268 (Pan-UK Biobank)

# ------------------------------------------------ FinnGen R12 type 2 diabetes (Kurki et al. 2023)
FG12=https://storage.googleapis.com/finngen-public-data-r12
get "$FG12/finngen_R12_pheno_n.tsv" "$DL/finngen/finngen_R12_pheno_n.tsv"
region "$FG12/summary_stats/release/finngen_R12_T2D.gz" "$DL/finngen/finngen_R12_T2D_chr17region.tsv" "$REG38"

# ------------------------------------------------ FinnGen LD server, SISu v4.2 Finnish reference panel: LD of rs665268
# with every variant within 1.5 Mb (r2 and D'; the server returns at most 8,000 pairs)
get "https://api.finngen.fi/api/ld?variant=17:42570011:A:G&panel=sisu42&window=1500000&r2_thresh=0.0" \
    "$DL/finngen/ld_sisu42_rs665268.json"

# ------------------------------------------------ Pan-UK Biobank, phecode 250.2 (type 2 diabetes), GRCh37
PAN=https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files
region "$PAN/phecode-250.2-both_sexes.tsv.bgz" "$DL/panukbb/phecode-250.2_chr17region.tsv" "$REG37"

# ------------------------------------------------ Open Targets Platform release 26.12, parquet: credible sets, their
# variants, studies and colocalisations. Part names as listed on the FTP server.
OT=https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output
get "$OT/credible_set/00000000.parquet" "$DL/opentargets_26.12/credible_set/00000000.parquet"
for p in 00000000 00000001; do
  get "$OT/study/$p.parquet" "$DL/opentargets_26.12/study/$p.parquet"
done
for i in $(seq 0 19); do
  p=$(printf '%08x' "$i")
  get "$OT/credible_set_variant/$p.parquet" "$DL/opentargets_26.12/credible_set_variant/$p.parquet"
done
for i in $(seq 0 199); do
  p=$(printf 'part-%05d-5f99ff51-f48b-4741-ac17-6008c98154b2-c000.zstd.parquet' "$i")
  get "$OT/colocalisation/$p" "$DL/opentargets_26.12/colocalisation/$p"
done

# ------------------------------------------------ Ensembl REST: gene coordinates (GRCh38), variant annotation, GRCh37
# positions, pairwise LD in three 1000 Genomes populations, and 1000 Genomes phase 3 genotypes (for the sign of LD
# between rs665268 and the lead variant of each AOC3 cis pQTL credible set that the SISu panel covers)
ENS=https://rest.ensembl.org
for g in AOC3 MLX; do
  get "$ENS/lookup/symbol/homo_sapiens/${g}?content-type=application/json" "$DL/ensembl/lookup_${g}.json"
done
for rs in rs650558 rs665268 rs33986943 rs2229595; do
  get "$ENS/vep/human/id/${rs}?content-type=application/json;canonical=1" "$DL/ensembl/vep_${rs}.json"
done
for rs in rs650558 rs665268; do
  get "https://grch37.rest.ensembl.org/variation/human/${rs}?content-type=application/json" "$DL/ensembl/grch37_${rs}.json"
done
for pop in FIN CEU GBR; do
  get "$ENS/ld/human/pairwise/rs650558/rs665268?population_name=1000GENOMES:phase_3:${pop};content-type=application/json" \
      "$DL/ensembl/ld_rs650558_rs665268_${pop}.json"
done
for pop in EUR FIN; do
  get "$ENS/info/variation/populations/human/1000GENOMES:phase_3:${pop}?content-type=application/json" "$DL/ensembl/population_${pop}.json"
done
# Genotypes of rs665268, rs650558, and the 22 other cis VAP-1 credible-set leads with pQTL P < 1e-8 and a FinnGen row
# (the instruments in results/aoc3_signals.tsv): the sign of r with rs665268 for the 14 that the SISu output covers,
# and the linkage among all 22 for the weighted estimates; 02_analysis.py stops if one is missing.
for rs in rs665268 rs650558 rs145550321 rs542414734 rs117726639 rs35447453 rs140382218 rs76470492 rs141580568 \
          rs68058972 rs565560107 rs71377285 rs113690224 rs138643143 rs2229595 rs33986943 \
          rs117894700 rs117451989 rs138037859 rs74499705 rs117175660 rs78714425 rs75240474 rs124720; do
  get "$ENS/variation/human/${rs}?genotypes=1;content-type=application/json" "$DL/ensembl/genotypes_${rs}.json"
done

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "fetch_data.sh: done"
