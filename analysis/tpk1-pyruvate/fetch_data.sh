#!/usr/bin/env bash
# Download every public input used by analysis/tpk1-pyruvate.
#
# Destination: DL = ${BB_DATA:-data}/tpk1-pyruvate/dl (see shared/paths.py). Run from the repository root. Files that
# already exist and are non-empty are skipped, so a second run downloads nothing. All inputs are open access.
#
#   bash analysis/tpk1-pyruvate/fetch_data.sh               # download what is missing (about 13 GB, almost all of it
#                                                           # the Open Targets colocalization table)
#   CHECK_ONLY=1 bash analysis/tpk1-pyruvate/fetch_data.sh  # only check that the sources answer
#
# Local copies: if OT_CACHE points to a directory holding the Open Targets 26.12 output folders (study/, target/,
# credible_set/, colocalisation/) or EQTLGEN_CACHE to a directory holding the eQTLGen cis-eQTL file, files of the
# expected size are linked instead of downloaded.
# Needs curl, tabix (htslib with remote-file support; BB_TABIX to override), and Python 3 (BB_PYTHON).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/tpk1-pyruvate/dl"
A=analysis/tpk1-pyruvate
CHECK_ONLY="${CHECK_ONLY:-0}"
OT_CACHE="${OT_CACHE:-}"
EQTLGEN_CACHE="${EQTLGEN_CACHE:-}"
PY="${BB_PYTHON:-python3}"
PYBIN="$(dirname "$(command -v "$PY")")"
TABIX="${BB_TABIX:-$( [ -x "$PYBIN/tabix" ] && echo "$PYBIN/tabix" || command -v tabix )}"
UA="generic-research-client/1.0"
FAILED=0
mkdir -p "$DL"

check() {  # check URL: ask for the first byte
  local code
  code=$(curl -sL -A "$UA" --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

get() {  # get URL DEST [LOCAL_COPY [EXPECTED_BYTES]]
  local url="$1" dest="$2" local_copy="${3:-}" bytes="${4:-}"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then return 0; fi
  mkdir -p "$(dirname "$dest")"
  if [ -n "$local_copy" ] && [ -s "$local_copy" ]; then
    if [ -z "$bytes" ] || [ "$(stat -L -c %s "$local_copy")" = "$bytes" ]; then
      ln -s "$(readlink -f "$local_copy")" "$dest"; return 0
    fi
    echo "local copy $local_copy has an unexpected size; downloading instead" >&2
  fi
  echo "get  $url -> $dest"
  local attempt
  for attempt in 1 2 3 4 5 6 7 8; do   # the EBI server sometimes refuses connections or cuts transfers short
    if curl -fsSL -A "$UA" --retry 5 --retry-delay 20 --retry-connrefused -o "$dest.part" "$url"; then
      if [ -n "$bytes" ] && [ "$(stat -c %s "$dest.part")" != "$bytes" ]; then echo "size mismatch for $url" >&2; exit 1; fi
      mv "$dest.part" "$dest"; return 0
    fi
    echo "  download attempt $attempt failed; retrying" >&2; rm -f "$dest.part"; sleep $((attempt * 20))
  done
  echo "download failed: $url" >&2; exit 1
}

api() {  # api URL DEST: JSON from a web API (GET)
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "api  $url -> $dest"
  curl -fsSL -A "$UA" --retry 10 --retry-delay 20 --retry-connrefused -H 'Accept: application/json' -o "$dest.part" "$url"
  [ -s "$dest.part" ] || { echo "empty response from $url" >&2; exit 1; }
  mv "$dest.part" "$dest"
}

region() {  # region URL DEST REGION: remote tabix query of a GWAS-SSF file; the file's header line goes on top
  local url="$1" dest="$2" reg="$3"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; check "$url.tbi"; return 0; fi
  if [ -s "$dest" ]; then return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "tabix $url $reg -> $dest"
  local tmp; tmp=$(mktemp -d)
  curl -fsSL -A "$UA" --retry 10 --retry-delay 20 --retry-connrefused -r 0-65535 -o "$tmp/head.gz" "$url"
  "$PY" -I -c "import sys,zlib; d=zlib.decompressobj(31).decompress(open(sys.argv[1],'rb').read()); print(d.split(b'\n')[0].decode().lstrip('#'))" \
    "$tmp/head.gz" > "$dest.part"
  local ok=0
  for attempt in 1 2 3 4 5 6; do   # the EBI server sometimes refuses connections; retry with back-off
    if ( cd "$tmp" && "$TABIX" "$url" "$reg" > rows.tsv ); then ok=1; break; fi
    echo "  tabix attempt $attempt failed; retrying" >&2; sleep $((attempt * 15))
  done
  [ "$ok" = 1 ] || { echo "remote tabix failed for $url" >&2; exit 1; }
  [ -s "$tmp/rows.tsv" ] || { echo "remote tabix returned no rows for $url $reg" >&2; exit 1; }
  cat "$tmp/rows.tsv" >> "$dest.part"
  rm -rf "$tmp"
  mv "$dest.part" "$dest"
}

EBI=http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics
ebi_url() { local acc="$1" n lo hi; n=${acc#GCST}; lo=$(( (10#$n - 1) / 1000 * 1000 + 1 )); hi=$(( lo + 999 ));
  echo "$EBI/GCST${lo}-GCST${hi}/$acc/harmonised/$acc.h.tsv.gz"; }
LEADS=7:144831518-144851977   # rs10232406 (alanine lead) to rs7806443 (pyruvate lead), GRCh38

# ---------------------------------------------------------------- UK Biobank NMR genome-wide results (GWAS Catalog)
# Zoodsma et al. 2025 (PMID 41044249), imputed genotypes, 434,646 people of British ancestry; ukb_nmr_gwas.tsv lists
# the 20 non-lipid measures used here. Alanine and pyruvate are read across chr7:144.60-145.10 Mb, the rest between
# the two lead variants.
while IFS=$'\t' read -r trait acc; do
  case "$trait" in Alanine|Pyruvate) reg=7:144600000-145100000 ;; *) reg=$LEADS ;; esac
  region "$(ebi_url "$acc")" "$DL/gwascat/ukb_${acc}.tsv" "$reg"
done < <(tail -n +2 "$A/ukb_nmr_gwas.tsv")

# ---------------------------------------------------------------- Independent cohorts at the two leads
# Karjalainen et al. 2024: 33-cohort NMR meta-analysis without UK Biobank (alanine, pyruvate, lactate).
# Chen et al. 2023: Canadian Longitudinal Study on Aging, Metabolon plasma (alanine, pyruvate, lactate, the three
# branched-chain keto acids 3-methyl-2-oxovalerate, 4-methyl-2-oxopentanoate and 3-methyl-2-oxobutyrate, and
# alpha-ketoglutarate).
while read -r acc tag; do
  region "$(ebi_url "$acc")" "$DL/gwascat/${tag}_${acc}.tsv" "$LEADS"
done <<'EOF'
GCST90301943 meta_alanine
GCST90302073 meta_pyruvate
GCST90301990 meta_lactate
GCST90200431 clsa_alanine
GCST90200430 clsa_pyruvate
GCST90200408 clsa_lactate
GCST90199631 clsa_3mov
GCST90199655 clsa_4mop
GCST90199677 clsa_3mob
GCST90200455 clsa_akg
EOF

# Loya et al. 2025: UK Biobank Pharma Proteomics Project Olink plasma TPK1 protein (GCST90470943; 47,745 people).
region "$(ebi_url GCST90470943)" "$DL/gwascat/ukbppp_tpk1_GCST90470943.tsv" "$LEADS"

# ---------------------------------------------------------------- Expression: GTEx portal API v2 (v8) and eQTLGen
GTX=https://gtexportal.org/api/v2
for v in chr7_144831518_A_T_b38 chr7_144851977_C_T_b38; do
  api "$GTX/association/singleTissueEqtl?variantId=$v&datasetId=gtex_v8&itemsPerPage=1000" "$DL/gtex/eqtl_$v.json"
done
api "$GTX/reference/gene?geneId=TPK1&gencodeVersion=v26&genomeBuild=GRCh38%2Fhg38" "$DL/gtex/gene_tpk1.json"
# eQTLGen phase 1 cis-eQTLs in blood (FDR 0.05; 31,684 people), Vosa et al. 2021
EQ=2019-12-11-cis-eQTLsFDR0.05-ProbeLevel-CohortInfoRemoved-BonferroniAdded.txt.gz
get "https://download.gcc.rug.nl/downloads/eqtlgen/cis-eqtl/$EQ" "$DL/eqtlgen/$EQ" "${EQTLGEN_CACHE:+$EQTLGEN_CACHE/$EQ}" 322775879

# ---------------------------------------------------------------- Open Targets Platform release 26.12 (parquet)
# study, target, credible_set and colocalisation; ot_files.tsv lists every part file with its byte size.
OT=http://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output
while IFS=$'\t' read -r ds f bytes; do
  get "$OT/$ds/$f" "$DL/opentargets_26.12/$ds/$f" "${OT_CACHE:+$OT_CACHE/$ds/$f}" "$bytes"
done < <(tail -n +2 "$A/ot_files.tsv")

if [ "$CHECK_ONLY" = "1" ] && [ "$FAILED" -gt 0 ]; then echo "$FAILED sources failed" >&2; exit 1; fi
echo "fetch_data.sh: done"
