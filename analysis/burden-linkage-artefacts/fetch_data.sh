#!/usr/bin/env bash
# Download every public input used by analysis/burden-linkage-artefacts.
#
# Destination: DL = ${BB_DATA:-data}/burden-linkage-artefacts/dl (inputs of this bet); GENCODE goes to
# ${BB_PUBLIC:-${BB_DATA:-data}/public}/raw (shared). Run from the repository root. Files that already exist and are
# non-empty are kept, so a second run downloads nothing. All inputs are open-access summary statistics or public web
# APIs; none needs a login.
#
#   bash analysis/burden-linkage-artefacts/fetch_data.sh               # download what is missing (about 480 MB)
#   CHECK_ONLY=1 bash analysis/burden-linkage-artefacts/fetch_data.sh  # only check that the URLs answer
#
# The FinnGen release 12 single-variant and fine-mapping files are bgzipped and tabix-indexed in FinnGen's public
# Google Cloud bucket, so only the rows near each loss-of-function variant are read, by remote tabix query. The gene
# burden file (360 MB) is downloaded whole.
#
# Needs curl, the tabix command (htslib; BB_TABIX to override, default: tabix next to BB_PYTHON, else PATH) and Python
# (BB_PYTHON, default python3).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/burden-linkage-artefacts/dl"
PUB="${BB_PUBLIC:-$DATA/public}"
PY="${BB_PYTHON:-python3}"
PYBIN="$(dirname "$(command -v "$PY")")"
TABIX="${BB_TABIX:-$( [ -x "$PYBIN/tabix" ] && echo "$PYBIN/tabix" || command -v tabix )}"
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
  [ -s "$dest.part" ] || { echo "empty download: $url" >&2; exit 1; }
  mv "$dest.part" "$dest"
}

region() {  # region URL DEST CHROM START END [allow_empty]: remote tabix query with the column names on top
  local url="$1" dest="$2" chrom="$3" start="$4" end="$5" allow_empty="${6:-0}"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; check "$url.tbi"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "tabix $url $chrom:$start-$end -> $dest"
  local tmp; tmp=$(mktemp -d)
  # The column names are the first line of each file (prefixed with # in the summary statistics, unprefixed in the
  # fine-mapping files), which tabix does not return, so the first line is read from the start of the file.
  curl -fsSL --retry 10 --retry-delay 20 --retry-connrefused --retry-all-errors -r 0-65535 -o "$tmp/head.gz" "$url"
  "$PY" -I -c "import sys,zlib; d=zlib.decompressobj(31).decompress(open(sys.argv[1],'rb').read()); print(d.split(b'\n')[0].decode().lstrip('#'))" \
    "$tmp/head.gz" > "$dest.part"
  local ok=0
  for attempt in 1 2 3 4 5; do
    # tabix saves the remote index in the working directory, so it runs inside the temporary folder.
    if ( cd "$tmp" && "$TABIX" "$url" "$chrom:$start-$end" > rows.tsv ); then ok=1; break; fi
    echo "  tabix attempt $attempt failed; retrying" >&2; sleep $((attempt * 15))
  done
  [ "$ok" = 1 ] || { echo "remote tabix failed for $url" >&2; exit 1; }
  if [ ! -s "$tmp/rows.tsv" ]; then
    if [ "$allow_empty" = 1 ]; then
      echo "  note: no rows in $chrom:$start-$end (expected where FinnGen does not fine-map the region)"
    else
      echo "remote tabix returned no rows for $url $chrom:$start-$end" >&2; exit 1
    fi
  fi
  cat "$tmp/rows.tsv" >> "$dest.part"
  rm -rf "$tmp"
  mv "$dest.part" "$dest"
}

G=https://storage.googleapis.com/finngen-public-data-r12

# ---------------------------------------------------------------- FinnGen release 12 (Kurki et al. 2023)
# Gene-level loss-of-function burden results (REGENIE) for every gene and endpoint, and the variants in each gene's mask.
get "$G/lof/data/finngen_R12_lof.txt.gz" "$DL/finngen/finngen_R12_lof.txt.gz"
get "$G/lof/data/finngen_R12_lof_variants.txt" "$DL/finngen/finngen_R12_lof_variants.txt"
# Endpoint manifest (case and control counts).
get "$G/summary_stats/finngen_R12_manifest.tsv" "$DL/finngen/finngen_R12_manifest.tsv"

# Single-variant summary statistics, +/- 1 Mb around each loss-of-function variant (GRCh38). The DHPS window is widened
# to include LDLR.
#   PLEKHH2 2:43679639:G:A                                     gallstones (K11_CHOLELITH)
#   C2      6:31934288:ATGGTGGACAGGGTCAGGAATCAGGAGTC:A (28 bp)  type 1 diabetes (T1D)
#   VARS1   6:31779781:G:A                                     lichen sclerosus (L12_LICHENSCLERATROPH)
#   DHPS    19:12676016:C:T                                    familial hypercholesterolaemia (E4_FH)
region "$G/summary_stats/release/finngen_R12_K11_CHOLELITH.gz" "$DL/finngen/ss_K11_CHOLELITH.tsv" 2 42679639 44679639
region "$G/summary_stats/release/finngen_R12_T1D.gz" "$DL/finngen/ss_T1D.tsv" 6 30934288 32934288
region "$G/summary_stats/release/finngen_R12_L12_LICHENSCLERATROPH.gz" "$DL/finngen/ss_L12_LICHENSCLERATROPH.tsv" 6 30779781 32779781
region "$G/summary_stats/release/finngen_R12_E4_FH.gz" "$DL/finngen/ss_E4_FH.tsv" 19 10900000 13676016
# Multiple sclerosis, a small MHC window holding the C2 deletion and rs3135388 (the usual tag of HLA-DR15).
region "$G/summary_stats/release/finngen_R12_G6_MS.gz" "$DL/finngen/ss_G6_MS_mhc.tsv" 6 31900000 32500000

# SuSiE fine-mapping, full per-variant output. Gallstones: the whole fine-mapped region around ABCG5/ABCG8
# (chr2:36,639,093-45,776,386). Familial hypercholesterolaemia: the region that holds the DHPS variant. Type 1 diabetes
# and lichen sclerosus: the MHC (chr6:28-34 Mb), which FinnGen does not fine-map, so these files hold only the header.
region "$G/finemap/full/susie/finngen_R12_K11_CHOLELITH.SUSIE.snp.bgz" "$DL/finngen/susie_K11_CHOLELITH.tsv" chr2 36639093 45776386
region "$G/finemap/full/susie/finngen_R12_E4_FH.SUSIE.snp.bgz" "$DL/finngen/susie_E4_FH.tsv" chr19 10285495 15389877
region "$G/finemap/full/susie/finngen_R12_T1D.SUSIE.snp.bgz" "$DL/finngen/susie_T1D_mhc.tsv" chr6 28000000 34000000 1
region "$G/finemap/full/susie/finngen_R12_L12_LICHENSCLERATROPH.SUSIE.snp.bgz" "$DL/finngen/susie_L12_LICHENSCLERATROPH_mhc.tsv" chr6 28000000 34000000 1

# FinnGen LD server, SISu v4.2 whole-genome reference panel: every variant with r2 >= 0.01 to each loss-of-function
# variant within a 2 Mb window centred on it (r2 and D').
LD="https://api.finngen.fi/api/ld?panel=sisu42&window=2000000&r2_thresh=0.01&variant="
get "${LD}2:43679639:G:A" "$DL/ld/ld_PLEKHH2.json"
get "${LD}6:31934288:ATGGTGGACAGGGTCAGGAATCAGGAGTC:A" "$DL/ld/ld_C2.json"
get "${LD}6:31779781:G:A" "$DL/ld/ld_VARS1.json"
get "${LD}19:12676016:C:T" "$DL/ld/ld_DHPS.json"
# Control: the rare stop-gain variant in ABCG8 itself (p.Trp361Ter, rs137852987), a known gallstone variant that the
# same conditioning should leave standing.
get "${LD}2:43872094:G:A" "$DL/ld/ld_ABCG8_W361X.json"

# ---------------------------------------------------------------- Genebass (UK Biobank exomes, Karczewski et al. 2022)
# Gene-level pLoF burden results for every phenotype (the server returns gzip-compressed JSON).
GB="https://main.genebass.org/api/phewas"
get "$GB/ENSG00000152527?burdenSet=pLoF" "$DL/genebass/PLEKHH2_pLoF.json.gz"
get "$GB/ENSG00000166278?burdenSet=pLoF" "$DL/genebass/C2_pLoF.json.gz"
get "$GB/ENSG00000204394?burdenSet=pLoF" "$DL/genebass/VARS1_pLoF.json.gz"
get "$GB/ENSG00000095059?burdenSet=pLoF" "$DL/genebass/DHPS_pLoF.json.gz"

# ---------------------------------------------------------------- GENCODE v44 gene annotation (locus maps)
get "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz" \
    "$PUB/raw/gencode_v44_annotation.gtf.gz"

if [ "$CHECK_ONLY" = "1" ]; then
  [ "$FAILED" = "0" ] || { echo "$FAILED URL(s) failed" >&2; exit 1; }
fi
echo "fetch_data.sh done"
