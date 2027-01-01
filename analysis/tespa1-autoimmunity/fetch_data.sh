#!/usr/bin/env bash
# Download every public input used by analysis/tespa1-autoimmunity.
#
# Destinations follow shared/paths.py:
#   DL     = ${BB_DATA:-data}/tespa1-autoimmunity/dl   inputs specific to this bet
#   PUBLIC = ${BB_PUBLIC:-${BB_DATA:-data}/public}    shared public resources (GENCODE)
# Run from the repository root. Files that already exist and are non-empty are skipped, so a second run downloads
# nothing. All inputs are open-access public summary statistics or public web APIs; none needs a login.
#
#   bash analysis/tespa1-autoimmunity/fetch_data.sh               # download what is missing (about 120 MB)
#   CHECK_ONLY=1 bash analysis/tespa1-autoimmunity/fetch_data.sh  # only check that the URLs answer
#
# The FinnGen release 12 files are bgzipped and tabix-indexed in FinnGen's public Google Cloud bucket, so only the
# rows near TESPA1 are read, by remote tabix query (htslib fetches the index and the compressed blocks that cover the
# region). To keep whole files instead, download the listed URLs and their .tbi files.
#
# Needs curl, the tabix command (htslib; BB_TABIX to override, default: tabix next to BB_PYTHON, else PATH) and
# Python (BB_PYTHON, default python3).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/tespa1-autoimmunity/dl"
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
  curl -fsSL --retry 10 --retry-delay 20 --retry-connrefused --retry-all-errors -H 'Accept: application/json' \
       -o "$dest.part" "$url"
  [ -s "$dest.part" ] || { echo "empty download: $url" >&2; exit 1; }
  mv "$dest.part" "$dest"
}

region() {  # region URL DEST CHROM START END: remote tabix query; the file's first line (column names) goes on top
  local url="$1" dest="$2" chrom="$3" start="$4" end="$5"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; check "$url.tbi"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "tabix $url $chrom:$start-$end -> $dest"
  local tmp; tmp=$(mktemp -d)
  # Column names: the FinnGen fine-mapping files keep them as an unprefixed first line, which tabix does not return,
  # so the first line is read from the start of every file.
  curl -fsSL --retry 10 --retry-delay 20 --retry-connrefused --retry-all-errors -r 0-65535 -o "$tmp/head.gz" "$url"
  "$PY" -I -c "import sys,zlib; d=zlib.decompressobj(31).decompress(open(sys.argv[1],'rb').read()); print(d.split(b'\n')[0].decode())" \
    "$tmp/head.gz" > "$dest.part"
  local ok=0
  for attempt in 1 2 3 4 5; do
    # tabix saves the remote index in the working directory, so it runs inside the temporary folder.
    if ( cd "$tmp" && "$TABIX" "$url" "$chrom:$start-$end" > rows.tsv ); then ok=1; break; fi
    echo "  tabix attempt $attempt failed; retrying" >&2; sleep $((attempt * 15))
  done
  [ "$ok" = 1 ] || { echo "remote tabix failed for $url" >&2; exit 1; }
  [ -s "$tmp/rows.tsv" ] || { echo "remote tabix returned no rows for $url $chrom:$start-$end" >&2; exit 1; }
  cat "$tmp/rows.tsv" >> "$dest.part"
  rm -rf "$tmp"
  mv "$dest.part" "$dest"
}

# R282C = 12:54963054:G:A (GRCh38, rs183884396). Windows: +/-2.5 Mb for the summary statistics and fine-mapping
# (the linked rare variants lie between 54.96 and 56.34 Mb), +/-20 kb for the meta-analysis files.
POS=54963054
LO=$((POS - 2500000)); HI=$((POS + 2500000))
MLO=$((POS - 20000)); MHI=$((POS + 20000))
G=https://storage.googleapis.com/finngen-public-data-r12

# ---------------------------------------------------------------- FinnGen release 12 (Kurki et al. 2023)
# Endpoint summary statistics (case-control logistic mixed model, REGENIE), GRCh38.
for EP in AUTOIMMUNE AUTOIMMUNE_NONTHYROID L12_ATOPIC ALLERG_RHINITIS J10_ASTHMA_EXMORE ASTHMA_CHILD_EXMORE \
          T1D M13_RHEUMA L12_PSORIASIS E4_HYTHY_AI_STRICT K11_COELIAC D3_SARCOIDOSIS K11_IBD_STRICT \
          C3_NONHODGKIN_EXALLC CD2_NONFOLLICULAR_LYMPHOMA_EXALLC; do
  region "$G/summary_stats/release/finngen_R12_${EP}.gz" "$DL/finngen/ss_${EP}.tsv" 12 $LO $HI
done
# SuSiE fine-mapping, full per-variant output (alphas and log Bayes factors of the 10 single effects).
for EP in AUTOIMMUNE AUTOIMMUNE_NONTHYROID L12_ATOPIC ALLERG_RHINITIS; do
  region "$G/finemap/full/susie/finngen_R12_${EP}.SUSIE.snp.bgz" "$DL/finngen/susie_${EP}.tsv" chr12 $LO $HI
done
# Endpoint manifest (case and control counts).
get "$G/summary_stats/finngen_R12_manifest.tsv" "$DL/finngen/finngen_R12_manifest.tsv"
# Meta-analysis files with per-study columns: FinnGen + UK Biobank (Pan-UKBB Europeans), and FinnGen + Million
# Veteran Program + UK Biobank. Only the non-Finnish per-study columns are used.
for EP in AUTOIMMUNE AUTOIMMUNE_NONTHYROID L12_ATOPIC ALLERG_RHINITIS J10_ASTHMA_EXMORE C3_NONHODGKIN_EXALLC; do
  region "$G/meta_analysis/ukbb/summary_stats/finngen_R12_${EP}_meta_out.tsv.gz" "$DL/meta/ukbb_${EP}.tsv" 12 $MLO $MHI
done
for EP in E4_HYTHY_AI_STRICT J10_ASTHMA_EXMORE L12_PSORIASIS M13_RHEUMA C3_NONHODGKIN_EXALLC; do
  region "$G/meta_analysis/mvp_ukbb/summary_stats/${EP}_meta_out.tsv.gz" "$DL/meta/mvpukbb_${EP}.tsv" 12 $MLO $MHI
done
# PheWeb variant pages (every release 12 endpoint for one variant): R282C and the common missense R19H.
get "https://r12.finngen.fi/api/variant/12-54963054-G-A" "$DL/phewas/finngen_r12_12-54963054-G-A.json"
get "https://r12.finngen.fi/api/variant/12-54974507-C-T" "$DL/phewas/finngen_r12_12-54974507-C-T.json"
# LD server, SISu v4.2 whole-genome reference panel: every variant with r2 >= 0.1 to R282C within the window.
get "https://api.finngen.fi/api/ld?variant=12:54963054:G:A&panel=sisu42&window=5000000&r2_thresh=0.1" \
    "$DL/ld/ld_R282C_sisu42_w5M_r2ge0.1.json"
get "https://api.finngen.fi/api/ld?variant=12:54974507:C:T&panel=sisu42&window=100000&r2_thresh=0.0" \
    "$DL/ld/ld_R19H_sisu42_w100k.json"

# ---------------------------------------------------------------- GENCODE v44 gene annotation (locus map)
get "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz" \
    "$PUB/raw/gencode_v44_annotation.gtf.gz"

# ---------------------------------------------------------------- Ensembl release 116 REST (VEP)
# Consequence of R282C and R19H in every transcript, with AlphaMissense and CADD scores.
for V in "12:54963054-54963054:1/A" "12:54974507-54974507:1/T"; do
  tag=$(echo "$V" | cut -d- -f1 | tr ':' '_')
  get "https://rest.ensembl.org/vep/human/region/${V}?content-type=application/json&AlphaMissense=1&CADD=1&canonical=1" \
      "$DL/ensembl/vep_${tag}.json"
done

if [ "$CHECK_ONLY" = "1" ]; then
  [ "$FAILED" = "0" ] || { echo "$FAILED URL(s) failed" >&2; exit 1; }
fi
echo "fetch_data.sh done"
