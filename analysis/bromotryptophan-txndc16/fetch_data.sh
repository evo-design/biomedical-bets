#!/usr/bin/env bash
# Download every public input used by analysis/bromotryptophan-txndc16 (run from the repository root).
#
# Destination: DL = ${BB_DATA:-data}/bromotryptophan-txndc16/dl (see shared/paths.py). Files that already exist and are
# non-empty are kept, so a second run only fills in what is missing. All inputs are open access; none needs a login or
# a data access agreement.
#
#   bash analysis/bromotryptophan-txndc16/fetch_data.sh                # download what is missing (about 20 minutes)
#   CHECK_ONLY=1 bash analysis/bromotryptophan-txndc16/fetch_data.sh   # only check that every source answers
#
# Two windows (GRCh38), each +-500 kb around a 6-bromotryptophan lead variant:
#   chromosome 14: rs117463339 (chr14:52,514,946; TXNDC16 missense), window 14:52014946-53014946
#   chromosome 22: rs146532334 (chr22:36,507,049; 9 bp upstream of FOXRED2), window 22:36007049-37007049
# Summary statistics with a tabix index are read by remote tabix (htslib) over HTTP, so only the windows are
# transferred. The two eGFR files have no index; each is downloaded whole, filtered to the windows, and deleted.
# Needs curl, gzip, awk, the tabix command (htslib; BB_TABIX to override) and python3 (BB_PYTHON).
set -euo pipefail

A=analysis/bromotryptophan-txndc16
DATA="${BB_DATA:-data}"
DL="$DATA/bromotryptophan-txndc16/dl"
PY="${BB_PYTHON:-python3}"
TABIX="${BB_TABIX:-tabix}"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0
W14="14:52014946-53014946"
W22="22:36007049-37007049"
GWAS=http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics
EQTL=http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015
mkdir -p "$DL"/{gwas,egfr,finngen,eqtlcat,gtex,ensembl}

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
  curl -fsSL --retry 5 --retry-delay 10 --retry-all-errors --max-time 600 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

gwas_url() {  # GWAS Catalog harmonised file for an accession (optional second argument: the file name, if not <acc>)
  local acc="$1" name="${2:-$1}" n lo
  n=$((10#${acc#GCST})); lo=$(( (n - 1) / 1000 * 1000 + 1 ))
  printf '%s/GCST%08d-GCST%08d/%s/harmonised/%s.h.tsv.gz' "$GWAS" "$lo" $((lo + 999)) "$acc" "$name"
}

tabix_region() {  # tabix_region URL REGION DEST HEADER: header line plus the rows in REGION, by remote tabix, gzipped.
  # HEADER = first: the header is the first line of the bgzip stream (GWAS-SSF files; not '#'-prefixed);
  # HEADER = hash: the header is a '#' line returned by tabix -H (FinnGen); HEADER = none: no header (eQTL Catalogue).
  local url="$1" reg="$2" dest="$3" mode="$4" tmp t
  if [ "$CHECK_ONLY" = "1" ]; then check "$url.tbi"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  echo "tabix $url $reg -> $dest"
  tmp=$(mktemp -d)
  for t in 1 2 3 4 5 6 7 8; do
    if (cd "$tmp" && rm -f hdr.tsv rows.tsv && case "$mode" in
          first) curl -fsS --max-time 120 -r 0-262143 -o head.gz "$url" \
                   && { (gzip -dc head.gz 2>/dev/null || true) | head -1 > hdr.tsv; } && [ -s hdr.tsv ] ;;
          hash)  "$TABIX" -H "$url" | tail -1 > hdr.tsv && [ -s hdr.tsv ] ;;
          none)  : > hdr.tsv ;;
        esac && "$TABIX" "$url" "$reg" > rows.tsv); then
      break
    fi
    echo "retry $t for $url" >&2; sleep $((15 * t))
    [ "$t" = 8 ] && { echo "FAILED $url" >&2; rm -rf "$tmp"; exit 1; }
  done
  [ -s "$tmp/rows.tsv" ] || { echo "no rows in $reg for $url" >&2; rm -rf "$tmp"; exit 1; }
  cat "$tmp/hdr.tsv" "$tmp/rows.tsv" | gzip -n > "$dest.part"; mv "$dest.part" "$dest"; rm -rf "$tmp"
}

# ------------------------------------------------ 6-bromotryptophan GWAS (GWAS Catalog harmonised summary statistics)
# CLSA plasma, Chen et al. 2023 (GCST90200201, n 8,214); GCKD plasma, Schlosser et al. 2023 (GCST90264725, n 4,956);
# Knight ADRC plasma, European ancestry, Yang et al. 2025 (GCST90616200, n 2,392).
for t in clsa:GCST90200201 gckd:GCST90264725 knight:GCST90616200; do
  tabix_region "$(gwas_url "${t#*:}")" "$W14" "$DL/gwas/${t%%:*}_chr14.tsv.gz" first
  tabix_region "$(gwas_url "${t#*:}")" "$W22" "$DL/gwas/${t%%:*}_chr22.tsv.gz" first
done

# ------------------------------------------------ eGFR GWAS (Stanzick et al. 2021; GCST90103634 creatinine, GCST90103635 cystatin C)
# No tabix index: download the harmonised file (about 380 and 310 MB), keep the two windows, delete the file.
for t in crea:GCST90103634 cys:GCST90103635; do
  acc="${t#*:}"; dest="$DL/egfr/egfr_${t%%:*}.tsv.gz"
  url="$(gwas_url "$acc" "34272381-$acc-EFO_0005208")"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; continue; fi
  if [ -s "$dest" ]; then echo "have $dest"; continue; fi
  big="$DL/egfr/$acc.h.tsv.gz"
  # The server often drops long transfers and sometimes answers a range request with the wrong bytes, so the file is
  # fetched as byte ranges appended in order, each accepted only if the server's Content-Range starts where the file
  # ends, and the result is checked against the md5 sum the GWAS Catalog publishes (up to three full attempts).
  md5=$(curl -fsS --retry 5 --retry-delay 10 --max-time 120 "${url%/*}/md5sum.txt" | awk -v f="${url##*/}" '$2 == f {print $1}')
  size=$(curl -fsSI --retry 5 --retry-delay 10 --max-time 120 "$url" | tr -d '\r' | awk 'tolower($1) == "content-length:" {print $2}' | tail -1)
  [ -n "$size" ] && [ -n "$md5" ] || { echo "no size or md5 for $url" >&2; exit 1; }
  for attempt in 1 2 3; do
    for i in $(seq 1 300); do
      have=$(stat -c %s "$big" 2>/dev/null || echo 0)
      [ "$have" -ge "$size" ] && break
      code=$(curl -sS --connect-timeout 60 -r "$have-$((size - 1))" -D "$big.hdr" -o "$big.chunk" -w '%{http_code}' "$url" || true)
      cr=$(tr -d '\r' < "$big.hdr" 2>/dev/null | awk 'tolower($1) == "content-range:" {split($3, a, "-"); print a[1]}' | tail -1)
      if [ -f "$big.chunk" ] && [ "$code" = 206 ] && [ "$cr" = "$have" ]; then
        cat "$big.chunk" >> "$big"
      elif [ -f "$big.chunk" ] && [ "$code" = 200 ] && [ "$(stat -c %s "$big.chunk")" = "$size" ]; then
        mv "$big.chunk" "$big"   # the whole file arrived in one answer
      fi
      rm -f "$big.chunk" "$big.hdr"
      [ "$(stat -c %s "$big" 2>/dev/null || echo 0)" -ge "$size" ] && break
      echo "resume $i for $url ($(stat -c %s "$big" 2>/dev/null || echo 0) of $size bytes)" >&2; sleep 5
    done
    if [ "$(stat -c %s "$big" 2>/dev/null || echo 0)" = "$size" ] && [ "$(md5sum "$big" | cut -d' ' -f1)" = "$md5" ]; then
      break
    fi
    echo "checksum or size mismatch for $big (attempt $attempt); downloading again" >&2
    rm -f "$big"
    [ "$attempt" = 3 ] && { echo "FAILED $url" >&2; exit 1; }
  done
  gzip -t "$big"
  gzip -dc "$big" | awk -F'\t' '
      NR == 1 {for (i = 1; i <= NF; i++) {if ($i == "hm_chrom") c = i; if ($i == "hm_pos") p = i}
        if (!c || !p) {print "no hm_chrom/hm_pos column" > "/dev/stderr"; exit 1}; print; next}
      ($c == "14" && $p >= 52014946 && $p <= 53014946) || ($c == "22" && $p >= 36007049 && $p <= 37007049) {print}' \
    | gzip -n > "$dest.part"
  [ "$(gzip -dc "$dest.part" | wc -l)" -gt 100 ] || { echo "too few rows kept from $big" >&2; exit 1; }
  mv "$dest.part" "$dest"; rm -f "$big"
done

# ------------------------------------------------ FinnGen release 12, chronic kidney disease (N14_CHRONKIDNEYDIS)
F=https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_N14_CHRONKIDNEYDIS.gz
tabix_region "$F" "14:52014946-53014946" "$DL/finngen/ckd_chr14.tsv.gz" hash
tabix_region "$F" "22:36007049-37007049" "$DL/finngen/ckd_chr22.tsv.gz" hash
get "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/finngen_R12_manifest.tsv" \
    "$DL/finngen/finngen_R12_manifest.tsv"   # case and control counts per endpoint

# ------------------------------------------------ eQTL Catalogue: GTEx v8 gene expression, all 49 tissues
# The path table comes from the eQTL Catalogue resources repository. Each file holds every cis variant-gene pair; the
# two windows are kept for all genes (no header in the tabix stream; columns as in the eQTL Catalogue documentation).
get "https://raw.githubusercontent.com/eQTL-Catalogue/eQTL-Catalogue-resources/master/tabix/tabix_ftp_paths.tsv" \
    "$DL/eqtlcat/tabix_ftp_paths.tsv"
if [ "$CHECK_ONLY" = "1" ]; then
  check "$EQTL/QTD000356/QTD000356.all.tsv.gz.tbi"
else
  for q in $(awk -F'\t' '$3 == "GTEx" && $9 == "ge" {print $2}' "$DL/eqtlcat/tabix_ftp_paths.tsv" | sort); do
    grep -q "/QTS000015/$q/$q.all.tsv.gz" "$DL/eqtlcat/tabix_ftp_paths.tsv" || { echo "$q path not as expected" >&2; exit 1; }
    tabix_region "$EQTL/$q/$q.all.tsv.gz" "$W14" "$DL/eqtlcat/${q}_chr14.tsv.gz" none
    tabix_region "$EQTL/$q/$q.all.tsv.gz" "$W22" "$DL/eqtlcat/${q}_chr22.tsv.gz" none
  done
  n=$(ls "$DL"/eqtlcat/QTD*_chr14.tsv.gz | wc -l)
  [ "$n" = 49 ] || { echo "expected 49 GTEx datasets, found $n" >&2; exit 1; }
fi

# ------------------------------------------------ GTEx Portal API v2 (dataset gtex_v8): significant single-tissue eQTLs
G=https://gtexportal.org/api/v2
for v in chr22_36507049_C_T_b38 chr14_52514946_G_C_b38 chr14_52634212_G_C_b38 chr14_52648632_ACT_A_b38; do
  get "$G/association/singleTissueEqtl?variantId=$v&datasetId=gtex_v8" "$DL/gtex/singleTissueEqtl_$v.json"
done
get "$G/dataset/tissueSiteDetail?datasetId=gtex_v8&itemsPerPage=250" "$DL/gtex/tissueSiteDetail.json"

# ------------------------------------------------ Ensembl REST (GRCh38; release current at download, 116 in December 2026)
E=https://rest.ensembl.org
get "$E/info/data?content-type=application/json" "$DL/ensembl/info_data.json"
for w in 14:52014946-53014946 22:36007049-37007049; do
  get "$E/overlap/region/human/$w?feature=gene;content-type=application/json" "$DL/ensembl/genes_${w%%:*}.json"
done
for pair in rs117463339:rs74520652 rs74520652:rs145600547 rs117463339:rs145600547; do
  get "$E/ld/human/pairwise/${pair%%:*}/${pair#*:}?population_name=1000GENOMES:phase_3:EUR;content-type=application/json" \
      "$DL/ensembl/ld_${pair%%:*}_${pair#*:}.json"
done
if [ "$CHECK_ONLY" = "1" ]; then
  check "$E/info/ping?content-type=application/json"
elif [ ! -s "$DL/ensembl/vep.json" ]; then
  # VEP for the four variants, with MANE Select flags, SIFT and PolyPhen (returned by default for human)
  curl -fsS --retry 5 --retry-delay 10 --retry-all-errors -H 'Content-Type: application/json' -H 'Accept: application/json' \
       -X POST -d '{"ids": ["rs117463339", "rs74520652", "rs145600547", "rs146532334"], "mane": 1, "canonical": 1}' \
       "$E/vep/human/id" -o "$DL/ensembl/vep.json.part"
  mv "$DL/ensembl/vep.json.part" "$DL/ensembl/vep.json"
  echo "get  $E/vep/human/id -> $DL/ensembl/vep.json"
else
  echo "have $DL/ensembl/vep.json"
fi
# LD of the top eQTL variant of each chromosome 14 gene in each tissue (found from the extracts) with rs117463339
# and rs74520652 (1000 Genomes phase 3 EUR, Ensembl pairwise endpoint).
if [ "$CHECK_ONLY" != "1" ]; then
  "$PY" $A/00_fetch_ld.py
fi

if [ "$CHECK_ONLY" = "1" ]; then
  if [ "$FAILED" -gt 0 ]; then echo "$FAILED source(s) failed" >&2; exit 1; fi
  echo "all sources answered"
fi
