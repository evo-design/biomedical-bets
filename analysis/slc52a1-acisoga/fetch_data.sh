#!/usr/bin/env bash
# Download every public input used by analysis/slc52a1-acisoga.
#
# Destinations (shared/paths.py): DL = ${BB_DATA:-data}/slc52a1-acisoga/dl; PUBLIC = ${BB_PUBLIC:-$BB_DATA/public}.
# Run from the repository root. Files that already exist and are non-empty are kept, so a second run only checks.
# All inputs are open access; none needs a login or a data access agreement.
#
#   bash analysis/slc52a1-acisoga/fetch_data.sh               # download what is missing (about 17 GB, mostly colocalisation)
#   CHECK_ONLY=1 bash analysis/slc52a1-acisoga/fetch_data.sh  # only check that every source answers
#
# Inputs
#   Open Targets Platform release 26.12, parquet outputs, from the EBI FTP server over HTTP:
#     http://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output/<dataset>/<file>.parquet
#     datasets: target, study, credible_set, credible_set_variant, l2g_prediction, colocalisation
#     If OT_MIRROR names a directory holding a complete mirror of the same release (same file names), each dataset
#     directory is linked to it instead of downloaded; links are only checked against the server's file list.
#   GWAS Catalog harmonised summary statistics, CLSA plasma (Chen et al. 2023): acisoga (GCST90199962) and
#     N-acetylisoputreanine (GCST90200195), read by remote tabix over GRCh38 chr17:4.70-5.40 Mb.
#   eQTL Catalogue, GTEx v8 transverse colon gene expression (QTD000231), same window, rows for SLC52A1
#     (ENSG00000132517) only.
#   Human Protein Atlas release 26, consensus tissue RNA (nTPM).
#   GENCODE v44 basic annotation (gene coordinates for the locus map), shared in PUBLIC/raw.
# Needs curl, gzip, awk and the tabix command (htslib; BB_TABIX to override).
set -euo pipefail

DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/slc52a1-acisoga/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
TABIX="${BB_TABIX:-tabix}"
OTURL="http://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output"
OT_MIRROR="${OT_MIRROR:-}"
GWAS=http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics
REGION="17:4700000-5400000"
FAILED=0
mkdir -p "$DL"/{opentargets_26.12,gwas,eqtlcat,hpa} "$PUB/raw"

check() {  # check URL: a 1-byte range request must answer 200 or 206
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

get() {  # get URL DEST (whole file)
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  if [ -L "$(dirname "$dest")" ]; then
    echo "ERROR: $dest is missing from a linked mirror; remove the link to download the dataset afresh" >&2; exit 1
  fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --retry 5 --retry-delay 20 --retry-all-errors -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

tabix_region() {  # tabix_region URL REGION DEST: header line plus the rows in REGION, by remote tabix
  local url="$1" reg="$2" dest="$3" tmp t
  if [ "$CHECK_ONLY" = "1" ]; then check "$url.tbi"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  echo "tabix $url $reg -> $dest"
  tmp=$(mktemp -d)
  for t in 1 2 3 4 5; do
    if (cd "$tmp" && rm -f hdr.tsv rows.tsv && curl -fsS --max-time 120 -r 0-262143 -o head.gz "$url" \
        && { (gzip -dc head.gz 2>/dev/null || true) | head -1 > hdr.tsv; } && [ -s hdr.tsv ] \
        && "$TABIX" "$url" "$reg" > rows.tsv); then
      break
    fi
    echo "retry $t for $url" >&2; sleep $((10 * t))
    [ "$t" = 5 ] && { echo "FAILED $url" >&2; rm -rf "$tmp"; exit 1; }
  done
  [ -s "$tmp/rows.tsv" ] || { echo "no rows in $reg for $url" >&2; rm -rf "$tmp"; exit 1; }
  cat "$tmp/hdr.tsv" "$tmp/rows.tsv" > "$dest.part"; mv "$dest.part" "$dest"; rm -rf "$tmp"
}

gwas_url() {  # GWAS Catalog harmonised file for an accession
  local acc="$1" n lo
  n=$((10#${acc#GCST})); lo=$(( (n - 1) / 1000 * 1000 + 1 ))
  printf '%s/GCST%08d-GCST%08d/%s/harmonised/%s.h.tsv.gz' "$GWAS" "$lo" $((lo + 999)) "$acc" "$acc"
}

# ---------------------------------------------------------------- Open Targets Platform 26.12
# ot_files.tsv lists the parquet files of each dataset (name and size) as downloaded for this analysis. When every
# listed file is present with that size, the dataset is taken as complete without asking the server for its listing,
# so a re-run from cached inputs needs no network (the EBI FTP server was unreachable from our cluster at times).
MANIFEST="$(dirname "$0")/ot_files.tsv"
for ds in target study credible_set credible_set_variant l2g_prediction colocalisation; do
  if [ "$CHECK_ONLY" = "1" ]; then check "$OTURL/$ds/"; continue; fi
  if [ -s "$MANIFEST" ]; then
    want=0; ok=0
    while IFS=$'\t' read -r mds mf mb; do
      [ "$mds" = "$ds" ] || continue
      want=$((want + 1))
      f="$DL/opentargets_26.12/$ds/$mf"
      [ -s "$f" ] && [ "$(stat -L -c %s "$f")" = "$mb" ] && ok=$((ok + 1))
    done < <(tail -n +2 "$MANIFEST")
    if [ "$want" -gt 0 ] && [ "$ok" -eq "$want" ]; then
      echo "have $DL/opentargets_26.12/$ds ($ok of $want parquet files in ot_files.tsv, sizes match)"
      continue
    fi
    echo "warning: $ds has $ok of $want files in ot_files.tsv with matching sizes; checking the server listing" >&2
  fi
  listing=$(curl -fsSL --retry 5 --retry-delay 20 --max-time 300 "$OTURL/$ds/")
  files=$(printf '%s\n' "$listing" | grep -o 'href="[^"/?]*\.parquet"' | sed 's/^href="//; s/"$//' | sort -u)
  n=$(printf '%s\n' "$files" | grep -c . || true)
  [ "$n" -gt 0 ] || { echo "ERROR: no parquet files listed at $OTURL/$ds/" >&2; exit 1; }
  dest="$DL/opentargets_26.12/$ds"
  if [ ! -e "$dest" ] && [ -n "$OT_MIRROR" ] && [ -d "$OT_MIRROR/$ds" ]; then
    ln -s "$OT_MIRROR/$ds" "$dest"; echo "link $dest -> $OT_MIRROR/$ds"
  fi
  for f in $files; do get "$OTURL/$ds/$f" "$dest/$f"; done
  have=$(find -L "$dest" -maxdepth 1 -name '*.parquet' -size +0 | wc -l)
  echo "have $dest ($have of $n parquet files)"
  [ "$have" -ge "$n" ] || { echo "ERROR: $ds incomplete" >&2; exit 1; }
done

# ---------------------------------------------------------------- CLSA summary statistics (GWAS Catalog)
tabix_region "$(gwas_url GCST90199962)" "$REGION" "$DL/gwas/clsa_acisoga.tsv"
tabix_region "$(gwas_url GCST90200195)" "$REGION" "$DL/gwas/clsa_n_acetylisoputreanine.tsv"

# ---------------------------------------------------------------- eQTL Catalogue: GTEx v8 transverse colon, SLC52A1
Q=QTD000231
if [ "$CHECK_ONLY" = "1" ]; then
  check "http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/$Q/$Q.all.tsv.gz.tbi"
elif [ -s "$DL/eqtlcat/${Q}_SLC52A1.tsv" ]; then
  echo "have $DL/eqtlcat/${Q}_SLC52A1.tsv"
else
  tabix_region "http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/$Q/$Q.all.tsv.gz" "$REGION" \
      "$DL/eqtlcat/${Q}_all_genes.tsv"
  awk -F'\t' 'NR == 1 {for (i = 1; i <= NF; i++) if ($i == "gene_id") g = i; print; next} $g == "ENSG00000132517"' \
      "$DL/eqtlcat/${Q}_all_genes.tsv" > "$DL/eqtlcat/${Q}_SLC52A1.tsv.part"
  mv "$DL/eqtlcat/${Q}_SLC52A1.tsv.part" "$DL/eqtlcat/${Q}_SLC52A1.tsv"; rm -f "$DL/eqtlcat/${Q}_all_genes.tsv"
fi

# ---------------------------------------------------------------- Human Protein Atlas 26 and GENCODE v44
# versioned release-26 host (it redirects to www.proteinatlas.org while 26 is the current release); md5 of the
# release-26 file (zip member dated 2026-11-10), checked so that a later release cannot silently change the values
get "https://v26.proteinatlas.org/download/tsv/rna_tissue_consensus.tsv.zip" "$DL/hpa/rna_tissue_consensus.tsv.zip"
if [ "$CHECK_ONLY" != "1" ]; then
  HPA_MD5=bf3c20aba92845fa5fbc59ea696a13e3
  got=$(md5sum "$DL/hpa/rna_tissue_consensus.tsv.zip" | cut -d' ' -f1)
  if [ "$got" != "$HPA_MD5" ]; then
    echo "ERROR: $DL/hpa/rna_tissue_consensus.tsv.zip md5 $got, expected $HPA_MD5 (HPA release 26)" >&2; exit 1
  fi
fi
get "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz" \
    "$PUB/raw/gencode_v44_annotation.gtf.gz"

# gene records of GENCODE v44 that overlap chr17:4.90-5.20 Mb (the locus map)
if [ "$CHECK_ONLY" != "1" ] && [ ! -s "$DL/gencode/chr17_4.9-5.2Mb_genes.gtf" ]; then
  mkdir -p "$DL/gencode"
  gzip -dc "$PUB/raw/gencode_v44_annotation.gtf.gz" \
    | awk -F'\t' '$1 == "chr17" && $3 == "gene" && $4 <= 5200000 && $5 >= 4900000' > "$DL/gencode/genes.part"
  mv "$DL/gencode/genes.part" "$DL/gencode/chr17_4.9-5.2Mb_genes.gtf"
fi

if [ "$CHECK_ONLY" = "1" ]; then
  if [ "$FAILED" -gt 0 ]; then echo "$FAILED source(s) failed" >&2; exit 1; fi
  echo "all sources answered"
fi
