#!/usr/bin/env bash
# Download every public input used by analysis/ctsh-coronary-locus (run from the repository root).
#
# Destination: DL = ${BB_DATA:-data}/ctsh-coronary-locus/dl (see shared/paths.py). Files that already exist and are
# non-empty are kept, so a second run downloads nothing. An Open Targets dataset directory may be a symbolic link to an
# existing complete copy of the same release; links are only checked, never written to. The analysis used copies
# downloaded on December 25-27, 2026. All inputs are open access.
#
#   bash analysis/ctsh-coronary-locus/fetch_data.sh               # download what is missing
#   CHECK_ONLY=1 bash analysis/ctsh-coronary-locus/fetch_data.sh  # only check that every source answers
#
# Inputs
#   Open Targets Platform release 26.12 parquet outputs (study, credible_set, credible_set_variant, colocalisation,
#     l2g_prediction, target), http://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output/<dataset>/ (the
#     HTTPS address of the same server was unreachable from our cluster in December 2026; HTTP serves identical files)
#   FinnGen release 12 summary statistics (GRCh38), coronary heart disease (I9_CHD), chr15:77,900,000-79,950,000 (about
#     1 Mb either side of CTSH) by remote tabix, and the release manifest
#   Pan-UK Biobank flat file (GRCh37), phecode 411.4 (coronary atherosclerosis), 15:78,190,000-80,250,000 by remote tabix
#   eQTL Catalogue QTD000584 (Sun et al. 2018, INTERVAL SomaScan plasma proteins, GRCh38): the rows of the CTSH aptamers
#     at six CTSH pQTL lead positions, by remote tabix
#   Ensembl REST (GRCh38): pairwise linkage disequilibrium in 1000 Genomes phase 3 Europeans between rs7165139 and
#     other lead variants (the service returns nothing for pairs with low r2); gene coordinates for the locus panel
#   1000 Genomes phase 3 (GRCh37) chromosome 15 genotypes: the rows of eight lead variants by remote tabix, and the
#     sample panel file (to compute r2 among the 503 Europeans for every pair, including weakly linked ones)
#   UCSC liftOver chain hg38ToHg19 (to place GRCh38 variants on GRCh37)
# Needs curl, gzip, and the tabix command (htslib; BB_TABIX to override).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/ctsh-coronary-locus/dl"
TABIX="${BB_TABIX:-tabix}"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0
OTURL="http://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output"
FG=https://storage.googleapis.com/finngen-public-data-r12/summary_stats
PU=https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files
EQTLCAT=http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000035/QTD000584/QTD000584.all.tsv.gz
CHAIN="https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz"
ENS=https://rest.ensembl.org
KG=https://s3.amazonaws.com/1000genomes/release/20130502
KGVCF="$KG/ALL.chr15.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz"
mkdir -p "$DL"/{finngen,panukb,eqtlcatalogue,ensembl,ucsc,1000g}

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
    echo "ERROR: $dest is missing from a linked copy; remove the link to download afresh" >&2; exit 1
  fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --retry 8 --retry-delay 15 --retry-all-errors -C - -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

region() {  # region URL REGION DEST MODE: rows in REGION by remote tabix, header line on top, gzipped.
  # MODE = hash: the header is the '#' line printed by tabix -H (FinnGen); MODE = first: the header is the first line
  # of the bgzip stream (Pan-UKBB flat files).
  local url="$1" reg="$2" dest="$3" mode="$4" tmp t
  if [ "$CHECK_ONLY" = "1" ]; then check "$url.tbi"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  echo "tabix $url $reg -> $dest"
  tmp=$(mktemp -d)
  for t in 1 2 3 4 5 6; do
    if (cd "$tmp" && rm -f hdr.tsv rows.tsv && case "$mode" in
          hash)  "$TABIX" -H "$url" | tail -1 > hdr.tsv && [ -s hdr.tsv ] ;;
          first) curl -fsS --max-time 120 -r 0-262143 -o head.gz "$url" \
                   && { (gzip -dc head.gz 2>/dev/null || true) | head -1 > hdr.tsv; } && [ -s hdr.tsv ] ;;
        esac && "$TABIX" "$url" "$reg" > rows.tsv); then
      break
    fi
    echo "retry $t for $url" >&2; sleep $((15 * t))
    [ "$t" = 6 ] && { echo "FAILED $url" >&2; rm -rf "$tmp"; exit 1; }
  done
  [ -s "$tmp/rows.tsv" ] || { echo "no rows in $reg for $url" >&2; rm -rf "$tmp"; exit 1; }
  cat "$tmp/hdr.tsv" "$tmp/rows.tsv" | gzip -n > "$dest.part"; mv "$dest.part" "$dest"; rm -rf "$tmp"
}

# ------------------------------------------------ Open Targets Platform 26.12 (bulk parquet)
# Release 26.12 is fixed: study has 2 parquet files, credible_set 1, credible_set_variant 20, colocalisation 200,
# l2g_prediction 3, target 1. A
# dataset that already has all its files is not listed again; otherwise the server directory is listed and every
# missing file is downloaded.
for spec in study:2 credible_set:1 credible_set_variant:20 colocalisation:200 l2g_prediction:3 target:1; do
  ds="${spec%%:*}"; n="${spec##*:}"
  if [ "$CHECK_ONLY" = "1" ]; then check "$OTURL/$ds/"; continue; fi
  have=0   # a dataset folder that does not exist yet holds no files
  if [ -d "$DL/opentargets_26.12/$ds" ]; then
    have=$(find -L "$DL/opentargets_26.12/$ds" -maxdepth 1 -name '*.parquet' -size +0 | wc -l)
  fi
  if [ "$have" -lt "$n" ]; then
    listing=$(curl -fsSL --retry 5 --retry-delay 20 --max-time 300 "$OTURL/$ds/")
    files=$(printf '%s\n' "$listing" | { grep -o 'href="[^"/?]*\.parquet"' || true; } | sed 's/^href="//; s/"$//' | sort -u)
    [ -n "$files" ] || { echo "ERROR: no parquet files listed at $OTURL/$ds/" >&2; exit 1; }
    for f in $files; do
      dest="$DL/opentargets_26.12/$ds/$f"
      [ -s "$dest" ] && continue
      get "$OTURL/$ds/$f" "$dest"
    done
    have=$(find -L "$DL/opentargets_26.12/$ds" -maxdepth 1 -name '*.parquet' -size +0 | wc -l)
  fi
  echo "have $DL/opentargets_26.12/$ds ($have of $n parquet files)"
  [ "$have" -ge "$n" ] || { echo "ERROR: $ds incomplete" >&2; exit 1; }
done

# ------------------------------------------------ FinnGen release 12 (GRCh38)
get "$FG/finngen_R12_manifest.tsv" "$DL/finngen/finngen_R12_manifest.tsv"
region "$FG/release/finngen_R12_I9_CHD.gz" "15:77900000-79950000" "$DL/finngen/I9_CHD_15q25.tsv.gz" hash

# ------------------------------------------------ Pan-UK Biobank (release 2020, GRCh37)
region "$PU/phecode-411.4-both_sexes.tsv.bgz" "15:78190000-80250000" "$DL/panukb/phecode-411.4-both_sexes_15q25.tsv.gz" first

# ------------------------------------------------ eQTL Catalogue QTD000584 (INTERVAL SomaScan): CTSH aptamer rows at
# rs7165139, rs79123103, rs62013198, rs2289702, rs12442870, and rs60250730 (GRCh38 positions)
dest="$DL/eqtlcatalogue/QTD000584_CTSH_rows.tsv.gz"
if [ "$CHECK_ONLY" = "1" ]; then check "$EQTLCAT.tbi"
elif [ -s "$dest" ]; then echo "have $dest"
else
  tmp=$(mktemp -d)
  (cd "$tmp" && curl -fsS --max-time 120 -r 0-65535 -o head.gz "$EQTLCAT" && { (gzip -dc head.gz 2>/dev/null || true) | head -1 > rows.tsv; }
   for pos in 78853901 78928225 78931980 78944951 78945352 78945802; do
     "$TABIX" "$EQTLCAT" "15:$pos-$pos" | awk -F'\t' '$1 ~ /^CTSH\./' >> rows.tsv
   done)
  [ "$(wc -l < "$tmp/rows.tsv")" -gt 1 ] || { echo "no CTSH rows from $EQTLCAT" >&2; rm -rf "$tmp"; exit 1; }
  gzip -n -c "$tmp/rows.tsv" > "$dest.part"; mv "$dest.part" "$dest"; rm -rf "$tmp"
  echo "have $dest"
fi

# ------------------------------------------------ Ensembl REST: LD with rs7165139 (1000 Genomes phase 3 EUR), genes
for rs in rs147228279 rs79123103 rs62013198 rs2289702 rs12442870 rs60250730; do
  get "$ENS/ld/human/pairwise/rs7165139/$rs?population_name=1000GENOMES:phase_3:EUR;content-type=application/json" \
      "$DL/ensembl/ld_rs7165139_${rs}_EUR.json"
done
for g in ADAMTS7 MORF4L1 CTSH RASGRF1 CHRNA5 PSMA4; do
  get "$ENS/lookup/symbol/homo_sapiens/$g?content-type=application/json" "$DL/ensembl/gene_$g.json"
done

# ------------------------------------------------ 1000 Genomes phase 3 (GRCh37): genotype rows of the coloc lead
# rs7165139 (79146243), FinnGen CHD signal-2 lead rs147228279 (79142159), signal-1 lead (79066653), ADAMTS7 Ser214Pro
# rs3825807 (79089111), and the CTSH pQTL leads rs79123103 (79220567), rs62013198 (79224322), rs2289702 (79237293),
# and rs12442870 (79237694). GRCh37 positions from the UCSC chain (all on the + strand). The main CTSH pQTL lead
# (GRCh38 15:78945802 C/G, GRCh37 79238144) lies in a tandem repeat and is not in 1000 Genomes phase 3.
get "$KG/integrated_call_samples_v3.20130502.ALL.panel" "$DL/1000g/integrated_call_samples_v3.20130502.ALL.panel"
dest="$DL/1000g/chr15_leads.vcf.gz"
if [ "$CHECK_ONLY" = "1" ]; then check "$KGVCF.tbi"
elif [ -s "$dest" ]; then echo "have $dest"
else
  tmp=$(mktemp -d)
  (cd "$tmp" && "$TABIX" -H "$KGVCF" | tail -1 > rows.vcf
   for pos in 79066653 79089111 79142159 79146243 79220567 79224322 79237293 79237694; do
     "$TABIX" "$KGVCF" "15:$pos-$pos" | awk -F'\t' -v p="$pos" '$2 == p' >> rows.vcf
   done)
  n=$(grep -vc '^#' "$tmp/rows.vcf" || true)
  [ "$n" -ge 8 ] || { echo "expected 8 or more 1000 Genomes rows, got $n" >&2; rm -rf "$tmp"; exit 1; }
  gzip -n -c "$tmp/rows.vcf" > "$dest.part"; mv "$dest.part" "$dest"; rm -rf "$tmp"
  echo "have $dest ($n rows)"
fi

# ------------------------------------------------ UCSC liftOver chain
get "$CHAIN" "$DL/ucsc/hg38ToHg19.over.chain.gz"

if [ "$CHECK_ONLY" = "1" ]; then
  [ "$FAILED" = 0 ] || { echo "$FAILED source(s) did not answer" >&2; exit 1; }
  echo "all sources answer"
fi
echo "fetch_data.sh done"
