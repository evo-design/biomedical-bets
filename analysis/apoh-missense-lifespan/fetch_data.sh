#!/usr/bin/env bash
# Download every public input used by analysis/apoh-missense-lifespan (run from the repository root).
#
# Destination: DL = ${BB_DATA:-data}/apoh-missense-lifespan/dl (see shared/paths.py). Files that already exist and are
# non-empty are kept, so a second run downloads nothing. A large file or an Open Targets dataset directory may be a
# symbolic link to an existing complete copy of the same release; links are only checked, never written to. The
# analysis used copies downloaded on December 25-26, 2026. All inputs are open access.
#
#   bash analysis/apoh-missense-lifespan/fetch_data.sh               # download what is missing
#   CHECK_ONLY=1 bash analysis/apoh-missense-lifespan/fetch_data.sh  # only check that every source answers
#
# Inputs
#   Open Targets Platform release 26.12 parquet outputs (study, credible_set, credible_set_variant, colocalisation),
#     http://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output/<dataset>/ (about 16 GB; the HTTPS address
#     of the same server was unreachable from our cluster in December 2026, and HTTP serves identical files)
#   Timmers et al. 2019 parental lifespan GWAS (UK Biobank and LifeGen, HRC imputation, GRCh37), Edinburgh DataShare
#     handle 10283/3209, file lifegen_phase2_bothpl_alldr_2017_09_18.tsv.gz (483,395,501 bytes,
#     MD5 9209bf29b5cf281bba35934dcf708538)
#   Deelen et al. 2019 longevity GWAS (survival to the 90th percentile age), GWAS Catalog GCST008598
#   FinnGen release 12 summary statistics (GRCh38): statin purchase (RX_STATIN) and atrial fibrillation (I9_AF),
#     APOH window chr17:66,100,000-66,450,000 read by remote tabix, and the release manifest
#   Pan-UK Biobank flat files (GRCh37; European-ancestry columns used): LDL cholesterol (30780), apolipoprotein B
#     (30640), triglycerides (30870), and lipoprotein(a) (30790), all inverse-rank-normalized, window
#     17:64,090,000-64,450,000 by remote tabix
#   UCSC liftOver chain hg38ToHg19 (to place GRCh38 variants on GRCh37)
# Needs curl, gzip, and the tabix command (htslib; BB_TABIX to override).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/apoh-missense-lifespan/dl"
TABIX="${BB_TABIX:-tabix}"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0
OTURL="http://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output"
FG=https://storage.googleapis.com/finngen-public-data-r12/summary_stats
PU=https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files
TIMMERS="https://datashare.ed.ac.uk/server/api/core/bitstreams/d3d9edc2-ade5-453c-82ab-0f7721b3dcc6/content"
DEELEN="http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST008001-GCST009000/GCST008598/Results_90th_percentile.txt.gz"
CHAIN="https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz"
mkdir -p "$DL"/{finngen,panukb,timmers2019,deelen2019,ucsc}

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
# Release 26.12 is fixed: study has 2 parquet files, credible_set 1, credible_set_variant 20, colocalisation 200. A
# dataset that already has all its files is not listed again; otherwise the server directory is listed and every
# missing file is downloaded.
for spec in study:2 credible_set:1 credible_set_variant:20 colocalisation:200; do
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

# ------------------------------------------------ outcome GWAS: parental lifespan and longevity (GRCh37, whole files)
get "$TIMMERS" "$DL/timmers2019/lifegen_phase2_bothpl_alldr_2017_09_18.tsv.gz"
if [ "$CHECK_ONLY" != "1" ]; then
  sz=$(stat -L -c %s "$DL/timmers2019/lifegen_phase2_bothpl_alldr_2017_09_18.tsv.gz")
  [ "$sz" = 483395501 ] || { echo "ERROR: Timmers file has $sz bytes, expected 483395501" >&2; exit 1; }
fi
get "$DEELEN" "$DL/deelen2019/Results_90th_percentile.txt.gz"

# ------------------------------------------------ FinnGen release 12 (GRCh38)
get "$FG/finngen_R12_manifest.tsv" "$DL/finngen/finngen_R12_manifest.tsv"
for ep in RX_STATIN I9_AF; do
  region "$FG/release/finngen_R12_$ep.gz" "17:66100000-66450000" "$DL/finngen/${ep}_apoh.tsv.gz" hash
done

# ------------------------------------------------ Pan-UK Biobank (release 2020, GRCh37)
for ph in biomarkers-30780-both_sexes-irnt biomarkers-30640-both_sexes-irnt biomarkers-30870-both_sexes-irnt \
          biomarkers-30790-both_sexes-irnt; do
  region "$PU/$ph.tsv.bgz" "17:64090000-64450000" "$DL/panukb/${ph}_apoh.tsv.gz" first
done

# ------------------------------------------------ UCSC liftOver chain
get "$CHAIN" "$DL/ucsc/hg38ToHg19.over.chain.gz"

# ------------------------------------------------ Ensembl VEP (REST, GRCh38): consequences of the 26 members of the six
# Olink APOH credible sets in Open Targets 26.12 (one POST request; canonical transcripts flagged)
VEP="https://rest.ensembl.org/vep/homo_sapiens/region?canonical=1"
MEMBERS="17_66214462_A_C 17_66247762_C_T 17_66249003_T_C 17_66248660_C_A 17_66222426_T_C 17_66222499_C_T
17_66226833_T_TA 17_66225335_C_T 17_66226046_C_T 17_66225869_T_G 17_66217212_G_A 17_66227051_T_C 17_66227067_A_G
17_66211590_T_C 17_66211733_T_C 17_66211856_C_T 17_66197477_G_A 17_66240382_C_T 17_66240838_G_A 17_66201486_T_A
17_66245298_G_T 17_66246011_G_A 17_66246055_G_C 17_66391861_C_G 17_66284385_C_T 17_66304163_T_C"
mkdir -p "$DL/ensembl"
for g in APOH PRKCA; do   # gene coordinates for the locus panel
  get "https://rest.ensembl.org/lookup/symbol/homo_sapiens/$g?content-type=application/json" "$DL/ensembl/gene_$g.json"
done
if [ "$CHECK_ONLY" = "1" ]; then
  curl -fsS --max-time 60 "https://rest.ensembl.org/info/ping?content-type=application/json" >/dev/null \
    && echo "ok   $VEP" || { echo "FAIL $VEP" >&2; FAILED=$((FAILED + 1)); }
elif [ -s "$DL/ensembl/vep_apoh_members.json" ]; then
  echo "have $DL/ensembl/vep_apoh_members.json"
else
  body=$(for v in $MEMBERS; do IFS=_ read -r c p r a <<< "$v"; printf '"%s %s %s:%s:%s:%s %s %s . . ."\n' \
           "$c" "$p" "$c" "$p" "$r" "$a" "$r" "$a"; done | paste -sd, -)
  echo "post $VEP -> $DL/ensembl/vep_apoh_members.json"
  curl -fsS --retry 8 --retry-delay 15 --retry-all-errors --max-time 300 -H 'Content-Type: application/json' \
    -H 'Accept: application/json' -d "{\"variants\": [$body]}" -o "$DL/ensembl/vep_apoh_members.json.part" "$VEP"
  mv "$DL/ensembl/vep_apoh_members.json.part" "$DL/ensembl/vep_apoh_members.json"
fi

if [ "$CHECK_ONLY" = "1" ]; then
  [ "$FAILED" = 0 ] || { echo "$FAILED source(s) did not answer" >&2; exit 1; }
  echo "all sources answer"
fi
echo "fetch_data.sh done"
