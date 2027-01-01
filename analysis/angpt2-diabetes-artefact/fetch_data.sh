#!/usr/bin/env bash
# Download every public input used by analysis/angpt2-diabetes-artefact (run from the repository root).
#
# Destination: DL = ${BB_DATA:-data}/angpt2-diabetes-artefact/dl (see shared/paths.py). Files that already exist and
# are non-empty are kept, so a second run downloads nothing. The analysis used copies downloaded on 25-26 December
# 2026. All inputs are open access; none needs a login or a data access agreement.
#
#   bash analysis/angpt2-diabetes-artefact/fetch_data.sh               # download what is missing (a few MB)
#   CHECK_ONLY=1 bash analysis/angpt2-diabetes-artefact/fetch_data.sh  # only check that every source answers
#
# Variant of interest: rs4841133 (chr8:9,326,154 A>G on GRCh38; 8:9,183,664 on GRCh37), 175 kb from PPP1R3B and
# 2.76 Mb from ANGPT2. Summary statistics are tabix-indexed on their public servers, so only the needed windows are
# read by remote tabix (htslib fetches the index and the few compressed blocks that cover each window).
# Needs curl, gzip, the tabix command (htslib; BB_TABIX to override).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/angpt2-diabetes-artefact/dl"
TABIX="${BB_TABIX:-tabix}"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0
OT=https://api.platform.opentargets.org/api/v4/graphql
FG=https://storage.googleapis.com/finngen-public-data-r12/summary_stats
PU=https://pan-ukb-us-east-1.s3.amazonaws.com
mkdir -p "$DL"/{finngen,panukb,opentargets,ensembl}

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
  curl -fsSL --retry 8 --retry-delay 15 --retry-all-errors --max-time 600 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
  sleep 0.5   # be polite to the REST servers
}

graphql() {  # graphql QUERY DEST: POST one Open Targets Platform GraphQL query, keep the JSON answer
  local query="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then
    curl -fsS --max-time 60 -H 'Content-Type: application/json' -d '{"query":"{ meta { name } }"}' "$OT" >/dev/null \
      && echo "ok   $OT" || { echo "FAIL $OT" >&2; FAILED=$((FAILED + 1)); }
    return 0
  fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  echo "post $OT -> $dest"
  curl -fsS --retry 8 --retry-delay 15 --retry-all-errors --max-time 300 -H 'Content-Type: application/json' \
    -d "{\"query\":\"$query\"}" -o "$dest.part" "$OT"
  grep -q '"errors"' "$dest.part" && { echo "GraphQL error in $dest.part" >&2; exit 1; }
  mv "$dest.part" "$dest"
}

region() {  # region URL REGION DEST MODE: rows in REGION by remote tabix, with the header line on top, gzipped.
  # MODE = hash: the header is the '#' line printed by tabix -h (FinnGen); MODE = first: the header is the first line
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

# ------------------------------------------------ FinnGen release R12, type 2 diabetes (endpoint T2D), GRCh38
# Manifest (case and control counts); rs4841133 +/- 500 kb (colocalisation window); the ANGPT2 region with the leads
# of the gene-proximal ANGPT2 credible sets (chr8:6.42-6.80 Mb).
get "$FG/finngen_R12_manifest.tsv" "$DL/finngen/finngen_R12_manifest.tsv"
region "$FG/release/finngen_R12_T2D.gz" "8:8826154-9826154" "$DL/finngen/T2D_rs4841133_500kb.tsv.gz" hash
region "$FG/release/finngen_R12_T2D.gz" "8:6400000-6820000" "$DL/finngen/T2D_angpt2_region.tsv.gz" hash

# ------------------------------------------------ Pan-UK Biobank (release 2020, GRCh37): T2D (phecode 250.2), HbA1c
get "$PU/sumstats_release/phenotype_manifest.tsv.bgz" "$DL/panukb/phenotype_manifest.tsv.bgz"
region "$PU/sumstats_flat_files/phecode-250.2-both_sexes.tsv.bgz" "8:9183000-9184500" \
       "$DL/panukb/phecode-250.2_rs4841133.tsv.gz" first
region "$PU/sumstats_flat_files/biomarkers-30750-both_sexes-irnt.tsv.bgz" "8:9183000-9184500" \
       "$DL/panukb/biomarkers-30750-irnt_rs4841133.tsv.gz" first

# ------------------------------------------------ Open Targets Platform (GraphQL API)
# (1) every credible set of the UK Biobank Olink ANGPT2 study, with the members (log Bayes factors) of each set;
# (2) every credible set that contains rs4841133 (three pages of up to 500).
graphql "{ meta { dataVersion { year month iteration } } study(studyId: \\\"UKB_PPP_EUR_ANGPT2_O15123_OID21463_v1\\\") { id traitFromSource nSamples target { approvedSymbol genomicLocation { chromosome start end strand } } credibleSets(page: {index: 0, size: 50}) { count rows { studyLocusId isTransQtl pValueMantissa pValueExponent beta standardError finemappingMethod locusStart locusEnd variant { id rsIds } locus(page: {index: 0, size: 200}) { count rows { variant { id rsIds } logBF posteriorProbability beta } } } } } }" \
    "$DL/opentargets/angpt2_study_credible_sets.json"
for i in 0 1 2; do
  graphql "{ meta { dataVersion { year month iteration } } variant(variantId: \\\"8_9326154_A_G\\\") { id rsIds credibleSets(page: {index: $i, size: 500}) { count rows { studyLocusId isTransQtl pValueMantissa pValueExponent beta variant { id } study { id studyType projectId nSamples traitFromSource target { approvedSymbol genomicLocation { chromosome start end strand } } } } } } }" \
      "$DL/opentargets/rs4841133_credible_sets_page$i.json"
done

# (3) gnomAD allele frequencies of the leads of the six ANGPT2 credible sets not flagged trans (for approximate
# marginal pQTL effects in step 4)
for v in 8_9326154_A_G 8_6421990_C_T 8_6533781_A_G 8_6521263_C_A 8_6623373_G_A 8_6797870_A_G; do
  graphql "{ variant(variantId: \\\"$v\\\") { id rsIds alleleFrequencies { populationName alleleFrequency } } }" \
      "$DL/opentargets/af_$v.json"
done
# ------------------------------------------------ Ensembl REST (GRCh38): gene coordinates and pairwise LD
for g in ANGPT2 PPP1R3B; do
  get "https://rest.ensembl.org/lookup/symbol/homo_sapiens/$g?content-type=application/json" "$DL/ensembl/gene_$g.json"
done
get "https://rest.ensembl.org/ld/human/pairwise/rs4841133/rs4841132?population_name=1000GENOMES:phase_3:EUR;content-type=application/json" \
    "$DL/ensembl/ld_rs4841133_rs4841132_EUR.json"

if [ "$CHECK_ONLY" = "1" ]; then
  [ "$FAILED" = 0 ] || { echo "$FAILED source(s) did not answer" >&2; exit 1; }
  echo "all sources answer"
fi
