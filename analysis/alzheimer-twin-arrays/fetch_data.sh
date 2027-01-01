#!/usr/bin/env bash
# Download every public input used by analysis/alzheimer-twin-arrays.
#
# Destination: DL = ${BB_DATA:-data}/alzheimer-twin-arrays. Run from the repository root. Files that already exist and
# are non-empty are skipped, so a second run downloads nothing. All inputs are open access.
#
#   bash analysis/alzheimer-twin-arrays/fetch_data.sh                # download what is missing (about 270 MB)
#   CHECK_ONLY=1 bash analysis/alzheimer-twin-arrays/fetch_data.sh   # only check that every URL answers
#
# Inputs
#   GEO series matrices GSE33000, GSE44770 (Alzheimer prefrontal cortex, Agilent GPL4372) and GSE76885 (systemic
#     sclerosis skin, two-colour Agilent GPL6480); GPL4372 and GPL6480 annotation files.
#   GSE76885: the GEO text record of sample GSM2039774 (VALUE definition) and 13 raw scanner files (12 GenePix .gpr
#     and 1 Stanford Microarray Database export) chosen to cover controls and baseline SSc biopsies.
#   Papers: PubMed Central full-text XML (NCBI E-utilities efetch) for every PMC paper in propagation_curated.tsv, and
#     Europe PMC records (abstracts) for the three papers without PMC full text.
#   Europe PMC search for "GSE44770" (all records), the corpus from which the papers were classified.
# The GEO files and papers were downloaded on 24-25 December 2026; GEO matrices are not versioned, so the record
# dates written by 01_overlap.py and 04_ssc_header.py (last update dates in the headers) identify what was read.
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/alzheimer-twin-arrays"
A=analysis/alzheimer-twin-arrays
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0
GEO=https://ftp.ncbi.nlm.nih.gov/geo
EUTILS=https://eutils.ncbi.nlm.nih.gov/entrez/eutils
EPMC=https://www.ebi.ac.uk/europepmc/webservices/rest

get() {  # get URL DEST [SLEEP_SECONDS]
  local url="$1" dest="$2" pause="${3:-0}"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; FAILED=$((FAILED + 1)) ;; esac
    sleep "$pause"
    return 0
  fi
  if [ -s "$dest" ]; then return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --retry 5 --retry-delay 10 --max-time 1800 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
  sleep "$pause"
}

# ---------------------------------------------------------------- GEO series matrices and platform annotations
get "$GEO/series/GSE33nnn/GSE33000/matrix/GSE33000_series_matrix.txt.gz" "$DL/geo/GSE33000_series_matrix.txt.gz"
get "$GEO/series/GSE44nnn/GSE44770/matrix/GSE44770_series_matrix.txt.gz" "$DL/geo/GSE44770_series_matrix.txt.gz"
get "$GEO/series/GSE76nnn/GSE76885/matrix/GSE76885_series_matrix.txt.gz" "$DL/geo/GSE76885_series_matrix.txt.gz"
get "$GEO/platforms/GPL4nnn/GPL4372/annot/GPL4372.annot.gz" "$DL/geo/GPL4372.annot.gz"
get "$GEO/platforms/GPL6nnn/GPL6480/annot/GPL6480.annot.gz" "$DL/geo/GPL6480.annot.gz"

# ---------------------------------------------------------------- GSE76885: sample record and raw scanner files
get "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2039774&targ=self&form=text&view=full" \
    "$DL/gse76885/GSM2039774_full.txt"
for f in GSM2039774_MH_Norm_11_LA_251485080193B.gpr.gz GSM2039776_MH_Norm_12_LA_251485080195A.gpr.gz \
         GSM2039778_MH_Norm_13_LA_251485080193D.gpr.gz GSM2039780_MH_Norm_14_LA_251485080194A.gpr.gz \
         GSM2039782_MH_Norm_15_LA_251485079805B.gpr.gz GSM2039784_MH_Norm_16_RA_251485079914B.gpr.gz \
         GSM2039816_SScMH_13_base_LA_251485080192A.gpr.gz GSM2039817_SScMH_13_base_LF_251485080191A.gpr.gz \
         GSM2039830_SScMH_18_base_LA_251485073090C.gpr.gz GSM2039831_SScMH_18_base_LF_251485073089C.gpr.gz \
         GSM2039861_SScMH_29_base_LA_251485080192C.gpr.gz GSM2039862_SScMH_29_base_LF_251485080191C.gpr.gz \
         GSM2039800_SScMH_01_base_LA.txt.gz; do
  gsm=${f%%_*}
  get "$GEO/samples/${gsm:0:7}nnn/$gsm/suppl/$f" "$DL/gse76885/raw/$f"
done

# ---------------------------------------------------------------- papers (full text or abstract)
# PMC full text from NCBI efetch; NCBI rate-limits shared hosts (HTTP 429), so requests are spaced and retried, and
# the same JATS XML is taken from Europe PMC if NCBI still refuses.
get_pmc() {  # get_pmc PMCID
  local sid="$1" dest="$DL/papers/$1.xml"
  if [ "$CHECK_ONLY" = "1" ]; then get "$EUTILS/efetch.fcgi?db=pmc&id=${sid#PMC}&rettype=xml" /dev/null 4; return 0; fi
  if [ -s "$dest" ]; then return 0; fi
  mkdir -p "$(dirname "$dest")"
  local att
  for att in 1 2 3 4 5 6; do
    echo "get  $EUTILS/efetch.fcgi?db=pmc&id=${sid#PMC} -> $dest (attempt $att)"
    if curl -fsSL --max-time 300 -o "$dest.part" "$EUTILS/efetch.fcgi?db=pmc&id=${sid#PMC}&rettype=xml" \
       && grep -q "<body" "$dest.part"; then
      mv "$dest.part" "$dest"; sleep 4; return 0
    fi
    sleep $((10 * att))
  done
  echo "NCBI refused $sid; using Europe PMC fullTextXML" >&2
  curl -fsSL --retry 5 --retry-delay 20 --max-time 300 -o "$dest.part" "$EPMC/$sid/fullTextXML"
  mv "$dest.part" "$dest"
}
while IFS=$'\t' read -r cat sid rest; do
  case "$sid" in
    PMC*) get_pmc "$sid" ;;
    ABS:*) get "$EPMC/search?query=EXT_ID:${sid#ABS:}%20AND%20SRC:MED&resultType=core&format=json" \
               "$DL/papers/${sid#ABS:}.json" 1 ;;
  esac
done < <(tail -n +2 "$A/propagation_curated.tsv")

# ---------------------------------------------------------------- Europe PMC search corpus for GSE44770
if [ "$CHECK_ONLY" = "1" ]; then
  get "$EPMC/search?query=%22GSE44770%22&format=json&pageSize=1000&resultType=lite" /dev/null
elif [ ! -s "$DL/epmc/GSE44770_search.json" ]; then
  mkdir -p "$DL/epmc"
  echo "get  Europe PMC search \"GSE44770\" -> $DL/epmc/GSE44770_search.json"
  curl -fsSL --retry 5 --retry-delay 10 --max-time 600 -o "$DL/epmc/GSE44770_search.json.part" \
    "$EPMC/search?query=%22GSE44770%22&format=json&pageSize=1000&resultType=lite"
  mv "$DL/epmc/GSE44770_search.json.part" "$DL/epmc/GSE44770_search.json"
fi

if [ "$CHECK_ONLY" = "1" ] && [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "fetch_data.sh: inputs in $DL"
