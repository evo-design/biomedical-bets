#!/usr/bin/env bash
# Download the public documents used by analysis/berberine-adenoma-marker.
#
#   bash analysis/berberine-adenoma-marker/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/berberine-adenoma-marker/fetch_data.sh   # only check that each URL answers
#
# Destination: ${BB_DATA:-data}/berberine-adenoma-marker/raw/ (run from the repository root). Files that already exist
# and are non-empty are skipped. After downloading, the SHA-256 of the two PDFs that carry the figures is checked
# against the copies analyzed (accessed 24 December 2026); a mismatch stops the pipeline, because the digitization corrections
# in digitize_corrections.tsv refer to pixel positions in these exact images.
#
# Sources
#  - Wu et al. 2023, Advanced Science 10:e2202642 (PMC9811437): main article PDF, Supporting Information (s001),
#    "Supplemental Table 1" (s002), full-text XML and the file listing of the PMC Article Datasets open-access package
#    on AWS (PMC9811437.1).
#  - Chen et al. 2020 (parent trial) abstract and two citing reviews (PMC12109476, PMC13039528), from Europe PMC.
#  - Crossref metadata for the article DOI and its PubMed record (checked for corrections, comments or updates).
#  - ClinicalTrials.gov record NCT02226185 (API v2) and its uploaded protocol and statistical analysis plan.
set -euo pipefail
DATA="${BB_DATA:-data}"
RAW="$DATA/berberine-adenoma-marker/raw"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; FAILED=$((FAILED + 1)) ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --retry 3 --retry-delay 10 -A "generic-research-client/1.0" -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

PMC="https://pmc-oa-opendata.s3.amazonaws.com/PMC9811437.1"
get "$PMC/PMC9811437.1.pdf" "$RAW/PMC9811437.1.pdf"
get "$PMC/ADVS-10-2202642-s001.pdf" "$RAW/ADVS-10-2202642-s001.pdf"
get "$PMC/PMC9811437.1.xml" "$RAW/PMC9811437.1.xml"
get "$PMC/ADVS-10-2202642-s002.pdf" "$RAW/ADVS-10-2202642-s002.pdf"
get "https://pmc-oa-opendata.s3.amazonaws.com/?list-type=2&prefix=PMC9811437.1/" "$RAW/pmc_oa_listing_PMC9811437.1.xml"
get "https://api.crossref.org/works/10.1002/advs.202202642" "$RAW/crossref_10.1002_advs.202202642.json"
get "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=36382559&retmode=xml" "$RAW/pubmed_36382559.xml"
get "https://clinicaltrials.gov/api/v2/studies/NCT02226185" "$RAW/NCT02226185.json"
# Parent trial abstract (Chen et al. 2020, PMID 31926918) from Europe PMC
get "https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID:31926918%20AND%20SRC:MED&resultType=core&format=json" "$RAW/epmc_31926918.json"
# Two reviews that cite the adenoma finding (open-access full text, Europe PMC)
get "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12109476/fullTextXML" "$RAW/PMC12109476.xml"
get "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13039528/fullTextXML" "$RAW/PMC13039528.xml"
get "https://cdn.clinicaltrials.gov/large-docs/85/NCT02226185/Prot_SAP_001.pdf" "$RAW/NCT02226185_Prot_SAP_001.pdf"

if [ "$CHECK_ONLY" = "1" ]; then
  echo "$FAILED URL(s) failed"
  [ "$FAILED" -eq 0 ]
  exit $?
fi

# The figures are digitized from these exact files.
( cd "$RAW" && sha256sum -c - <<'EOF'
615e1bd5c441f33136b25217588f176f0b47853ee15a2db6c0f29e8124735051  PMC9811437.1.pdf
d7d5e794d5b2f16feecaf2867f7f6f489ba8b7e68e11d590706f049b36f8024d  ADVS-10-2202642-s001.pdf
EOF
)
