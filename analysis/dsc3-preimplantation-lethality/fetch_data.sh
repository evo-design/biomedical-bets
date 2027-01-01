#!/usr/bin/env bash
# Download every public input used by analysis/dsc3-preimplantation-lethality.
#
# Destinations follow shared/paths.py: DL = ${BB_DATA:-data}/dsc3-preimplantation-lethality/dl
# Run from the repository root. Files that already exist and are non-empty are kept. All inputs are public (no login
# or data access agreement).
#
#   bash analysis/dsc3-preimplantation-lethality/fetch_data.sh               # download what is missing (about 80 MB)
#   CHECK_ONLY=1 bash analysis/dsc3-preimplantation-lethality/fetch_data.sh  # only check that the sources answer
#
# Requires curl and Python 3 (for the API pulls in 00_fetch_api.py).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/dsc3-preimplantation-lethality/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
PY="${BB_PYTHON:-python3}"
A=analysis/dsc3-preimplantation-lethality
FAILED=0

check() {  # check URL: 1-byte range request
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# ---------------------------------------------------------------- MGI reports (weekly public downloads): alleles with
# their attributes, genotype-to-phenotype annotations, and the Mammalian Phenotype vocabulary.
MGI=https://www.informatics.jax.org/downloads/reports
get "$MGI/MGI_PhenotypicAllele.rpt" "$DL/mgi/MGI_PhenotypicAllele.rpt"
get "$MGI/MGI_GenePheno.rpt" "$DL/mgi/MGI_GenePheno.rpt"
get "$MGI/VOC_MammalianPhenotype.rpt" "$DL/mgi/VOC_MammalianPhenotype.rpt"

# ---------------------------------------------------------------- web APIs: IMPC Solr, gnomAD v4.1, UniProt
if [ "$CHECK_ONLY" = "1" ]; then
  check "https://www.ebi.ac.uk/mi/impc/solr/experiment/select?q=gene_symbol:Dsc3&rows=0&wt=json"
  check "https://gnomad.broadinstitute.org/"
  check "https://rest.uniprot.org/uniprotkb/Q14574.json"
else
  $PY -I $A/00_fetch_api.py "$DL"
fi

if [ "$CHECK_ONLY" = "1" ] && [ "$FAILED" -gt 0 ]; then echo "$FAILED source(s) failed" >&2; exit 1; fi
echo "fetch_data.sh done"
