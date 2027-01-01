#!/usr/bin/env bash
# Download the public inputs of the tgfa-fepixnebart-joints analysis. Run from the repository root:
#   bash analysis/tgfa-fepixnebart-joints/fetch_data.sh
# Files already present are kept. CHECK_ONLY=1 only checks that each source answers. Set BB_PYTHON to choose the
# interpreter (needs pysam).
set -euo pipefail
A=analysis/tgfa-fepixnebart-joints
PY="${BB_PYTHON:-python3}"
OWN=$("$PY" -c "import sys; sys.path.insert(0, 'shared'); from paths import DATA; print(DATA / 'tgfa-fepixnebart-joints')")
CHECK_ONLY="${CHECK_ONLY:-0}"
mkdir -p "$OWN"/{ot,eqtlcat,finngen,ctgov,ensembl}

FAILED=0
check() { if curl -fsS -o /dev/null -r 0-100 --retry 3 --max-time 120 "$1"; then echo "ok $1"; else echo "FAILED $1" >&2; FAILED=1; fi; }

# --- Open Targets Platform GraphQL API: TGFA QTL x GWAS colocalizations (cached copy: data version 26.09) ---
if [ "$CHECK_ONLY" = "1" ]; then
  curl -fsS -o /dev/null --max-time 120 -H 'Content-Type: application/json' \
    -d '{"query":"{meta{dataVersion{year month}}}"}' https://api.platform.opentargets.org/api/v4/graphql && echo "ok Open Targets API"
elif [ ! -s "$OWN/ot/ot_tgfa_coloc.tsv" ]; then
  "$PY" "$A/fetch_ot_coloc.py" "$OWN/ot/ot_tgfa_coloc"
else
  echo "have $OWN/ot/ot_tgfa_coloc.tsv"
fi

# --- eQTL Catalogue release 8: dataset metadata and TGFA-region summary statistics (remote tabix) ---
META=https://raw.githubusercontent.com/eQTL-Catalogue/eQTL-Catalogue-resources/master/data_tables/dataset_metadata_r8.tsv
if [ "$CHECK_ONLY" = "1" ]; then
  check "$META"
  check https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000001/QTD000001/QTD000001.all.tsv.gz.tbi
else
  [ -s "$OWN/eqtlcat/dataset_metadata_r8.tsv" ] || curl -fsSL --retry 5 -o "$OWN/eqtlcat/dataset_metadata_r8.tsv" "$META"
  if [ ! -s "$OWN/eqtlcat/eqtlcat_TGFA.tsv.gz" ]; then
    "$PY" "$A/fetch_eqtlcat.py" "$OWN/eqtlcat/dataset_metadata_r8.tsv" "$A/eqtlcat_datasets.txt" \
      "$OWN/eqtlcat/eqtlcat_TGFA.tsv.gz"
  else
    echo "have $OWN/eqtlcat/eqtlcat_TGFA.tsv.gz"
  fi
fi

# --- FinnGen R12: hip, knee, and any arthrosis, TGFA region (remote tabix) ---
if [ "$CHECK_ONLY" = "1" ]; then
  check https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_M13_ARTHTROSIS_COX.gz.tbi
elif [ ! -s "$OWN/finngen/finngen_R12_M13_ARTHROSIS_TGFA.tsv.gz" ] || [ ! -s "$OWN/finngen/finngen_R12_M13_ARTHTROSIS_COX_TGFA.tsv.gz" ] \
     || [ ! -s "$OWN/finngen/finngen_R12_M13_ARTHROSIS_KNEE_TGFA.tsv.gz" ]; then
  "$PY" "$A/fetch_finngen.py" "$OWN/finngen"
else
  echo "have FinnGen R12 TGFA regions"
fi

# --- ClinicalTrials.gov API v2: the fepixnebart (LY3016859) trial records ---
for nct in NCT04456686 NCT05986292; do
  if [ "$CHECK_ONLY" = "1" ]; then
    check "https://clinicaltrials.gov/api/v2/studies/$nct"
  elif [ ! -s "$OWN/ctgov/$nct.json" ]; then
    curl -fsSL --retry 5 -o "$OWN/ctgov/$nct.json" "https://clinicaltrials.gov/api/v2/studies/$nct"
  else
    echo "have $OWN/ctgov/$nct.json"
  fi
done

# --- Ensembl REST: TGFA gene coordinates (GRCh38), for the gene track of Figure 2 ---
LOOKUP="https://rest.ensembl.org/lookup/id/ENSG00000163235?content-type=application/json"
if [ "$CHECK_ONLY" = "1" ]; then
  check "$LOOKUP"
elif [ ! -s "$OWN/ensembl/TGFA_lookup.json" ]; then
  curl -fsSL --retry 5 -o "$OWN/ensembl/TGFA_lookup.json" "$LOOKUP"
else
  echo "have $OWN/ensembl/TGFA_lookup.json"
fi

if [ "$FAILED" = "1" ]; then echo "some sources did not answer" >&2; exit 1; fi
