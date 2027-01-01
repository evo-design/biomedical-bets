#!/usr/bin/env bash
# Download every public input used by analysis/gpr1-ccl28 (run from the repository root).
#
# Destination: DL = ${BB_DATA:-data}/gpr1-ccl28/dl (see shared/paths.py). Files that already exist and are non-empty
# are kept, so a second run downloads nothing. The analysis used copies downloaded on December 28 and 29, 2026. All
# inputs are open access; none needs a login or a data access agreement.
#
#   bash analysis/gpr1-ccl28/fetch_data.sh               # everything (about 8 MB)
#   CHECK_ONLY=1 bash analysis/gpr1-ccl28/fetch_data.sh  # only check that every source answers
#
# Needs curl and Python (BB_PYTHON, default python3) with pandas.
set -euo pipefail

A=analysis/gpr1-ccl28
DATA="${BB_DATA:-data}"
ROOT="$(pwd)"
DL="$DATA/gpr1-ccl28/dl"
case "$DL" in /*) ;; *) DL="$ROOT/$DL" ;; esac   # absolute, so the helpers below can run from /tmp
PY="${BB_PYTHON:-python3}"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0
mkdir -p "$DL"/{rows,tbi,gwascat,opentargets,gtex,ensembl}

check() {  # check URL: answer must be 200 or 206
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

api() {  # api DEST SUBCOMMAND ARGS... : run fetch_api.py unless DEST exists
  local dest="$1"; shift
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  (cd /tmp && "$PY" -I "$ROOT/$A/fetch_api.py" "$@" "$dest")
}

if [ "$CHECK_ONLY" = "1" ]; then
  check "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90468001-GCST90469000/GCST90468580/harmonised/GCST90468580.h.tsv.gz.tbi"
  check "https://www.ebi.ac.uk/gwas/rest/api/v2/studies/GCST90468580"
  check "https://api.platform.opentargets.org/api/v4/graphql?query=%7Bmeta%7BapiVersion%7Bx%7D%7D%7D"
  check "https://gtexportal.org/api/v2/"
  check "https://rest.ensembl.org/info/ping?content-type=application/json"
  if [ "$FAILED" -gt 0 ]; then echo "$FAILED sources failed" >&2; exit 1; fi
  exit 0
fi

# 1. GWAS Catalog REST API v2: every study of the UK Biobank Pharma Proteomics Project (UKB-PPP) Olink reanalysis by
#    Loya et al. 2025 (PubMed 39789286; 3,049 traits). Used to list the 40 Olink chemokine assays.
api "$DL/gwascat/studies_39789286.tsv" studies 39789286

# 2. GWAS Catalog harmonised summary statistics (GRCh38): the windows listed in regions.tsv, read by remote tabix.
#    UKB-PPP Olink (Loya et al. 2025, n 47,745): CCL28, ADAM23, and chemerin (RARRES2) across chr2:205.8-206.6 Mb;
#    all 40 chemokines at chr2:206.170-206.195 Mb and chr12:108.29-108.32 Mb; CCL28, chemerin, CKMT1A/B, RBP2, and
#    SELPLG across chr12:108.2-108.4 Mb (CMKLR1). Other cohorts, CCL28 at the GPR1 and CMKLR1 windows: AGES-Reykjavik
#    SomaScan (GCST90088125), Qatar Genome Programme SomaScan (GCST90161533), Ugandan Olink Explore (GCST90649843),
#    Knight ADRC African-ancestry SomaScan (GCST90612916), SCALLOP Olink Target-96 Inflammation (GCST90274769),
#    Estonian Biobank Olink Target-96 (GCST90277800), and cerebrospinal fluid SomaScan (GCST90425522, GCST90943138).
(cd /tmp && "$PY" -I "$ROOT/$A/fetch_regions.py" "$ROOT/$A/regions.tsv" "$DL")

# 3. GWAS Catalog study records (sample sizes and PubMed IDs) of the cohorts above, and the catalogued association of
#    rs7584901 with SomaScan CCL28 in the Fenland study (Pietzner et al. 2021; full summary statistics are not in the
#    catalog's harmonised set).
api "$DL/gwascat/study_records.json" study \
  GCST90468580,GCST90088125,GCST90161533,GCST90649843,GCST90612916,GCST90274769,GCST90277800,GCST90425522,GCST90943138,GCST90246916
api "$DL/gwascat/assoc_rs7584901.json" assoc rs7584901

# 4. Open Targets Platform GraphQL API: every fine-mapped credible set of UKB-PPP CCL28, with all member variants and
#    posterior inclusion probabilities (PIPs).
api "$DL/opentargets/ccl28_credsets.json" credsets UKB_PPP_EUR_CCL28_Q9NRJ3_OID20569_v1

# 5. GTEx Portal API v2: single-tissue eQTLs (GTEx v10) of rs3732083 (GPR1 I307V) and rs4673345.
api "$DL/gtex/rs3732083.json" gtex chr2_206176329_T_C_b38
api "$DL/gtex/rs4673345.json" gtex chr2_206189501_T_G_b38

# 6. Ensembl REST: LD between rs3732083 and the Fenland lead rs7584901, and between rs4673345 and rs76854079, the lead
#    of the second fine-mapped GPR1 signal (1000 Genomes phase 3 Europeans); VEP for the
#    GPR1 missense variants rs3732083 (I307V) and rs138365581 (S124G); protein-coding genes in the plotted window.
api "$DL/ensembl/ld_rs3732083_rs7584901.json" ld rs3732083 rs7584901
api "$DL/ensembl/ld_rs4673345_rs76854079.json" ld rs4673345 rs76854079
api "$DL/ensembl/vep_rs3732083.json" vep rs3732083
api "$DL/ensembl/vep_rs138365581.json" vep rs138365581
api "$DL/ensembl/genes_chr2_205800000_206600000.json" genes 2:205800000-206600000

echo "fetch_data.sh: done"
