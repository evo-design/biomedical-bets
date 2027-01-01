#!/usr/bin/env bash
# Download every public input used by analysis/mrc1-glycoprotein-hub (run from the repository root).
#
# Destination: DL = ${BB_DATA:-data}/mrc1-glycoprotein-hub/dl (see shared/paths.py). Files that already exist and are
# non-empty are kept, so a second run downloads nothing. All inputs are open access (no login, no data access
# agreement). The analysis used copies read on December 29, 2026.
#
#   bash analysis/mrc1-glycoprotein-hub/fetch_data.sh static   # GWAS Catalog release, UniProt, Ensembl, GTEx (~230 MB)
#   bash analysis/mrc1-glycoprotein-hub/fetch_data.sh rows     # summary-statistics windows listed in results/requests.tsv
#   CHECK_ONLY=1 bash analysis/mrc1-glycoprotein-hub/fetch_data.sh static   # only check that each source answers
#
# Sources
#  1. NHGRI-EBI GWAS Catalog release of December 8, 2026: the study table (accession, trait, publication, summary-
#     statistics folder) and every curated association (top hits). Used for the UK Biobank Pharma Proteomics Project
#     Olink studies reanalyzed by Loya et al. 2025 (PubMed 39789286; 2,923 proteins and 126 UK Biobank traits, n up to
#     47,745 for proteins) and the curated INTERVAL SomaScan rows of Sun et al. 2018 (PubMed 29875488).
#  2. GWAS Catalog harmonised summary statistics, read by remote tabix (fetch_rows.py): the MRC1 region (GRCh38
#     chr10:17,583,858-18,083,858) of the MRC1, BCAN, and CNTN2 studies, and rs56278466 in the CLEC4G file and in the
#     files of five UK Biobank blood measures from the same study (9 files; under a minute).
#  3. UniProtKB/Swiss-Prot human entries (release 2026_04): gene name, keywords, Gene Ontology, subcellular location,
#     signal peptide, and transmembrane annotation, from the UniProt REST stream.
#  4. Ensembl REST variation endpoint for rs56278466 with population allele frequencies (gnomAD, 1000 Genomes).
#  5. GTEx portal API (GTEx v10): the MRC1 eQTL in spleen at rs56278466 (chr10_17833858_T_G_b38).
#  6. Ensembl GRCh37 REST variation endpoint for rs56278466: its GRCh37 mappings (chromosome 10 and the fix patch
#     HG544_PATCH), cited on the page; not read by the analysis code.
# Needs curl, the tabix command (htslib; BB_TABIX to override), and Python (BB_PYTHON, default python3).
set -euo pipefail

S=mrc1-glycoprotein-hub
A=analysis/$S
DATA="${BB_DATA:-data}"
ROOT="$(pwd)"
DL="$DATA/$S/dl"
case "$DL" in /*) ;; *) DL="$ROOT/$DL" ;; esac
PY="${BB_PYTHON:-python3}"
TABIX="${BB_TABIX:-tabix}"
CHECK_ONLY="${CHECK_ONLY:-0}"
STAGE="${1:-static}"
REL=http://ftp.ebi.ac.uk/pub/databases/gwas/releases/2026/12/08
UNIPROT='https://rest.uniprot.org/uniprotkb/stream?compressed=true&format=tsv&query=%28organism_id%3A9606%29%20AND%20%28reviewed%3Atrue%29&fields=accession%2Cgene_primary%2Ckeyword%2Cgo_p%2Cgo_c%2Ccc_subcellular_location%2Cft_signal%2Cft_transmem'
ENSEMBL='https://rest.ensembl.org/variation/human/rs56278466?pops=1;content-type=application/json'
ENSEMBL37='https://grch37.rest.ensembl.org/variation/human/rs56278466?content-type=application/json'
GTEX='https://gtexportal.org/api/v2/association/dyneqtl?gencodeId=ENSG00000260314.3&variantId=chr10_17833858_T_G_b38&tissueSiteDetailId=Spleen&datasetId=gtex_v10'
mkdir -p "$DL/gwascat" "$DL/rows" "$DL/uniprot" "$DL/ensembl" "$DL/gtex"

check() {
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; exit 1 ;; esac
}

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  echo "get  $url -> $dest"
  curl -fsSL --retry 8 --retry-delay 15 --retry-all-errors --max-time 3600 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

case "$STAGE" in
  static)
    get "$REL/gwas-catalog-download-studies-v1.0.3.1.tsv" "$DL/gwascat/gwas-catalog-download-studies-v1.0.3.1.tsv"
    get "$REL/gwas-catalog-associations_ontology-annotated-full.zip" \
        "$DL/gwascat/gwas-catalog-associations_ontology-annotated-full.zip"
    get "$UNIPROT" "$DL/uniprot/uniprot_human_sp.tsv.gz"
    get "$ENSEMBL" "$DL/ensembl/rs56278466.json"
    get "$ENSEMBL37" "$DL/ensembl/rs56278466_grch37.json"
    get "$GTEX" "$DL/gtex/mrc1_spleen_rs56278466.json"
    ;;
  rows)
    [ -s "$A/results/requests.tsv" ] || { echo "run 01_sets.py first (results/requests.tsv missing)" >&2; exit 1; }
    if [ "$CHECK_ONLY" = "1" ]; then exit 0; fi
    (cd /tmp && "$PY" -I "$ROOT/$A/fetch_rows.py" "$ROOT/$A/results/requests.tsv" "$DL/rows" "$(command -v "$TABIX")" 4)
    ;;
  *) echo "usage: $0 [static|rows]" >&2; exit 2 ;;
esac
