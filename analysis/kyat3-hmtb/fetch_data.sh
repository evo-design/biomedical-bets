#!/usr/bin/env bash
# Download every public input used by analysis/kyat3-hmtb (run from the repository root).
#
# Destination: DL = ${BB_DATA:-data}/kyat3-hmtb/dl (see shared/paths.py). Existing files are kept, so a second run
# only fills in what is missing. All sources are open access; none needs a login or a data access agreement.
#
#   1. GWAS Catalog REST API v2 (https://www.ebi.ac.uk/gwas/rest/api/v2/studies): study records of Chen et al. 2023
#      (CLSA plasma metabolome, PubMed 36635386) and of the cohort studies in cohort_lookups.tsv (DL/catalog/).
#   2. GWAS Catalog harmonized summary statistics (https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/),
#      read by remote tabix (indexes kept in DL/tbi/, records in DL/rows/): the KYAT3 locus window
#      (chr1:88,850,000-89,050,000, GRCh38) for HMTB in CLSA, GCKD and Knight ADRC CSF, CLSA imidazole lactate and
#      KYAT3 protein (Sun et al. 2018); the span of the haplotype markers (chr1:88,946,689-88,961,888) for the other
#      cohort studies; and rs2765527 (chr1:88,960,577) for every CLSA metabolite study of European ancestry with full
#      summary statistics (about 1,100 studies). The Sun et al. 2018 file has no index on the server, so it is
#      downloaded whole once (305 MB, DL/full/) and the window is read from it. Set BB_TBI_CACHE to directories that already hold indexes of the
#      same files to link them instead of downloading them again.
#   3. eQTLGen phase I cis-eQTLs, FDR < 0.05 (Vosa et al. 2021), 323 MB:
#      https://download.gcc.rug.nl/downloads/eqtlgen/cis-eqtl/2019-12-11-cis-eQTLsFDR0.05-ProbeLevel-CohortInfoRemoved-BonferroniAdded.txt.gz
#      (DL/eqtlgen/). Set EQTLGEN_MIRROR to a directory holding the same file to link it instead.
#   4. GTEx v8 single-tissue eQTLs of rs2765527 (GTEx API v2) and Ensembl REST (1000 Genomes phase 3 EUR linkage,
#      VEP, genes in the locus window) (DL/api/).
#
#   bash analysis/kyat3-hmtb/fetch_data.sh                  # network-bound; about 1.7 GB of tabix indexes
#   CHECK_ONLY=1 bash analysis/kyat3-hmtb/fetch_data.sh     # only check that each service answers
set -euo pipefail
A=analysis/kyat3-hmtb
PY="${BB_PYTHON:-python3}"
DL="${BB_DATA:-data}/kyat3-hmtb/dl"
EQ=2019-12-11-cis-eQTLsFDR0.05-ProbeLevel-CohortInfoRemoved-BonferroniAdded.txt.gz
EQURL=https://download.gcc.rug.nl/downloads/eqtlgen/cis-eqtl/$EQ

if [ "${CHECK_ONLY:-0}" = "1" ]; then
  for u in "https://www.ebi.ac.uk/gwas/rest/api/v2/studies/GCST90200258" \
           "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90200001-GCST90201000/GCST90200258/harmonised/GCST90200258.h.tsv.gz.tbi" \
           "$EQURL" \
           "https://gtexportal.org/api/v2/dataset/tissueSiteDetail" \
           "https://rest.ensembl.org/info/ping?content-type=application/json"; do
    code=$(curl -sL -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$u" || true)
    echo "$code  $u"
  done
  exit 0
fi

mkdir -p "$DL/eqtlgen"
if [ ! -s "$DL/eqtlgen/$EQ" ]; then
  if [ -n "${EQTLGEN_MIRROR:-}" ] && [ -s "$EQTLGEN_MIRROR/$EQ" ]; then
    ln -s "$(readlink -f "$EQTLGEN_MIRROR/$EQ")" "$DL/eqtlgen/$EQ"; echo "link $DL/eqtlgen/$EQ"
  else
    curl -fsSL --retry 5 --retry-delay 20 -o "$DL/eqtlgen/$EQ.part" "$EQURL"
    mv "$DL/eqtlgen/$EQ.part" "$DL/eqtlgen/$EQ"
  fi
fi
gzip -t "$DL/eqtlgen/$EQ"

$PY $A/00_fetch_catalog.py
$PY $A/01_fetch_rows.py "$DL/catalog/requests.tsv" 4
$PY $A/02_fetch_apis.py
