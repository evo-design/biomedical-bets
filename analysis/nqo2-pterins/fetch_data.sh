#!/usr/bin/env bash
# Download every public input used by analysis/nqo2-pterins.
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/nqo2-pterins/dl
# Run from the repository root. Files that already exist and are non-empty are skipped. All inputs are open access.
# About 210 MB is kept, almost all of it the two GWAS Catalog release files.
#
#   bash analysis/nqo2-pterins/fetch_data.sh               # download what is missing
#   CHECK_ONLY=1 bash analysis/nqo2-pterins/fetch_data.sh  # only check that the sources answer
#
# Optional local copies:
#   GWASCAT_CACHE  directory holding the GWAS Catalog release files of December 8, 2026 named below (linked)
#   ROWS_CACHE     colon-separated directories of earlier extractions of the NQO2 window (see 00_fetch_rows.py)
#
# Records that can change (GTEx API, Ensembl REST) were requested on December 29, 2026.
# Needs curl, tabix (htslib with remote-file support; BB_TABIX to override), and Python 3 (BB_PYTHON).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/nqo2-pterins/dl"
A=analysis/nqo2-pterins
CHECK_ONLY="${CHECK_ONLY:-0}"
PY="${BB_PYTHON:-python3}"
PYBIN="$(dirname "$(command -v "$PY")")"
export BB_TABIX="${BB_TABIX:-$( [ -x "$PYBIN/tabix" ] && echo "$PYBIN/tabix" || command -v tabix )}"
FAILED=0
mkdir -p "$DL"/{gwascat,rows,gtex,ensembl}

check() {
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

get() {  # get URL DEST [LOCAL_COPY]
  local url="$1" dest="$2" local_copy="${3:-}"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  [ -s "$dest" ] && return 0
  if [ -n "$local_copy" ] && [ -s "$local_copy" ]; then ln -s "$(readlink -f "$local_copy")" "$dest"; return 0; fi
  echo "get  $url -> $dest"
  curl -fsSL --retry 10 --retry-delay 15 --retry-all-errors -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# ---------------------------------------------------------------- GWAS Catalog release of December 8, 2026
# Study table (sample sizes) and association table (published lead rows for plasma pterin and serum NQO2).
GC=http://ftp.ebi.ac.uk/pub/databases/gwas/releases/2026/12/08
for f in gwas-catalog-download-studies-v1.0.3.1.tsv gwas-catalog-associations_ontology-annotated-full.zip; do
  get "$GC/$f" "$DL/gwascat/$f" "${GWASCAT_CACHE:-/nonexistent}/$f"
done

# ---------------------------------------------------------------- harmonized summary statistics, NQO2 window
# Seven GCKD urine pterins (Schlosser et al. 2023), CSF NQO2 protein (Western et al. 2024), and CSF isoxanthopterin
# and 7,8-dihydrobiopterin (Reus et al. 2025); accessions in inputs/studies.tsv.
if [ "$CHECK_ONLY" = "1" ]; then
  check "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90427001-GCST90428000/GCST90427898/harmonised/GCST90427898.h.tsv.gz"
else
  "$PY" -I "$A/00_fetch_rows.py" "$DL"
fi

# ---------------------------------------------------------------- GTEx v8 single-tissue eQTLs of NQO2
get "https://gtexportal.org/api/v2/association/singleTissueEqtl?gencodeId=ENSG00000124588.19&datasetId=gtex_v8&itemsPerPage=100000" \
    "$DL/gtex/nqo2_singleTissueEqtl_v8.json"

# ---------------------------------------------------------------- Ensembl: LD (1000 Genomes EUR) and VEP
E=https://rest.ensembl.org
get "$E/ld/human/pairwise/rs1143684/rs12200513?population_name=1000GENOMES:phase_3:EUR;content-type=application/json" \
    "$DL/ensembl/ld_rs1143684_rs12200513.json"
get "$E/ld/human/pairwise/rs1143684/rs3823096?population_name=1000GENOMES:phase_3:EUR;content-type=application/json" \
    "$DL/ensembl/ld_rs1143684_rs3823096.json"
for o in rs12200513 rs1143684; do
  get "$E/ld/human/pairwise/rs6913474/$o?population_name=1000GENOMES:phase_3:EUR;content-type=application/json" \
      "$DL/ensembl/ld_rs6913474_$o.json"
  # allele frequencies by population, which with D' fix the phase of the two NQO2 alleles
  get "$E/variation/human/$o?pops=1;content-type=application/json" "$DL/ensembl/variation_$o.json"
done
dest="$DL/ensembl/vep_nqo2_variants.json"
if [ "$CHECK_ONLY" = "1" ]; then check "$E/info/ping?content-type=application/json"
elif [ ! -s "$dest" ]; then
  curl -fsSL --retry 5 --retry-delay 10 -H 'Content-Type: application/json' -H 'Accept: application/json' -X POST \
    -d '{"ids":["rs1143684","rs12200513","rs3823096","rs2756078"]}' -o "$dest.part" "$E/vep/human/id?canonical=1"
  mv "$dest.part" "$dest"
fi

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "fetch_data.sh: done"
