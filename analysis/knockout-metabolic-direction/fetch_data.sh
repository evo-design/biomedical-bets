#!/usr/bin/env bash
# Download the public inputs of the knockout-metabolic-direction analysis. Run from the repository root:
#   bash analysis/knockout-metabolic-direction/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/knockout-metabolic-direction/fetch_data.sh    # only check that every URL answers
# Files land under ${BB_DATA:-data}/knockout-metabolic-direction/dl/. Existing files are kept, so a second run
# downloads nothing.
#   mgi/      MGI reports (genotype-phenotype annotations, allele attributes, Mammalian Phenotype ontology,
#             mouse-human homology) and the HGNC complete set. MGI updates these reports weekly; the page uses the
#             releases of December 21-24, 2026 (MP ontology release 2026-12-17), so a fresh download may shift counts
#             slightly.
#   backman/  UK Biobank exome gene-burden results of Backman et al. 2021 (GWAS Catalog), 22 traits
set -euo pipefail
DATA="${BB_DATA:-data}"
DL="$DATA/knockout-metabolic-direction/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
mkdir -p "$DL"/{mgi,backman}
UA="research-download/1.0"

get() {  # get <url> <destination> [gz]   (gz: compress the download)
  if [ "$CHECK_ONLY" = "1" ]; then
    code=$(curl -sL -A "$UA" -r 0-0 -o /dev/null -w '%{http_code}' --max-time 300 "$1" || true)
    case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; exit 1 ;; esac
    return
  fi
  if [ -s "$2" ]; then echo "have $2"; return; fi
  echo "fetch $1"
  curl -fsSL -A "$UA" --retry 5 --retry-delay 10 -o "$2.part" "$1"
  if [ "${3:-}" = "gz" ]; then gzip -c "$2.part" > "$2.gz.part" && rm "$2.part" && mv "$2.gz.part" "$2"; else mv "$2.part" "$2"; fi
}

MGI=https://www.informatics.jax.org/downloads/reports
get "$MGI/MGI_GenePheno.rpt" "$DL/mgi/MGI_GenePheno.rpt.gz" gz
get "$MGI/MGI_PhenotypicAllele.rpt" "$DL/mgi/MGI_PhenotypicAllele.rpt"
get "$MGI/MPheno_OBO.ontology" "$DL/mgi/MPheno_OBO.ontology"
get "$MGI/HOM_MouseHumanSequence.rpt" "$DL/mgi/HOM_MouseHumanSequence.rpt.gz" gz
get "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt" "$DL/mgi/hgnc_complete_set.txt.gz" gz

# --- Backman et al. 2021 gene-burden summary statistics (GWAS Catalog; GRCh38). Accession -> UK Biobank field in
#     common.py (BACKMAN). ---
for acc in GCST90082670 GCST90082889 GCST90082671 GCST90083015 GCST90083016 GCST90083000 GCST90083010 GCST90083019 \
           GCST90083017 GCST90083030 GCST90082966 GCST90082973 GCST90082964 GCST90082968 GCST90082979 GCST90082977 \
           GCST90082978 GCST90082980 GCST90082965 GCST90082967 GCST90082975 GCST90082969; do
  n=${acc#GCST}; lo=$(( (10#$n - 1) / 1000 * 1000 + 1 )); hi=$(( lo + 999 ))
  dir=$(printf "GCST%08d-GCST%08d" "$lo" "$hi")
  get "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/$dir/$acc/${acc}_buildGRCh38.tsv.gz" \
      "$DL/backman/${acc}_buildGRCh38.tsv.gz"
done
