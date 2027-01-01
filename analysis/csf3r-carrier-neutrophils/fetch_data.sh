#!/usr/bin/env bash
# Download the public inputs of the csf3r-carrier-neutrophils analysis. Run from the repository root:
#   bash analysis/csf3r-carrier-neutrophils/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/csf3r-carrier-neutrophils/fetch_data.sh    # only check that every URL answers
# Files land under ${BB_DATA:-data}/csf3r-carrier-neutrophils/dl/. Existing files are kept, so a second run downloads
# nothing. All inputs are public summary statistics:
#   backman/  UK Biobank exome gene-burden results of Backman et al. 2021 (GWAS Catalog), seven blood-count traits
#   az/       AstraZeneca PheWAS portal (UK Biobank 500K WGS v2 public release): gene-level collapsing results,
#             protein-truncating (ptv) and synonymous (syn) models, continuous traits including Olink plasma proteins
#   pqtl/     AstraZeneca CGR pQTL browser network tables (Dhindsa et al. 2023 resource): variant- and gene-level
#             associations of each gene's coding variants with Olink plasma proteins
#   aou/      All of Us "All by All" gene PheWAS (burden direction and P value; betas are not released) and the
#             single-variant associations of CSF3R variants with neutrophil count (beta, SE, P)
#   vep/      Ensembl VEP annotation of the two commonest CSF3R stop-gain alleles
set -euo pipefail
DATA="${BB_DATA:-data}"
DL="$DATA/csf3r-carrier-neutrophils/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
mkdir -p "$DL"/{backman,az,pqtl,aou,vep}
UA="research-download/1.0"

get() {  # get <url> <destination>
  if [ "$CHECK_ONLY" = "1" ]; then
    code=$(curl -sL -A "$UA" -r 0-0 -o /dev/null -w '%{http_code}' --max-time 300 "$1" || true)
    case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; exit 1 ;; esac
    return
  fi
  if [ -s "$2" ]; then echo "have $2"; return; fi
  echo "fetch $1"
  curl -fsSL -A "$UA" --retry 5 --retry-delay 10 -o "$2.part" "$1"
  mv "$2.part" "$2"
}

# --- Backman et al. 2021 gene-burden summary statistics (GWAS Catalog; GRCh38) ---
#     GCST90082964 white cells, 65 red cells, 73 platelets, 77 lymphocytes, 78 monocytes, 79 neutrophils, 80 eosinophils
GC=http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90082001-GCST90083000
for id in GCST90082964 GCST90082965 GCST90082973 GCST90082977 GCST90082978 GCST90082979 GCST90082980; do
  get "$GC/$id/${id}_buildGRCh38.tsv.gz" "$DL/backman/${id}_buildGRCh38.tsv.gz"
done

# --- AstraZeneca PheWAS portal API, UK Biobank 500K WGS (v2) public release. The API returns associations with
#     P < 0.1 only. Collapsing-model identifiers: ptv and syn. ---
AZ=https://azphewas.com/api/glr/v1/6319c068-fd59-46d8-85ee-82d82482eb14/gene
for g in CSF3R CSF1R EPOR MPL FLT3; do
  for m in ptv:70dd6e49-eed6-41b2-8911-4f85c8bfeaf9 syn:1eb77050-d98c-4cdf-a1a7-9dd7b6cf53f8; do
    get "$AZ/$g/associations/continuous?collapsing_model_ids=${m##*:}" "$DL/az/az_${g}_${m%%:*}.json"
    [ "$CHECK_ONLY" = "1" ] || sleep 1
  done
done

# --- AstraZeneca CGR pQTL browser network tables ---
PQ=https://astrazeneca-cgr-publications.github.io/pqtl-browser/network_data_txt
for g in CSF3R CSF1R EPOR FLT3; do
  get "$PQ/$g.txt" "$DL/pqtl/$g.txt"
done

# --- All of Us All by All gene PheWAS (about 21 MB per gene) ---
AOU=https://allbyall.researchallofus.org/api/genes/phewas
for g in CSF3R CSF1R MPL; do
  get "$AOU/$g?gene_contract=burden_direction_v1" "$DL/aou/aou_${g}.json"
done
# single-variant associations of CSF3R (ENSG00000119535) variants with neutrophil count (concept 3013650), exome
# callset, all ancestries
get "https://allbyall.researchallofus.org/api/variants/associations/gene/ENSG00000119535?ancestry_group=meta&analysis_id=3013650&sequencing_type=exome" \
    "$DL/aou/aou_CSF3R_variants_neutrophils.json"

# --- Ensembl VEP (GRCh38) for CSF3R chr1:36468158 C>T and chr1:36475398 G>A ---
for v in 36468158:T 36475398:A; do
  get "https://rest.ensembl.org/vep/human/region/1:${v%%:*}-${v%%:*}:1/${v##*:}?canonical=1&hgvs=1&content-type=application/json" \
      "$DL/vep/vep_1_${v%%:*}.json"
done
