#!/usr/bin/env bash
# Download the public inputs of the stress-gate-margin analysis. Run from the repository root:
#   bash analysis/stress-gate-margin/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/stress-gate-margin/fetch_data.sh    # only check that every URL answers
# Files land under ${BB_DATA:-data}/stress-gate-margin/. Existing files of the expected size are kept, so a second run
# downloads nothing. All inputs are open access.
#
# recount3 (Wilks et al. 2021) gene sums (GENCODE v26 "G026") and sample metadata for 22 TCGA carcinoma projects,
# all 32 GTEx v8 tissue projects and 76 public Sequence Read Archive studies (normal_panel_studies.tsv): 130 gene-sum
# files and 260 metadata files, 3.6 GB in total, listed with their sizes in recount3_files.tsv.
# RECOUNT3_CACHE (optional) names a local mirror laid out as <cache>/recount3_<tcga|gtex|sra_normals>/raw/<path below
# data_sources/<source>/>; files of the expected size found there are linked instead of downloaded.
set -euo pipefail
DATA="${BB_DATA:-data}"
OWN="$DATA/stress-gate-margin"
A=analysis/stress-gate-margin
CHECK_ONLY="${CHECK_ONLY:-0}"
RECOUNT3_CACHE="${RECOUNT3_CACHE:-}"
R3=https://recount-opendata.s3.amazonaws.com
mkdir -p "$OWN/recount3" "$OWN/msigdb" "$OWN/cptac"

fsize() { stat -L -c %s "$1" 2>/dev/null || echo -1; }

get() {  # get <url> <destination> [expected size] [local copy]
  local url="$1" dest="$2" size="${3:-}" local_copy="${4:-}"
  if [ "$CHECK_ONLY" = "1" ]; then
    code=$(curl -sL --retry 3 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; exit 1 ;; esac
    return
  fi
  if [ -s "$dest" ] && { [ -z "$size" ] || [ "$(fsize "$dest")" = "$size" ]; }; then return; fi
  mkdir -p "$(dirname "$dest")"
  if [ -n "$local_copy" ] && [ -s "$local_copy" ] && { [ -z "$size" ] || [ "$(fsize "$local_copy")" = "$size" ]; }; then
    rm -f "$dest"; ln -s "$(readlink -f "$local_copy")" "$dest"; return
  fi
  echo "fetch $url"
  curl -fL --retry 5 --retry-delay 10 -o "$dest.part" "$url"
  if [ -n "$size" ] && [ "$(fsize "$dest.part")" != "$size" ]; then echo "size mismatch for $url" >&2; exit 1; fi
  mv "$dest.part" "$dest"
}

# recount3 gene-level annotation (GENCODE v26; column 6 of gene rows is the union-exon length in bp)
get "$R3/recount3/release/human/annotations/gene_sums/human.gene_sums.G026.gtf.gz" "$OWN/recount3/human.gene_sums.G026.gtf.gz" "" \
    "${RECOUNT3_CACHE:+$RECOUNT3_CACHE/recount3_tcga/raw/annotations/human.gene_sums.G026.gtf.gz}"

# recount3 gene sums and metadata: keys look like recount3/release/human/data_sources/<source>/<kind>/<xx>/<project>/<file>
n=0
while IFS=$'\t' read -r key size; do
  [ "$key" = "key" ] && continue
  src=$(echo "$key" | cut -d/ -f5)
  sub=${key#recount3/release/human/data_sources/$src/}
  case "$src" in tcga) c=recount3_tcga ;; gtex) c=recount3_gtex ;; sra) c=recount3_sra_normals ;; *) echo "bad key $key" >&2; exit 1 ;; esac
  get "$R3/$key" "$OWN/recount3/$src/$sub" "$size" "${RECOUNT3_CACHE:+$RECOUNT3_CACHE/$c/raw/$sub}"
  n=$((n + 1))
  if [ "$CHECK_ONLY" = "1" ] && [ "$n" -ge 3 ]; then break; fi   # spot-check a few recount3 URLs
done < "$A/recount3_files.tsv"

# MSigDB gene sets (JSON) used as alternative ATF4 / unfolded-protein-response target lists. This endpoint serves the
# current release; the copies used for the page (December 25, 2026) match release 2026.2.Hs (see README).
for gs in HALLMARK_UNFOLDED_PROTEIN_RESPONSE REACTOME_ATF4_ACTIVATES_GENES_IN_RESPONSE_TO_ENDOPLASMIC_RETICULUM_STRESS \
          REACTOME_PERK_REGULATES_GENE_EXPRESSION IGARASHI_ATF4_TARGETS_DN; do
  get "https://www.gsea-msigdb.org/gsea/msigdb/human/download_geneset.jsp?geneSetName=${gs}&fileType=json" "$OWN/msigdb/${gs}.json"
done

# CPTAC tumour and normal-adjacent proteome and phosphosite tables from LinkedOmics (Vasaikar et al. 2018)
LO=https://linkedomics.org/data_download
while read -r f; do
  [ -z "$f" ] && continue
  get "$LO/$f" "$OWN/cptac/$f" "" "${CPTAC_CACHE:+$CPTAC_CACHE/$f}"
done <<'LIST'
CPTAC-LUAD/HS_CPTAC_LUAD_proteome_ratio_NArm_TUMOR.cct
CPTAC-LUAD/HS_CPTAC_LUAD_proteome_ratio_NArm_NORMAL.cct
CPTAC-LUAD/HS_CPTAC_LUAD_phosphoproteome_ratio_norm_NArm_TUMOR.cct
CPTAC-LUAD/HS_CPTAC_LUAD_phosphoproteome_ratio_norm_NArm_NORMAL.cct
CPTAC-LSCC/HS_CPTAC_LSCC_2020_proteome_ratio_NArm_TUMOR.cct
CPTAC-LSCC/HS_CPTAC_LSCC_2020_proteome_ratio_NArm_NORMAL.cct
CPTAC-LSCC/HS_CPTAC_LSCC_2020_phospho_ratio_norm_NArm_TUMOR.cct
CPTAC-LSCC/HS_CPTAC_LSCC_2020_phospho_ratio_norm_NArm_NORMAL.cct
CPTAC-UCEC/HS_CPTAC_UCEC_Proteomics_TMT_gene_level_Tumor.cct
CPTAC-UCEC/HS_CPTAC_UCEC_Proteomics_TMT_gene_level_Normal.cct
CPTAC-UCEC/HS_CPTAC_UCEC_Phosphoproteomics_site_level_log2_Tumor.cct
CPTAC-UCEC/HS_CPTAC_UCEC_Phosphoproteomics_site_level_log2_Normal.cct
CPTAC-OV/HS_CPTAC_OV_proteome_gene_tumor.cct
CPTAC-OV/HS_CPTAC_OV_proteome_gene_normal.cct
CPTAC-OV/HS_CPTAC_OV_phosphoproteome_site_tumor.cct
CPTAC-OV/HS_CPTAC_OV_phosphoproteome_site_normal.cct
CPTAC-COAD/Human__CPTAC_COAD__PNNL__Proteome__TMT__03_01_2017__BCM__Gene__PNNL_Tumor_TMT_UnsharedLogRatio.cct
CPTAC-COAD/Human__CPTAC_COAD__PNNL__Proteome__TMT__03_01_2017__BCM__Gene__PNNL_Normal_TMT_UnsharedLogRatio.cct
CPTAC-COAD/Human__CPTAC_COAD__PNNL__Phosphoproteome__TMT__03_01_2017__BCM__Site__Tumor_PNNL_TMT_LogRatio.cct.gz
CPTAC-COAD/Human__CPTAC_COAD__PNNL__Phosphoproteome__TMT__03_01_2017__BCM__Site__Normal_PNNL_TMT_LogRatio.cct.gz
CPTAC-PDAC/proteomics_gene_level_MD_abundance_tumor.cct
CPTAC-PDAC/proteomics_gene_level_MD_abundance_normal.cct
CPTAC-PDAC/phosphoproteomics_site_level_MD_abundance_tumor.cct
CPTAC-PDAC/phosphoproteomics_site_level_MD_abundance_normal.cct
LIST

echo "done"
