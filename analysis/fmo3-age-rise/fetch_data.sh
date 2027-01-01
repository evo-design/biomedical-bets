#!/usr/bin/env bash
# Download every public input used by analysis/fmo3-age-rise.
#
# Destination: DL = ${BB_DATA:-data}/fmo3-age-rise/dl. Run from the repository root. Files that already exist and
# are non-empty are skipped, so a second run downloads nothing. All inputs are open access (about 22 GB).
#
#   bash analysis/fmo3-age-rise/fetch_data.sh                # download what is missing
#   CHECK_ONLY=1 bash analysis/fmo3-age-rise/fetch_data.sh   # only check that every URL answers
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/fmo3-age-rise/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0
UA="Mozilla/5.0 (compatible; generic-research-client/1.0)"

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL -A "$UA" --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; FAILED=$((FAILED + 1)) ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL -A "$UA" --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

pdc() {  # pdc FILE_UUID DEST: the Proteomic Data Commons returns a short-lived signed URL for each public file
  local id="$1" dest="$2" url
  if [ "$CHECK_ONLY" = "0" ] && [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  url=$(curl -fsSL -A "$UA" --retry 3 "https://pdc.cancer.gov/pdcapi/file/signedURLFromUuid/$id" |
        python3 -c 'import json, sys; print(json.load(sys.stdin)["data"])')
  get "$url" "$dest"
}

GT=https://storage.googleapis.com/adult-gtex
# GTEx v8 gene TPM (RNA-SeQC v1.1.9) and the public sample and subject annotations (age in 10-year brackets).
get "$GT/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz" "$DL/gtex/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz"
get "$GT/annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt" "$DL/gtex/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt"
get "$GT/annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt" "$DL/gtex/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt"
# HGNC complete set (protein-coding gene list for the genome-wide ranking; the analysis used the release of December 22, 2026).
get "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt" "$DL/hgnc_complete_set.tsv"
# Laser-captured islets of 33 organ donors aged 1 to 81 years (Seiron et al. 2021, PLoS One), supplementary table S1
# (normalized expression with donor age). The journal site may refuse scripted downloads; save the file by hand if so.
get "https://journals.plos.org/plosone/article/file?type=supplementary&id=10.1371/journal.pone.0247888.s001" "$DL/plos/pone.0247888.s001.xlsx"
# Islet single-cell data of 48 donors (Bandesh et al. 2026), CZ CELLxGENE collection 58e85c2f-d52e-4c19-8393-b854b84d516e.
get "https://datasets.cellxgene.cziscience.com/464a2c70-ebab-48c2-818d-be44c0a9c29e.h5ad" "$DL/cxg/islet48_464a2c70-ebab-48c2-818d-be44c0a9c29e.h5ad"
# Human Breast Cell Atlas single-cell data, all cells (Kumar et al. 2023), CZ CELLxGENE dataset
# 842c6f5d-4a94-4eef-8510-8c792d1124bc in collection 4195ab4c-20bd-4cd3-8b3d-65601277e731 (current file version
# 296226b4-4916-44a3-97cc-60bdfb95f2e1; the analysis used the copy distributed with CELLxGENE schema 3.1.0, 714,331 cells).
get "https://datasets.cellxgene.cziscience.com/296226b4-4916-44a3-97cc-60bdfb95f2e1.h5ad" "$DL/cxg/hbca_842c6f5d-4a94-4eef-8510-8c792d1124bc.h5ad"
# CPTAC pan-cancer harmonized proteome (Baylor College of Medicine pipeline, GENCODE v34) and clinical table, from the
# Proteomic Data Commons pan-cancer page (https://pdc.cancer.gov/pdc/cptac-pancancer).
pdc 06d29d79-6b87-41ab-9e7c-6e3da1ba9ca9 "$DL/cptac/Proteome_BCM_GENCODE_v34_harmonized_v1.zip"
pdc 24898fea-3bad-4d5c-8161-4183cc47cd2e "$DL/cptac/Clinical_meta_data_v1.zip"
# Ding et al. 2025, Cell (doi 10.1016/j.cell.2025.06.047): Table S1 (samples and donor ages) and Table S2 (age-associated proteins).
get "https://ars.els-cdn.com/content/image/1-s2.0-S0092867425007494-mmc1.xlsx" "$DL/ding/ding2025_mmc1.xlsx"
get "https://ars.els-cdn.com/content/image/1-s2.0-S0092867425007494-mmc2.xlsx" "$DL/ding/ding2025_mmc2.xlsx"
# GEO series (NCBI). TGF-beta in lung fibroblasts: GSE273882, GSE130983, GSE136534, GSE97829, GSE178518, GSE129164.
# IL-13 in airway epithelium: GSE240741, GSE185200; nasal brushings: GSE152004 (GALA II), GSE267331 (SINUS-52).
# Skeletal muscle of living donors: GSE167186.
GEO=https://ftp.ncbi.nlm.nih.gov/geo/series
get "$GEO/GSE273nnn/GSE273882/suppl/GSE273882_RAW.tar" "$DL/geo/GSE273882_RAW.tar"
get "$GEO/GSE130nnn/GSE130983/suppl/GSE130983_Counts_Human_Stim.txt.gz" "$DL/geo/GSE130983_Counts_Human_Stim.txt.gz"
get "$GEO/GSE136nnn/GSE136534/suppl/GSE136534_TGFbeta_vs_pracinostat_RPKMs.txt.gz" "$DL/geo/GSE136534_TGFbeta_vs_pracinostat_RPKMs.txt.gz"
get "$GEO/GSE97nnn/GSE97829/suppl/GSE97829_tablecounts.txt.gz" "$DL/geo/GSE97829_tablecounts.txt.gz"
get "$GEO/GSE178nnn/GSE178518/suppl/GSE178518_raw_data.txt.gz" "$DL/geo/GSE178518_raw_data.txt.gz"
get "$GEO/GSE129nnn/GSE129164/matrix/GSE129164_series_matrix.txt.gz" "$DL/geo/GSE129164_series_matrix.txt.gz"
get "$GEO/GSE240nnn/GSE240741/suppl/GSE240741_RAW.tar" "$DL/geo/GSE240741_RAW.tar"
get "$GEO/GSE185nnn/GSE185200/suppl/GSE185200_counts.STAR.HUMAN.txt.gz" "$DL/geo/GSE185200_counts.STAR.HUMAN.txt.gz"
get "$GEO/GSE152nnn/GSE152004/suppl/GSE152004_695_raw_counts.txt.gz" "$DL/geo/GSE152004_695_raw_counts.txt.gz"
get "$GEO/GSE267nnn/GSE267331/matrix/GSE267331_series_matrix.txt.gz" "$DL/geo/GSE267331_series_matrix.txt.gz"
get "$GEO/GSE167nnn/GSE167186/suppl/GSE167186_counts.csv.gz" "$DL/geo/GSE167186_counts.csv.gz"
get "$GEO/GSE167nnn/GSE167186/matrix/GSE167186-GPL20301_series_matrix.txt.gz" "$DL/geo/GSE167186-GPL20301_series_matrix.txt.gz"
# GENCODE v44 basic annotation (transcript-to-gene map for the GSE273882 kallisto abundances).
get "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz" "$DL/gencode/gencode.v44.annotation.gtf.gz"
# Snaptron (recount3 alignments of GTEx v8, compilation gtexv2): sample table and the two FMO3 junctions at exon 6.
SN=https://snaptron.cs.jhu.edu/gtexv2
get "$SN/samples?all=1" "$DL/snaptron/gtexv2_samples.tsv"
get "$SN/snaptron?regions=chr1:171108222-171114006&exact=1" "$DL/snaptron/gtexv2_chr1_171108222_171114006.tsv"
get "$SN/snaptron?regions=chr1:171108222-171110797&exact=1" "$DL/snaptron/gtexv2_chr1_171108222_171110797.tsv"

if [ "$CHECK_ONLY" = "1" ]; then
  echo "$FAILED URL(s) failed"; [ "$FAILED" = "0" ]
fi
