#!/usr/bin/env bash
# Fetch the public inputs of analysis/fly-mouse-aging-agreement into ${BB_DATA:-data}/fly-mouse-aging-agreement/.
# Run from the repository root. Files and tables that already exist are kept; nothing is downloaded for them.
#
# 1. GEO GSE129788 (Ximerakis et al. 2019, mouse brain, 8 young and 8 old mice): RAW tar and cell metadata.
#    GEO GSE218661 (Aging Fly Cell Atlas): head h5ad (0.56 GB compressed) and series matrix (batch labels).
#    GEO GSE107451 (Davie et al. 2018): 57k whole-brain 10x MEX tar and cell metadata.
# 2. CZ CELLxGENE Discover (CC BY 4.0) single-nucleus datasets, reduced to per-donor x cell-class pseudobulk tables
#    by 00_pb_h5ad.py; each h5ad is downloaded only when its table is missing, then deleted. Versions:
#      discovery cohorts (pb_disc/)
#        37a17b78-4864-4a42-b67b-31c00962795a  83bb53d2-7eb5-44e1-997e-4875050e104a  PsychAD MSSM cohort   36.1 GB
#        5c97eeeb-7e52-44b3-b010-b832b1f5424c  524a8acc-37e5-44fe-aae9-e9a50e07ed24  PsychAD HBCC cohort   14.2 GB
#        6f7fd0f1-a2ed-4ff1-80d3-33dde731cbc3  63e83c64-ac87-49db-b19a-87d0e8c181ec  SEA-AD DLPFC          53.3 GB
#        d3cb449b-c2b1-4b50-a7f1-21203535fe61  88ad4023-93b2-4b70-a8a5-b0cf6c438cac  Parkinson's atlas     30.5 GB
#      held-out datasets (pb_heldout/)
#        c05e6940-729c-47bd-a2a6-6ce3730c4919  1d32eed4-1ce5-436a-98fc-038ea140f839  white matter
#        c893ddc3-f25b-45e2-8c9e-155918b4261c  53bca080-a77c-4727-8f61-4e7245e22fa1  dorsal striatum
#        a2c833f7-b7f1-4f4d-ad31-cae478b601b7  480e89e7-84ad-4fa8-adc3-f7c562a77a78  HYPOMAP hypothalamus
#        1a38e762-2465-418f-b81c-6a4bce261c34  50671879-9cc9-4a91-944a-6dbcf1c67173  cortex, development to 54 y
#        cff99df2-4904-44f7-9173-ff837f95606e  1d4a1a49-0e65-448b-8942-23a7e756509e  cortex, AD resilience study
#        74014ef8-d2d0-4cbc-8ba2-037f30753ffd  f5d29727-b197-4ff6-8012-692d3121d865  hippocampus
#        98e5ea9f-16d6-47ec-a529-686e76515e39  8f21b184-c8e5-417d-8ce1-b0f14b8ec635  Tabula Muris Senis, Smart-seq2
#    Every human version above is the one its table was built from (each file had exactly the byte size of that
#    version); CELLxGENE now also serves later versions of these datasets, for example dad4819b (SEA-AD DLPFC),
#    84b28c94 (white matter), and 9d36ce17 (cortex). The SEA-AD DLPFC table (version 63e83c64, published 2023-08-22,
#    53,349,422,729 bytes) and the cortex 20-54 y table (version 50671879, published 2023-11-18, 5,999,143,607 bytes)
#    were rebuilt with 00_pb_h5ad.py from these files as downloaded from CELLxGENE on 2026-12-28, and the rebuilt
#    tables are the ones in use: the cortex table and the SEA-AD counts and gene list are byte for byte the earlier
#    tables, and the SEA-AD metadata differs only by the added `stage` column. The 2023-12-13 versions of these two
#    datasets (788e2ad7, 37.8 GB; e9e38c8d, 6.0 GB) are different files and were not used. The white-matter table is
#    reproduced byte for byte from versions 1d32eed4 (2023-08-22) and 80a4eb91 (2023-12-13), and the Tabula Muris Senis
#    table from the listed version 8f21b184 (2023-12-13) and from 3195f2f5 (2024-06-12). The newest versions
#    (schema 7) keep the same donors, cells, and counts but change the gene annotation (white matter 32,902 instead of
#    33,784 genes; Tabula Muris Senis 21,025 instead of 21,069), so they would shift the gene-level results slightly.
#    Set CXG_LOCAL to a folder of <dataset_id>.h5ad files to reuse local copies instead of downloading.
#    The PsychAD and Parkinson's tables were written by an earlier copy of 00_pb_h5ad.py with the same cell selection
#    and summing, which did not write the `stage` column (no step uses it); they have not been rebuilt with
#    00_pb_h5ad.py itself (downloads of 36.1, 14.2, and 30.5 GB).
# 3. Allen Brain Cell Atlas, Zeng-Aging-Mouse-10Xv3 release 20241130 (raw counts h5ad, 13.8 GB, and metadata),
#    reduced by 00_pb_allen.py to per-donor mature-oligodendrocyte pseudobulk; the h5ad is deleted afterward.
# 4. References: HGNC complete set (cached copy of 2026-12-18), Ensembl 116 human-mouse orthologs (BioMart), the
#    CELLxGENE Census 2025-11-08 mouse gene table (Ensembl id to symbol), Ensembl Compara 116 human homologies
#    (fly rows only), and the FlyBase FB2026_04 symbol and synonym table.
# Rebuilding a missing pseudobulk table streams the whole matrix (5 to 10 minutes and up to 8 GB per file), so run
# this script on a compute node in that case.
set -euo pipefail
DATA="${BB_DATA:-data}"
D="$DATA/fly-mouse-aging-agreement"
PY="${BB_PYTHON:-python3}"
A=analysis/fly-mouse-aging-agreement
CXG=https://datasets.cellxgene.cziscience.com
LOCAL_PUB="${GEO_LOCAL:-/nonexistent}"   # optional folder with a local copy of the GEO files (GSE129788_mouse_aging_brain_scRNA/, GSE218661_Aging_Fly_Cell_Atlas/, GSE107451_Drosophila_aging_brain_scRNA/)
mkdir -p "$D"/{geo,pb_disc,pb_heldout,allen/pb,ref}

get() {  # get URL OUT [LOCAL_COPY]
  local url="$1" out="$2" loc="${3:-}"
  if [ -s "$out" ]; then echo "have $out"; return 0; fi
  if [ -n "$loc" ] && [ -s "$loc" ]; then ln -sfn "$loc" "$out"; echo "link $out"; return 0; fi
  echo "get  $url"; curl -fL --retry 5 --retry-delay 10 -o "$out.part" "$url"; mv "$out.part" "$out"
}

# 1. GEO
G=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE129nnn/GSE129788/suppl
get "$G/GSE129788_RAW.tar" "$D/geo/GSE129788_RAW.tar" "$LOCAL_PUB/GSE129788_mouse_aging_brain_scRNA/GSE129788_RAW.tar"
get "$G/GSE129788_Supplementary_meta_data_Cell_Types_Etc.txt.gz" "$D/geo/GSE129788_Supplementary_meta_data_Cell_Types_Etc.txt.gz" \
    "$LOCAL_PUB/GSE129788_mouse_aging_brain_scRNA/GSE129788_Supplementary_meta_data_Cell_Types_Etc.txt.gz"

F=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE218nnn/GSE218661
get "$F/suppl/GSE218661_adata_head_S_v1.0.h5ad.gz" "$D/geo/GSE218661_adata_head_S_v1.0.h5ad.gz" "$LOCAL_PUB/GSE218661_Aging_Fly_Cell_Atlas/GSE218661_adata_head_S_v1.0.h5ad.gz"
get "$F/matrix/GSE218661_series_matrix.txt.gz" "$D/geo/GSE218661_series_matrix.txt.gz" "$LOCAL_PUB/GSE218661_Aging_Fly_Cell_Atlas/GSE218661_series_matrix.txt.gz"
V=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE107nnn/GSE107451/suppl
for f in GSE107451_DGRP-551_w1118_WholeBrain_57k_0d_1d_3d_6d_9d_15d_30d_50d_10X_DGEM_MEX.mtx.tsv.tar.gz GSE107451_DGRP-551_w1118_WholeBrain_57k_Metadata.tsv.gz; do
  get "$V/$f" "$D/geo/$f" "$LOCAL_PUB/GSE107451_Drosophila_aging_brain_scRNA/$f"
done

# 2. CELLxGENE pseudobulk tables
pb() {  # pb DATASET_ID VERSION_ID SPECIES OUTDIR
  local ds="$1" ver="$2" sp="$3" out="$D/$4"
  if [ -s "$out/$ds.meta.tsv" ]; then echo "have $out/$ds"; return 0; fi
  local h5="${CXG_LOCAL:-/nonexistent}/$ds.h5ad" tmp=0
  if [ ! -s "$h5" ]; then h5="$out/$ver.h5ad"; tmp=1; echo "get  $CXG/$ver.h5ad"; curl -fL --retry 5 --retry-delay 10 -C - -o "$h5" "$CXG/$ver.h5ad"; fi
  "$PY" $A/00_pb_h5ad.py "$h5" "$ds" "$sp" "$out"
  if [ "$tmp" = 1 ]; then rm -f "$h5"; fi
}
pb 37a17b78-4864-4a42-b67b-31c00962795a 83bb53d2-7eb5-44e1-997e-4875050e104a human pb_disc
pb 5c97eeeb-7e52-44b3-b010-b832b1f5424c 524a8acc-37e5-44fe-aae9-e9a50e07ed24 human pb_disc
pb 6f7fd0f1-a2ed-4ff1-80d3-33dde731cbc3 63e83c64-ac87-49db-b19a-87d0e8c181ec human pb_disc
pb d3cb449b-c2b1-4b50-a7f1-21203535fe61 88ad4023-93b2-4b70-a8a5-b0cf6c438cac human pb_disc
pb c05e6940-729c-47bd-a2a6-6ce3730c4919 1d32eed4-1ce5-436a-98fc-038ea140f839 human pb_heldout
pb c893ddc3-f25b-45e2-8c9e-155918b4261c 53bca080-a77c-4727-8f61-4e7245e22fa1 human pb_heldout
pb a2c833f7-b7f1-4f4d-ad31-cae478b601b7 480e89e7-84ad-4fa8-adc3-f7c562a77a78 human pb_heldout
pb 1a38e762-2465-418f-b81c-6a4bce261c34 50671879-9cc9-4a91-944a-6dbcf1c67173 human pb_heldout
pb cff99df2-4904-44f7-9173-ff837f95606e 1d4a1a49-0e65-448b-8942-23a7e756509e human pb_heldout
pb 74014ef8-d2d0-4cbc-8ba2-037f30753ffd f5d29727-b197-4ff6-8012-692d3121d865 human pb_heldout
pb 98e5ea9f-16d6-47ec-a529-686e76515e39 8f21b184-c8e5-417d-8ce1-b0f14b8ec635 mouse pb_heldout

# 3. Allen mouse aging atlas
AB=https://allen-brain-cell-atlas.s3.us-west-2.amazonaws.com
if [ ! -s "$D/allen/pb/donor_MOL_meta.tsv" ]; then
  for f in cluster.csv donor.csv library.csv cell_metadata.csv; do
    get "$AB/metadata/Zeng-Aging-Mouse-10Xv3/20241130/$f" "$D/allen/$f"
  done
  get "$AB/expression_matrices/Zeng-Aging-Mouse-10Xv3/20241130/Zeng-Aging-Mouse-10Xv3-raw.h5ad" "$D/allen/Zeng-Aging-Mouse-10Xv3-raw.h5ad"
  "$PY" $A/00_pb_allen.py "$D/allen"
  rm -f "$D/allen/Zeng-Aging-Mouse-10Xv3-raw.h5ad" "$D/allen/cell_metadata.csv"
else
  echo "have $D/allen/pb"
fi

# 4. references
if [ ! -s "$D/ref/hgnc_complete_set.txt.gz" ]; then
  get https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt "$D/ref/hgnc_complete_set.txt"
  gzip "$D/ref/hgnc_complete_set.txt"
else
  echo "have $D/ref/hgnc_complete_set.txt.gz"
fi
if [ ! -s "$D/ref/human_mouse_orthologs_ens116.tsv" ]; then
  Q='<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query><Query virtualSchemaName="default" formatter="TSV" header="1" uniqueRows="0" datasetConfigVersion="0.6"><Dataset name="hsapiens_gene_ensembl" interface="default"><Attribute name="ensembl_gene_id"/><Attribute name="external_gene_name"/><Attribute name="mmusculus_homolog_ensembl_gene"/><Attribute name="mmusculus_homolog_associated_gene_name"/><Attribute name="mmusculus_homolog_orthology_type"/><Attribute name="mmusculus_homolog_perc_id"/></Dataset></Query>'
  # www.ensembl.org serves only the current release; stop unless it is still Ensembl 116
  rel=$(curl -fsSL --retry 5 "https://rest.ensembl.org/info/data?content-type=application/json")
  case "$rel" in
    *'"releases":[116]'*) ;;
    *) echo "Ensembl is no longer release 116 ($rel); query the Ensembl 116 archive BioMart instead" >&2; exit 1 ;;
  esac
  curl -fsSL --retry 5 -o "$D/ref/human_mouse_orthologs_ens116.tsv.part" --data-urlencode "query=$Q" https://www.ensembl.org/biomart/martservice
  mv "$D/ref/human_mouse_orthologs_ens116.tsv.part" "$D/ref/human_mouse_orthologs_ens116.tsv"
fi
if [ ! -s "$D/ref/mouse_var.tsv" ]; then
  "$PY" -c "
import cellxgene_census
with cellxgene_census.open_soma(census_version='2025-11-08') as c:
    v = c['census_data']['mus_musculus'].ms['RNA'].var.read(column_names=['feature_id', 'feature_name']).concat().to_pandas()
v.to_csv('$D/ref/mouse_var.tsv.part', sep='\t', index=False)"
  mv "$D/ref/mouse_var.tsv.part" "$D/ref/mouse_var.tsv"
fi
if [ ! -s "$D/ref/compara116_human_fly.tsv" ]; then
  curl -fsSL --retry 5 https://ftp.ensembl.org/pub/release-116/tsv/ensembl-compara/homologies/homo_sapiens/Compara.116.protein_default.homologies.tsv.gz \
    | zcat | awk -F'\t' 'NR==1 || $8=="drosophila_melanogaster"' | cut -f1,3,4,5,6,8,9,14 > "$D/ref/compara116_human_fly.tsv.part"
  mv "$D/ref/compara116_human_fly.tsv.part" "$D/ref/compara116_human_fly.tsv"
else
  echo "have $D/ref/compara116_human_fly.tsv"
fi
get https://s3ftp.flybase.org/releases/FB2026_04/precomputed_files/synonyms/fb_synonym_fb_2026_04.tsv.gz "$D/ref/fb_synonym_fb_2026_04.tsv.gz"
echo "fetch_data.sh: done"
