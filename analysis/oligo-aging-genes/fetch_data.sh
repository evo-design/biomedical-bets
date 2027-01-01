#!/usr/bin/env bash
# Fetch the public inputs of analysis/oligo-aging-genes into ${BB_DATA:-data}/oligo-aging-genes/.
# Run from the repository root. Files and tables that already exist are kept; nothing is downloaded for them.
#
# 1. GEO GSE129788 (Ximerakis et al. 2019, mouse brain atlas, 8 young and 8 old mice): RAW tar and cell metadata.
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
#    84b28c94 (white matter), and 9d36ce17 (cortex). The SEA-AD DLPFC (2023-08-22), white-matter (2023-08-22), and
#    cortex (2023-11-18) tables were built from local copies of those versions; rebuilding them from these copies with
#    00_pb_h5ad.py reproduces the white-matter and cortex tables byte for byte, and the SEA-AD table identically except
#    that the table in use lacks the `stage` column of .meta.tsv (see the next note). The Tabula Muris Senis table is
#    reproduced byte for byte from the listed version 8f21b184 (2023-12-13) and from 3195f2f5 (2024-06-12). The newest
#    versions (schema 7, for example 84b28c94 and 6fe2c25b) keep the same donors, cells, and counts but change the gene
#    annotation (white matter 32,902 instead of 33,784 genes; Tabula Muris Senis 21,025 instead of 21,069), so they
#    would shift the gene-level results slightly. Set CXG_LOCAL to a folder of <dataset_id>.h5ad files to reuse local
#    copies instead of downloading.
#    The four discovery tables were written by an earlier copy of 00_pb_h5ad.py with the same cell selection and
#    summing, which did not write the `stage` column (no step uses it). The PsychAD and Parkinson's tables have not
#    been rebuilt with 00_pb_h5ad.py itself (downloads of 36.1, 14.2, and 30.5 GB).
# 3. Allen Brain Cell Atlas, Zeng-Aging-Mouse-10Xv3 release 20241130 (raw counts h5ad, 13.8 GB, and metadata),
#    reduced by 00_pb_allen.py to per-donor mature-oligodendrocyte pseudobulk; the h5ad is deleted afterward.
# 4. References: HGNC complete set (cached copy of 2026-12-18), Ensembl 116 human-mouse orthologs (BioMart), and the
#    CELLxGENE Census 2025-11-08 mouse gene table (Ensembl id to symbol).
# Rebuilding a missing pseudobulk table streams the whole matrix (5 to 10 minutes and up to 8 GB per file), so run
# this script on a compute node in that case.
set -euo pipefail
DATA="${BB_DATA:-data}"
D="$DATA/oligo-aging-genes"
PY="${BB_PYTHON:-python3}"
A=analysis/oligo-aging-genes
CXG=https://datasets.cellxgene.cziscience.com
LOCAL_PUB="${GEO_LOCAL:-/nonexistent}"   # optional folder with a local copy of the GEO files (GSE129788_mouse_aging_brain_scRNA/...)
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
  # www.ensembl.org serves the current release (116 when these results were made); a later release can change the table.
  OUT="$D/ref/human_mouse_orthologs_ens116.tsv"
  curl -fsSL --retry 5 -o "$OUT.part" --data-urlencode "query=$Q" https://www.ensembl.org/biomart/martservice
  # BioMart reports query errors with HTTP 200, so check the body before keeping the file
  if grep -q "Query ERROR" "$OUT.part" || [ "$(head -c 14 "$OUT.part")" != "Gene stable ID" ]; then
    echo "BioMart ortholog query failed: $(head -c 300 "$OUT.part")" >&2
    exit 1
  fi
  mv "$OUT.part" "$OUT"
fi
if [ ! -s "$D/ref/mouse_var.tsv" ]; then
  "$PY" -c "
import cellxgene_census
with cellxgene_census.open_soma(census_version='2025-11-08') as c:
    v = c['census_data']['mus_musculus'].ms['RNA'].var.read(column_names=['feature_id', 'feature_name']).concat().to_pandas()
v.to_csv('$D/ref/mouse_var.tsv', sep='\t', index=False)"
fi
echo "fetch_data.sh: done"
