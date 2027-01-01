#!/usr/bin/env bash
# Download every public input of the zip10-brain-shuttle analysis. Run from the repository root:
#   bash analysis/zip10-brain-shuttle/fetch_data.sh
# Files land under ${BB_DATA:-data}/zip10-brain-shuttle/dl/ (this bet) and ${BB_PUBLIC:-data/public}/ (shared
# resources). Existing files are kept, so a second run downloads nothing.
#
# The CELLxGENE Census pull (05_census_pull.py) is also a cached download, but it runs on SLURM; run_all.sh submits it
# when its outputs are missing. It needs the cellxgene_census package (set CENSUS_PY to that interpreter).
set -euo pipefail

DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/zip10-brain-shuttle/dl"
mkdir -p "$DL"/{hpa,yang,garcia,gse310554,surfy,uniprot,shi2025,wu2026,zhou2025,ogata2024,mgi} "$PUB/data/hgnc"

get() {  # get <url> <destination>
  if [ -s "$2" ]; then echo "have $2"; return; fi
  echo "fetch $1"
  curl -fL --retry 3 -A "Mozilla/5.0" -o "$2.part" "$1"
  mv "$2.part" "$2"
}

# HGNC complete set (symbols, Ensembl and UniProt IDs). Updated continuously; we used the file of 18 Dec 2026.
get https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt \
    "$PUB/data/hgnc/hgnc_complete_set.tsv"

# Human Protein Atlas release 26 (server date 10 Nov 2026): single-cell clusters, immunohistochemistry, protein
# annotations (subcellular location, protein class) and brain single-nucleus cluster types.
# md5: rna_single_cell_cluster b8e7e67ac7ab09c14e3340dd8267c97a, normal_ihc_data 8e3dbe832bbe98043f1830f95c8ab864,
# rna_single_nuclei_cluster_type c54fceac9b8079fdb737946034ba66ff, proteinatlas 2f76a5a567cff6971f58ea5d6b0f9980.
for f in rna_single_cell_cluster normal_ihc_data rna_single_nuclei_cluster_type; do
  get "https://v26.proteinatlas.org/download/tsv/$f.tsv.zip" "$DL/hpa/$f.tsv.zip"
done
get https://v26.proteinatlas.org/download/proteinatlas.tsv.zip "$DL/hpa/proteinatlas.tsv.zip"

# Yang et al. 2022, GEO GSE163577: 25 per-sample 10x filtered matrices and the GEO sample table.
get "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE163577&targ=gsm&form=text&view=brief" \
    "$DL/yang/GSE163577_samples.soft.txt"
for s in GSM4982083_01_10_C GSM4982084_01_05_AD GSM4982085_01_06_C GSM4982086_01_09_C GSM4982087_02_11_C \
         GSM4982088_02_01_C GSM4982089_02_04 GSM4982090_03_02_AD GSM4982091_03_03_C GSM4982092_03_09_C \
         GSM4982093_04_11_AD GSM4982094_04_13_AD GSM4982095_04_15_AD GSM4982096_04_09_C GSM4982097_05_10_AD \
         GSM4982098_05_04_AD GSM4982099_H2004_AD GSM4982100_O1_1OC_Ctx GSM4982101_O3_O3C_Ctx GSM4982102_O3_O9C_Ctx \
         GSM4982103_O4_11AD_Ctx GSM4982104_O4_13AD_Ctx GSM4982105_O4_15AD_Ctx GSM4982106_O4_O9C_Ctx \
         GSM4982107_O5_1OAD_Ctx; do
  gsm="${s%%_*}"
  get "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM4982nnn/$gsm/suppl/${s}_filtered_feature_bc_matrix.tar.gz" \
      "$DL/yang/${s}_filtered_feature_bc_matrix.tar.gz"
done

# Garcia et al. 2022, GEO GSE173731: count matrices and sample tables of the two human cohorts (R objects).
for f in human.counts human.meta humanHD.counts humanHD.meta; do
  get "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE173nnn/GSE173731/suppl/GSE173731_brain.BBB.$f.rds.gz" \
      "$DL/garcia/GSE173731_brain.BBB.$f.rds.gz"
done

# GSE310554 (prefrontal cortex; paired vascular and parenchymal nuclei preparations): dense raw counts matrix (about
# 1.1 GB compressed) and cell metadata with the authors' cell-type labels.
for f in GSE310554_cell_metadata.tsv.gz GSE310554_raw_counts_matrix.tsv.gz; do
  get "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE310nnn/GSE310554/suppl/$f" "$DL/gse310554/$f"
done

# SURFY in silico human surfaceome (Bausch-Fluck et al. 2018), table S3.
get https://wollscheidlab.org/SURFY/table_S3_surfaceome.xlsx "$DL/surfy/table_S3_surfaceome.xlsx"

# UniProt Swiss-Prot human: subcellular location, signal peptide, transmembrane, topology, lipidation, glycosylation.
# The release is recorded in release.txt (we used 2026_04).
if [ ! -s "$DL/uniprot/uniprot_human_sp_membrane.tsv.gz" ]; then
  echo "fetch UniProt"
  curl -fL --retry 3 -D "$DL/uniprot/headers.txt" -o "$DL/uniprot/uniprot_human_sp_membrane.tsv.gz.part" \
    "https://rest.uniprot.org/uniprotkb/stream?compressed=true&format=tsv&query=%28organism_id%3A9606%29+AND+%28reviewed%3Atrue%29&fields=accession%2Cid%2Cgene_primary%2Ccc_subcellular_location%2Cft_signal%2Cft_transmem%2Cft_topo_dom%2Cft_lipid%2Cft_carbohyd%2Clength"
  mv "$DL/uniprot/uniprot_human_sp_membrane.tsv.gz.part" "$DL/uniprot/uniprot_human_sp_membrane.tsv.gz"
  grep -i "^x-uniprot-release:" "$DL/uniprot/headers.txt" | awk '{print $2}' | tr -d '\r' > "$DL/uniprot/release.txt"
else
  echo "have $DL/uniprot/uniprot_human_sp_membrane.tsv.gz"
fi

# Shi et al. 2025 (Nature), Supplementary Table MOESM3: in vivo luminal cerebrovascular proteome of young and aged mice.
get "https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-025-08589-9/MediaObjects/41586_2025_8589_MOESM3_ESM.xlsx" \
    "$DL/shi2025/shi2025_MOESM3_ESM.xlsx"

# Wu et al. 2026 (bioRxiv 10.64898/2026.12.04.771231), Supplementary Table 1: mouse brain and peripheral endothelial
# surface proteomes. Used for the analysis only; the file carries no reuse license and is not redistributed.
get "https://www.biorxiv.org/content/biorxiv/early/2026/12/08/2026.12.04.771231/DC1/embed/media-1.xlsx?download=true" \
    "$DL/wu2026/wu2026_supplementary_table1.xlsx"

# Zhou et al. 2025 (Scientific Reports), supplementary table MOESM3: per-sample protein abundances in brain microvessels
# isolated from 34 human brains.
get "https://static-content.springer.com/esm/art%3A10.1038%2Fs41598-025-31224-6/MediaObjects/41598_2025_31224_MOESM3_ESM.xlsx" \
    "$DL/zhou2025/41598_2025_31224_MOESM3_ESM.xlsx"

# Ogata et al. 2024 (Fluids and Barriers of the CNS), Additional file 2 (Tables S4-S6): SWATH-MS of human brain
# microvessel fractions. The file we used (md5 cec2a763f4de8052d1fa9c0a196ad877) was taken from the Europe PMC
# supplementary-files archive of PMC11660552 on 24 Dec 2026. On 25 Dec 2026 neither scripted route worked reliably:
# the publisher URL below returned HTTP 503 to scripts, and the Europe PMC archive returned an error, an empty archive,
# or a download too slow to finish in five minutes.
# The script tries both and stops if both fail; then download Additional file 2 in a browser from the article page
# (https://doi.org/10.1186/s12987-024-00609-6), save it at the path in OG, and rerun. The md5 is checked either way.
OG="$DL/ogata2024/12987_2024_609_MOESM2_ESM.xlsx"
OG_MD5=cec2a763f4de8052d1fa9c0a196ad877
if [ ! -s "$OG" ]; then
  if ! get "https://static-content.springer.com/esm/art%3A10.1186%2Fs12987-024-00609-6/MediaObjects/12987_2024_609_MOESM2_ESM.xlsx" "$OG"; then
    echo "publisher download failed; trying Europe PMC"
    if ! { curl -fL --retry 3 -o "$DL/ogata2024/supp.zip" "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11660552/supplementaryFiles" \
           && unzip -o -j "$DL/ogata2024/supp.zip" 12987_2024_609_MOESM2_ESM.xlsx -d "$DL/ogata2024"; }; then
      echo "ERROR: Ogata et al. 2024 Additional file 2 could not be downloaded by script. Download it in a browser from" \
           "https://doi.org/10.1186/s12987-024-00609-6 and save it as $OG" >&2
      exit 1
    fi
  fi
else
  echo "have $OG"
fi
if [ "$(md5sum "$OG" | cut -d' ' -f1)" != "$OG_MD5" ]; then
  echo "WARNING: $OG differs from the file used for the published numbers (md5 $OG_MD5)" >&2
fi

# MGI mouse-human homology (one-to-one orthologs for the mouse proteomes). Updated continuously.
get https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt "$DL/mgi/HOM_MouseHumanSequence.rpt"

echo "downloads complete"
