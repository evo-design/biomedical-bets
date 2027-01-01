#!/usr/bin/env bash
# Fetch the public inputs of analysis/ascl1-aging-cortex into ${BB_DATA:-data}/ascl1-aging-cortex/raw/.
# Run from the repository root. Files that already exist are kept; nothing is downloaded for them.
#
#  1. GTEx v8 gene TPM (RNA-SeQC v1.1.9) and the public sample and subject annotations (age in 10-year brackets).
#     Linked from PUBLIC/data/dev_aging/aging_human/GTEx_v8 when present, otherwise downloaded (1.6 GB).
#  2. BrainCloud, GEO GSE30272 (Colantuoni et al. 2011): series matrix, the authors' cleaned expression matrix
#     (ExprsMtxCleanedN269_31SVN), and the GPL4611 platform table.
#  3. GEO GSE11882 (Berchtold et al. 2008) and GSE53890 (Lu et al. 2014) series matrices, GPL570 annotation.
#     The two series matrices are linked from PUBLIC/data/dev_aging/aging_human when present.
#  4. GEO GSE71620 (Chen et al. 2016; orbitofrontal cortex BA11 and BA47) series matrix and GPL11532 annotation.
#  5. UK Brain Expression Consortium, GEO GSE60862 (gene-level exon arrays) and the GPL5175 platform table. The GEO
#     family SOFT file of GPL5175 is 4.5 GB because it carries every sample; only its platform table is kept.
#  6. BrainSpan developmental transcriptome, gene-level RNA-seq matrix (genes_matrix_csv.zip). Linked from
#     PUBLIC/data/dev_aging/embryo_development/BrainSpan_human_dev_brain when present.
#  7. Jeffries et al. 2025 (Nature) prefrontal single-nucleus pseudobulk tables (pfc.clean.cpm, counts per 10,000
#     per donor and cell class), sample information, and Supplementary Tables (MOESM3).
#  8. Frohlich et al. 2024 (Nature Neuroscience) Supplementary Tables (MOESM2; Tables S6, S9, and S10).
#  9. PsychAD lifespan atlas (Nature 2026, PMC13600939) Supplementary Data (MOESM3; Data 4 and 7).
set -euo pipefail
DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
R="$DATA/ascl1-aging-cortex/raw"
PY="${BB_PYTHON:-python3}"
mkdir -p "$R"
UA="Mozilla/5.0 (compatible; generic-research-client/1.0)"

get() {  # get URL DEST
  if [ -s "$2" ]; then echo "have $2"; return 0; fi
  echo "get  $1 -> $2"
  curl -fsSL -A "$UA" --retry 3 --retry-delay 10 -o "$2.part" "$1"
  mv "$2.part" "$2"
}
link_or_get() {  # link_or_get LOCAL URL DEST
  if [ -s "$3" ]; then echo "have $3"; return 0; fi
  if [ -n "$1" ] && [ -s "$1" ]; then ln -sfn "$(readlink -f "$1")" "$3"; echo "linked $3 -> $1"; return 0; fi
  get "$2" "$3"
}

# 1. GTEx v8
GT=https://storage.googleapis.com/adult-gtex
LOC="$PUB/data/dev_aging/aging_human/GTEx_v8"
for f in bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz \
         annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt \
         annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt; do
  b=$(basename "$f")
  link_or_get "$LOC/$b" "$GT/$f" "$R/$b"
done

# 2-5. GEO
G=https://ftp.ncbi.nlm.nih.gov/geo
get $G/series/GSE30nnn/GSE30272/matrix/GSE30272_series_matrix.txt.gz "$R/GSE30272_series_matrix.txt.gz"
get $G/series/GSE30nnn/GSE30272/suppl/GSE30272_ExprsMtxCleanedN269_31SVN.txt.gz "$R/GSE30272_ExprsMtxCleanedN269_31SVN.txt.gz"
get $G/platforms/GPL4nnn/GPL4611/soft/GPL4611_family.soft.gz "$R/GPL4611_family.soft.gz"
get $G/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz "$R/GPL570.annot.gz"
link_or_get "$PUB/data/dev_aging/aging_human/GSE11882_brain_aging_20_99/GSE11882_series_matrix.txt.gz" \
  $G/series/GSE11nnn/GSE11882/matrix/GSE11882_series_matrix.txt.gz "$R/GSE11882_series_matrix.txt.gz"
link_or_get "$PUB/data/dev_aging/aging_human/GSE53890_cortex_aging_24_106/GSE53890_series_matrix.txt.gz" \
  $G/series/GSE53nnn/GSE53890/matrix/GSE53890_series_matrix.txt.gz "$R/GSE53890_series_matrix.txt.gz"
get $G/series/GSE71nnn/GSE71620/matrix/GSE71620_series_matrix.txt.gz "$R/GSE71620_series_matrix.txt.gz"
get $G/platforms/GPL11nnn/GPL11532/annot/GPL11532.annot.gz "$R/GPL11532.annot.gz"
get $G/series/GSE60nnn/GSE60862/matrix/GSE60862_series_matrix.txt.gz "$R/GSE60862_series_matrix.txt.gz"
if [ ! -s "$R/GPL5175_platform.soft.gz" ]; then
  # Set GPL5175_SOFT to a local copy of GPL5175_family.soft.gz to avoid the 4.5 GB download.
  src="${GPL5175_SOFT:-$R/GPL5175_family.soft.gz}"
  [ -s "$src" ] || get $G/platforms/GPL5nnn/GPL5175/soft/GPL5175_family.soft.gz "$src"
  "$PY" - "$src" "$R/GPL5175_platform.soft.gz" <<'EOF'
import gzip, sys
with gzip.open(sys.argv[1], "rt", encoding="latin1") as f, gzip.open(sys.argv[2] + ".part", "wt", compresslevel=6) as o:
    for line in f:
        o.write(line)
        if line.startswith("!platform_table_end"):
            break
import os; os.replace(sys.argv[2] + ".part", sys.argv[2])
EOF
  echo "trimmed $R/GPL5175_platform.soft.gz"
fi

# 6. BrainSpan
link_or_get "$PUB/data/dev_aging/embryo_development/BrainSpan_human_dev_brain/BrainSpan_genes_matrix_csv.zip" \
  "https://www.brainspan.org/api/v2/well_known_file_download/267666525" "$R/BrainSpan_genes_matrix_csv.zip"

# 7. Jeffries et al. 2025
J=https://publications.wenglab.org/SomaMut/data/Jeffries_Yu_BrainAging_2025
get $J/pfc.clean.cpm.tar.gz "$R/pfc.clean.cpm.tar.gz"
get $J/sample_information.xlsx "$R/sample_information.xlsx"
S3=https://pmc-oa-opendata.s3.amazonaws.com
get $S3/PMC12527935.1/41586_2025_9435_MOESM3_ESM.zip "$R/jeffries_MOESM3.zip"

# 8. Frohlich et al. 2024
get $S3/PMC11452345.1/41593_2024_1742_MOESM2_ESM.xlsx "$R/41593_2024_1742_MOESM2_ESM.xlsx"

# 9. PsychAD lifespan atlas
get $S3/PMC13600939.1/41586_2026_10271_MOESM3_ESM.zip "$R/41586_2026_10271_MOESM3_ESM.zip"
echo "fetch_data.sh: done"
