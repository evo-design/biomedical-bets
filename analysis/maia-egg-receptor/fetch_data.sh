#!/usr/bin/env bash
# Download every public input used by analysis/maia-egg-receptor (run from the repository root).
#
# Destination: ${BB_DATA:-data}/maia-egg-receptor/dl (see shared/paths.py). Existing non-empty files are kept, so a
# second run downloads nothing.
# Inputs (about 150 MB):
#   GEO series supplementary files: GSE107746 (human follicle-stage oocytes and granulosa cells, FPKM), GSE95477
#     (human GV and MII oocytes, RPKM), GSE155179 (human MII oocytes, featureCounts), GSE158802 (human GV and in vitro
#     matured MII oocytes, counts), GSE164656 (golden hamster GV oocytes, counts); GEO DataSet GDS3256 (oocyte
#     microarray, full SOFT)
#   Human Protein Atlas v26: single-cell type RNA (nCPM) and normal-tissue immunohistochemistry
#   PMC Open Access supplementary tables (pmc-oa-opendata on AWS): PMC13037814 (single MII oocyte and follicular-fluid
#     vesicle proteomes), PMC9396076 (single-oocyte proteomes), PMC7891813 and PMC8954146 (small antral follicular
#     fluid proteomes), PMC13022172 (follicular fluid proteome), PMC8604824 (granulosa-cell proteome)
#   CCLE proteomics (Nusinow et al. 2020): normalized protein quantification (375 cell-line columns in the current file)
#   recount3 (SRA): gene sums and metadata of SRP075354 and SRP021912 (cumulus and mural granulosa cells), G026 genes
#   Ensembl release 116 golden hamster (MesAur1.0) peptides, to place RefSeq hamster proteins on Ensembl genes
#   Ensembl REST (release 116) homologies, NCBI Datasets orthologs and taxonomy, UniProt and NCBI protein sequences
#     (fetched by fetch_api.py)
set -euo pipefail
OUT="${BB_DATA:-data}/maia-egg-receptor/dl"
mkdir -p "$OUT"/{geo,hpa,supp,ccle,recount3,api,ensembl}

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ -s "$dest" ]; then return 0; fi
  curl -fsSL --retry 3 -o "$dest.part" "$url" && mv "$dest.part" "$dest"
}

GEO=https://ftp.ncbi.nlm.nih.gov/geo
get $GEO/series/GSE107nnn/GSE107746/suppl/GSE107746_Folliculogenesis_FPKM.log2.txt.gz \
    "$OUT/geo/GSE107746_Folliculogenesis_FPKM.log2.txt.gz"
get $GEO/series/GSE95nnn/GSE95477/suppl/GSE95477_Differentially_Expressed_Genes_and_RPKM_Values.csv.gz \
    "$OUT/geo/GSE95477_Differentially_Expressed_Genes_and_RPKM_Values.csv.gz"
get $GEO/series/GSE155nnn/GSE155179/suppl/GSE155179_RAW.tar "$OUT/geo/GSE155179_RAW.tar"
for f in GSE158802_counts.tsv.gz GSE158802_samples.tsv.gz; do
  get $GEO/series/GSE158nnn/GSE158802/suppl/$f "$OUT/geo/$f"
done
get $GEO/series/GSE158nnn/GSE158802/matrix/GSE158802_series_matrix.txt.gz "$OUT/geo/GSE158802_series_matrix.txt.gz"
H=GSE164656_ensembl.99.MesAur1.0.Piwil3_Tex101.from_RefSeq.raw_counts.oocyte.txt.gz
get $GEO/series/GSE164nnn/GSE164656/suppl/$H "$OUT/geo/$H"
get $GEO/datasets/GDS3nnn/GDS3256/soft/GDS3256_full.soft.gz "$OUT/geo/GDS3256_full.soft.gz"

for f in rna_single_cell_type.tsv.zip normal_ihc_data.tsv.zip; do
  get https://v26.proteinatlas.org/download/tsv/$f "$OUT/hpa/$f"
done

S3=https://pmc-oa-opendata.s3.amazonaws.com
get $S3/PMC13037814.1/hoag021_supplementary_data.zip "$OUT/supp/PMC13037814_hoag021_supplementary_data.zip"
get $S3/PMC9396076.1/mmc3.xlsx "$OUT/supp/PMC9396076_mmc3.xlsx"
get $S3/PMC7891813.1/deaa335_supplementary_table_s1.xlsx "$OUT/supp/PMC7891813_deaa335_supplementary_table_s1.xlsx"
get $S3/PMC8954146.1/life-12-00391-s001.zip "$OUT/supp/PMC8954146_life-12-00391-s001.zip"
for f in 41598_2026_40907_MOESM3_ESM.xlsx 41598_2026_40907_MOESM4_ESM.xlsx 41598_2026_40907_MOESM5_ESM.xlsx; do
  get $S3/PMC13022172.1/$f "$OUT/supp/PMC13022172_$f"
done
get $S3/PMC8604824.1/418_2021_2019_MOESM1_ESM.xlsx "$OUT/supp/PMC8604824_418_2021_2019_MOESM1_ESM.xlsx"

get https://gygi.hms.harvard.edu/data/ccle/protein_quant_current_normalized.csv.gz \
    "$OUT/ccle/protein_quant_current_normalized.csv.gz"

R3=https://recount-opendata.s3.amazonaws.com/recount3/release/human
for s in SRP075354 SRP021912; do
  get $R3/data_sources/sra/gene_sums/${s: -2}/$s/sra.gene_sums.$s.G026.gz "$OUT/recount3/sra.gene_sums.$s.G026.gz"
  get $R3/data_sources/sra/metadata/${s: -2}/$s/sra.sra.$s.MD.gz "$OUT/recount3/sra.sra.$s.MD.gz"
done
get $R3/annotations/gene_sums/human.gene_sums.G026.gtf.gz "$OUT/recount3/human.gene_sums.G026.gtf.gz"

P=Mesocricetus_auratus.MesAur1.0.pep.all.fa.gz
get https://ftp.ensembl.org/pub/release-116/fasta/mesocricetus_auratus/pep/$P "$OUT/ensembl/$P"

"${BB_PYTHON:-python3}" -I analysis/maia-egg-receptor/fetch_api.py "$OUT/api"
