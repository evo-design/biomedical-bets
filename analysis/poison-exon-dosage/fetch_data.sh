#!/usr/bin/env bash
# Download every public input of the poison-exon-dosage analysis. Run from the repository root:
#   bash analysis/poison-exon-dosage/fetch_data.sh
# Shared resources go to ${BB_PUBLIC:-${BB_DATA:-data}/public}/ and this bet's files to ${BB_DATA:-data}/poison-exon-dosage/.
# Existing non-empty files are kept, so a second run downloads nothing.
set -euo pipefail

DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
OWN="$DATA/poison-exon-dosage"
mkdir -p "$PUB/raw" "$PUB/data/depmap_24q4" "$PUB/data/clingen" "$OWN/recount3" "$OWN/snaptron" "$OWN/ena" "$OWN/tcga"

get() {  # get <url> <destination>
  if [ -s "$2" ]; then echo "have $2"; return; fi
  echo "fetch $1"
  curl -fsSL --retry 3 -o "$2.part" "$1"
  mv "$2.part" "$2"
}

# ---------------------------------------------------------------- annotation
# GENCODE release 44 (GRCh38) comprehensive annotation: gene models, MANE Select tags.
get https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz \
    "$PUB/raw/gencode_v44_annotation.gtf.gz"
# ClinGen haploinsufficiency genes (GRCh38). Updated continuously; the analysis used the copy of 22 Dec 2026.
get https://ftp.clinicalgenome.org/ClinGen_haploinsufficiency_gene_GRCh38.bed \
    "$PUB/data/clingen/ClinGen_haploinsufficiency_gene_GRCh38.bed"

# ---------------------------------------------------------------- DepMap Public 24Q4 (figshare article 27993248)
# OmicsCNGene.csv in this release holds linear relative copy ratios (diploid ~1; MYC reaches 166), not log2 values.
FS=https://ndownloader.figshare.com/files
get "$FS/51065324" "$PUB/data/depmap_24q4/OmicsCNGene.csv"        # md5 4696565fa74dc805983bc278b4a41802
get "$FS/51065297" "$PUB/data/depmap_24q4/Model.csv"              # md5 675210d17675f3517b0ce39a3c274f16
get "$FS/51065726" "$PUB/data/depmap_24q4/OmicsSignatures.csv"    # md5 14bdb13656a584dab52e2959a1e11c5a (ploidy)

# ---------------------------------------------------------------- recount3 SRA junction counts (Monorail, hg38)
# One directory per SRA project: junction coordinates (RR), counts (MatrixMarket MM), sample rail_ids (ID), and the SRA
# sample metadata (MD). Projects:
#   SRP186687  CCLE RNA-seq (Ghandi et al. 2019), copy-number analysis
#   SRP083135  HeLa UPF1, SMG6, SMG7 and SMG6+SMG7 knockdowns (Colombo et al. 2017), NMD-sensitive junction calls
#   SRP074494  H9 embryonic stem cells, UPF1 knockdown
#   SRP072769 SRP078912 SRP188973 SRP188969 SRP186520 SRP039348 SRP113668 SRP032928 SRP174927 SRP131623
#              trisomy 21 and disomic cells and tissues (fibroblasts, lymphoblastoid lines, monocytes, T cells,
#              white blood cells, stem cells, neurons)
#   SRP147923  human blastocysts with every autosomal monosomy and trisomy
#   SRP115894  RPE1 and HCT116 cells with engineered trisomies or tetrasomies (chromosomes 5, 8, 12, 21) and parental lines
#   ERP003259  H1 embryonic stem cells, SON knockdown (E-MTAB-1687)
#   SRP187586  fibroblasts from the laboratory of SRP186520; only used to show that its runs repeat SRP186520's counts
R3=https://recount-opendata.s3.amazonaws.com/recount3/release/human/data_sources/sra
for P in SRP186687 SRP083135 SRP074494 SRP072769 SRP078912 SRP188973 SRP188969 SRP186520 SRP039348 \
         SRP113668 SRP032928 SRP174927 SRP131623 SRP147923 SRP115894 ERP003259 SRP187586; do
  L2="${P: -2}"
  mkdir -p "$OWN/recount3/$P"
  for x in ID RR MM; do
    get "$R3/junctions/$L2/$P/sra.junctions.$P.ALL.$x.gz" "$OWN/recount3/$P/sra.junctions.$P.ALL.$x.gz"
  done
  get "$R3/metadata/$L2/$P/sra.sra.$P.MD.gz" "$OWN/recount3/$P/sra.sra.$P.MD.gz"
done

# ---------------------------------------------------------------- Snaptron (recount3 junctions by region)
# Every junction overlapping a target junction, with per-sample counts, from the GTEx v8 (gtexv2) and TCGA (tcgav2)
# compilations, and the sample metadata of each compilation. Targets: the SON poison-exon exit junction and the best
# poison junction of each testable splicing-factor control (tcga_targets.tsv).
SN=https://snaptron.cs.jhu.edu
get "$SN/gtexv2/snaptron?regions=chr21:33572631-33573307" "$OWN/snaptron/gtexv2_SON_exit.tsv"
get "$SN/data/gtexv2/samples.tsv" "$OWN/snaptron/gtexv2_samples.tsv"
get "$SN/data/tcgav2/samples.tsv" "$OWN/snaptron/tcgav2_samples.tsv"
tail -n +2 analysis/poison-exon-dosage/tcga_targets.tsv | while IFS=$'\t' read -r name gene jid; do
  region="${jid%:*}"
  get "$SN/tcgav2/snaptron?regions=$region" "$OWN/snaptron/tcgav2_$name.tsv"
done
# Run annotations (control versus SON knockdown) for E-MTAB-1687 / ERP003259.
get "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=ERP003259&result=read_run&fields=run_accession,library_name&format=tsv" \
    "$OWN/ena/ERP003259_runs.tsv"

# ---------------------------------------------------------------- TCGA PanCanAtlas (GDC publication page)
# GISTIC2 gene-level copy number (linear, copy number minus 2), ABSOLUTE purity and arm-level calls (Taylor et al. 2018).
GDC=https://api.gdc.cancer.gov/data
get "$GDC/d0d42250-82de-430b-9ff1-ffeafbb7c43e" "$OWN/tcga/all_data_by_genes_whitelisted.tsv"           # md5 2efbb22662f55a5262d46748596c7f9b
get "$GDC/4f277128-f793-4354-a13d-30cc7fe9f6b5" "$OWN/tcga/TCGA_mastercalls.abs_tables_JSedit.fixed.txt" # md5 8ea2ca92c8ae58350538999dfa1174da
get "$GDC/4c35f34f-b0f3-4891-8794-4840dd748aad" "$OWN/tcga/PANCAN_ArmCallsAndAneuploidyScore_092817.txt" # md5 a610bbd79b25e09e3cda61b99706e0cf

echo "done"
