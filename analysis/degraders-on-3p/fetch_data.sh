#!/usr/bin/env bash
# Download every public input used by analysis/degraders-on-3p.
#
# Destinations follow shared/paths.py:
#   PUBLIC = ${BB_PUBLIC:-${BB_DATA:-data}/public}   shared public resources (DepMap, GENCODE, NCBI Gene)
#   DL     = ${BB_DATA:-data}/degraders-on-3p/dl     inputs specific to this bet
# Run from the repository root. Files that already exist and are non-empty are skipped.
# All inputs are open access; none needs a portal login or a data access agreement.
#
#   bash analysis/degraders-on-3p/fetch_data.sh           # download what is missing (about 4 GB in total)
#   CHECK_ONLY=1 bash analysis/degraders-on-3p/fetch_data.sh   # only check that every URL answers (1-byte range request)
set -euo pipefail

DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/degraders-on-3p/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then
    # HEAD is refused by the GDC API and by figshare's storage, so ask for the first byte instead.
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; FAILED=$((FAILED + 1)) ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# ---------------------------------------------------------------- DepMap Public 24Q4 (figshare article 27993248)
FS=https://ndownloader.figshare.com/files
get "$FS/51065324" "$PUB/data/depmap_24q4/OmicsCNGene.csv"                                   # 1.39 GB, relative copy number
get "$FS/51065489" "$PUB/data/depmap_24q4/OmicsExpressionProteinCodingGenesTPMLogp1.csv"     # 0.51 GB
get "$FS/51064667" "$PUB/data/depmap_24q4/CRISPRGeneEffect.csv"                              # 0.43 GB, Chronos
get "$FS/51065297" "$PUB/data/depmap_24q4/Model.csv"
get "$FS/51065747" "$PUB/raw/depmap_24q4_OmicsSomaticMutationsMatrixDamaging.csv"            # 0.15 GB

# ---------------------------------------------------------------- gene annotation
get "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz" \
    "$PUB/raw/gencode_v44_annotation.gtf.gz"
# NCBI Gene is not versioned; the analysis used the file of 2026-12-22 (only used to cross-check cytobands in 03).
get "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz" \
    "$PUB/raw/Homo_sapiens.gene_info.gz"
get "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cytoBand.txt.gz" "$DL/ucsc/cytoBand.txt.gz"

# ---------------------------------------------------------------- TCGA PanCanAtlas (open access)
# Arm-level calls of Taylor et al. 2018 and ABSOLUTE purity/ploidy (GDC PanCanAtlas publication page, open files).
get "https://api.gdc.cancer.gov/data/4c35f34f-b0f3-4891-8794-4840dd748aad" \
    "$DL/tcga_arms/PANCAN_ArmCallsAndAneuploidyScore_092817.txt"
get "https://api.gdc.cancer.gov/data/4f277128-f793-4354-a13d-30cc7fe9f6b5" \
    "$DL/tcga_absolute/TCGA_mastercalls.abs_tables_JSedit.fixed.txt"
# Gene-by-sample matrices from the UCSC Xena hubs: EB++ batch-corrected RNA-seq (log2(x+1)) and MC3 non-silent
# mutation calls (PanCanAtlas hub), GISTIC2 thresholded gene-level copy number (TCGA PANCAN hub).
get "https://pancanatlas.xenahubs.net/download/EB%2B%2BAdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.xena.gz" \
    "$DL/tcga_xena/EB++AdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.xena.gz"                   # 0.33 GB
get "https://pancanatlas.xenahubs.net/download/mc3.v0.2.8.PUBLIC.nonsilentGene.xena.gz" \
    "$DL/tcga_xena/mc3.v0.2.8.PUBLIC.nonsilentGene.xena.gz"
get "https://tcga.xenahubs.net/download/TCGA.PANCAN.sampleMap/Gistic2_CopyNumber_Gistic2_all_thresholded.by_genes.gz" \
    "$DL/tcga_xena/Gistic2_CopyNumber_Gistic2_all_thresholded.by_genes.gz"                    # 85 MB

# ---------------------------------------------------------------- CPTAC pan-cancer data freeze v1.2 (LinkedOmicsKB)
# Public S3 copy of the harmonized freeze used by LinkedOmicsKB (Liao et al. 2023); ten cohorts, tumour samples.
CP=https://cptac-pancancer-data.s3.us-west-2.amazonaws.com/data_freeze_v1.2_reorganized
for C in BRCA CCRCC COAD GBM HNSCC LSCC LUAD OV PDAC UCEC; do
  for f in "${C}_WES_CNV_gene_ratio_log2.txt" \
           "${C}_proteomics_gene_abundance_log2_reference_intensity_normalized_Tumor.txt" \
           "${C}_RNAseq_gene_RSEM_coding_UQ_1500_log2_Tumor.txt"; do
    get "$CP/$C/$f" "$DL/cptac/$C/$f"
  done
done

# ---------------------------------------------------------------- CCLE proteomics (Nusinow et al. 2020, Gygi lab)
get "https://gygi.hms.harvard.edu/data/ccle/protein_quant_current_normalized.csv.gz" \
    "$DL/ccle_prot/protein_quant_current_normalized.csv.gz"

# ---------------------------------------------------------------- PRISM Repurposing Public 24Q2 (figshare article 25917643)
get "$FS/46630981" "$DL/prism24q2/Repurposing_Public_24Q2_Extended_Primary_Compound_List.csv"
get "$FS/46630984" "$DL/prism24q2/Repurposing_Public_24Q2_Extended_Primary_Data_Matrix.csv"   # 72 MB

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) did not answer" >&2; exit 1; fi
echo "done"
