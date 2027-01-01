#!/usr/bin/env bash
# Download the public inputs of the soluble-st2-endothelium analysis. Run from the repository root:
#   bash analysis/soluble-st2-endothelium/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/soluble-st2-endothelium/fetch_data.sh    # only check that every URL answers
# Files land under ${BB_DATA:-data}/soluble-st2-endothelium/. Existing files (or links to cached copies) are kept, so a
# second run downloads nothing. All inputs are open access.
set -euo pipefail
DATA="${BB_DATA:-data}"
OWN="$DATA/soluble-st2-endothelium"
CHECK_ONLY="${CHECK_ONLY:-0}"
PY="${BB_PYTHON:-python3}"
mkdir -p "$OWN"/{gtex,gtex_api,tms_bulk,bgee,cellxgene}

get() {  # get <url> <destination>
  if [ "$CHECK_ONLY" = "1" ]; then
    code=$(curl -sL --retry 3 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
    case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; exit 1 ;; esac
    return
  fi
  if [ -s "$2" ]; then echo "have $2"; return; fi
  echo "fetch $1"
  curl -fL --retry 5 --retry-delay 10 -o "$2.part" "$1"
  mv "$2.part" "$2"
}

# --- GTEx v8 open-access files: gene TPM matrix (1.6 GB), sample attributes (tissue) and subject phenotypes (Hardy
#     death-circumstance scale DTHHRDY) ---
GT=https://storage.googleapis.com/adult-gtex
get "$GT/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz" \
    "$OWN/gtex/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz"
get "$GT/annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt" \
    "$OWN/gtex/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt"
get "$GT/annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt" \
    "$OWN/gtex/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt"

# --- GTEx portal API v2 (dataset gtex_v8): gene medians (TPM) of IL1RL1, its neighbor IL18R1, and the endothelial
#     genes CDH5 and PECAM1; IL1RL1 transcript medians (RSEM, GENCODE v26) and junction read-count medians ---
API=https://gtexportal.org/api/v2/expression
TIS="tissueSiteDetailId=Lung&tissueSiteDetailId=Kidney_Cortex&tissueSiteDetailId=Whole_Blood&tissueSiteDetailId=Spleen"
TIS="$TIS&tissueSiteDetailId=Adipose_Subcutaneous&tissueSiteDetailId=Adipose_Visceral_Omentum&tissueSiteDetailId=Heart_Left_Ventricle"
TIS="$TIS&tissueSiteDetailId=Artery_Aorta&tissueSiteDetailId=Skin_Not_Sun_Exposed_Suprapubic"
for pair in IL1RL1:ENSG00000115602.16 IL18R1:ENSG00000115604.10 CDH5:ENSG00000179776.17 PECAM1:ENSG00000261371.5; do
  sym=${pair%%:*}; gid=${pair##*:}
  get "$API/medianGeneExpression?gencodeId=$gid&$TIS&datasetId=gtex_v8" "$OWN/gtex_api/gene_median_$sym.json"
done
get "$API/medianTranscriptExpression?gencodeId=ENSG00000115602.16&$TIS&datasetId=gtex_v8" "$OWN/gtex_api/transcript_median_IL1RL1.json"
get "$API/medianJunctionExpression?gencodeId=ENSG00000115602.16&$TIS&datasetId=gtex_v8" "$OWN/gtex_api/junction_median_IL1RL1.json"

# --- Tabula Muris Senis bulk RNA-seq (GEO GSE132040): gene counts and sample metadata ---
GEO=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE132nnn/GSE132040/suppl
get "$GEO/GSE132040_190214_A00111_0269_AHH3J3DSXX_190214_A00111_0270_BHHMFWDSXX.csv.gz" \
    "$OWN/tms_bulk/GSE132040_190214_A00111_0269_AHH3J3DSXX_190214_A00111_0270_BHHMFWDSXX.csv.gz"
get "$GEO/GSE132040_MACA_Bulk_metadata.csv.gz" "$OWN/tms_bulk/GSE132040_MACA_Bulk_metadata.csv.gz"

# --- Bgee release 16.0, uniformly processed RNA-seq (TPM): the nine-tissue study of mouse, rat, and rhesus macaque
#     (GSE41637) and the Illumina Body Map 2.0 of human tissues (GSE30611), all through the same pipeline ---
BG=https://www.bgee.org/ftp/bgee_v16_0/download/processed_expr_values/rna_seq
for pair in Mus_musculus:GSE41637 Rattus_norvegicus:GSE41637 Macaca_mulatta:GSE41637 Homo_sapiens:GSE30611; do
  sp=${pair%%:*}; ex=${pair##*:}
  get "$BG/$sp/${sp}_RNA-Seq_read_counts_TPM_${ex}.tsv.gz" "$OWN/bgee/${sp}_RNA-Seq_read_counts_TPM_${ex}.tsv.gz"
done

# --- CZ CELLxGENE Discover gene expression service (WMG API v2): cell-type aggregates (cells, cells with at least one
#     read) for normal tissue, all datasets and ten single datasets (seven human, three mouse); the query bodies are in fetch_cellxgene.py ---
if [ "$CHECK_ONLY" = "1" ]; then echo "skip CELLxGENE check (POST endpoint)"
else "$PY" analysis/soluble-st2-endothelium/fetch_cellxgene.py "$OWN/cellxgene"
fi
echo "done"
