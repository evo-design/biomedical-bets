#!/usr/bin/env bash
# Download the public files used by analysis/zfp36l1-paralog-listing.
#
# Destinations follow shared/paths.py: DATA = ${BB_DATA:-data}/zfp36l1-paralog-listing, PUBLIC = ${BB_PUBLIC:-data/public}
#   gencc/       GenCC submissions export (all gene-disease assertions with submitter, classification, and PMIDs)
#   hgnc/        HGNC complete set (approved symbols, aliases, previous symbols, gene groups)
#   panelapp/    PanelApp Australia: gene records (API), review history of ZFP36L1 on the Mendeliome (API), the
#                Mendeliome activity log, and the public gene pages that show the review text; Genomics England
#                PanelApp gene records
#   pubmed/      PubMed records (efetch XML) of the papers cited by the records examined here, and titles and
#                abstracts of every paper cited by a GenCC Limited or Moderate assertion (built by fetch_pubmed.py)
#   resources/   HPO genes_to_disease, Orphanet product 6 (genes and rare diseases), ClinGen gene-disease validity,
#                MedGen record of oocyte maturation defect 13, Monarch associations of that disease, UCSC Genome
#                Browser GenCC track at ZFP36L1 and ZFP36L2
#   geo/         GSE107746 (single human oocytes and granulosa cells by follicle stage), GSE95477 (human GV and MII
#                oocytes), GSE36552 (human oocytes and preimplantation embryos, per-sample RPKM), GSE44183 (human and
#                mouse oocytes and early embryos)
#   hpa/         Human Protein Atlas single-cell type and single-cell cluster tables
#   PUBLIC/raw/clinvar_variant_summary.txt.gz   ClinVar variant summary
#
# Run from the repository root. Files that already exist and are non-empty are skipped.
#   bash analysis/zfp36l1-paralog-listing/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/zfp36l1-paralog-listing/fetch_data.sh   # only check that each URL answers
#
# GenCC, PanelApp, HPO, Orphanet, ClinGen, MedGen, Monarch, UCSC, and HGNC publish only their current
# versions. The analysis used copies retrieved on December 26 and 27, 2026 (GenCC export with latest run date
# December 20, 2026; PanelApp Australia Mendeliome version 2.1027). The ClinVar variant summary used is the copy of
# December 22, 2026 in the shared public folder. 01_records.py writes the SHA-256 of every input to
# results/input_sha256.tsv.
set -euo pipefail
DATA="${BB_DATA:-data}/zfp36l1-paralog-listing"
PUBLIC="${BB_PUBLIC:-${BB_DATA:-data}/public}"
CHECK_ONLY="${CHECK_ONLY:-0}"
PY="${BB_PYTHON:-python3}"
A=analysis/zfp36l1-paralog-listing
UA="generic-research-client/1.0 (curl)"
PA=https://panelapp-aus.org
GEO=https://ftp.ncbi.nlm.nih.gov/geo
EU=https://eutils.ncbi.nlm.nih.gov/entrez/eutils

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL -A "$UA" --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2 ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL -A "$UA" --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
  sleep 1
}

# Curation records
get "https://search.thegencc.org/download/action/submissions-export-tsv" "$DATA/gencc/gencc_submissions.tsv"
get "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt" "$DATA/hgnc/hgnc_complete_set.txt"
for g in ZFP36L1 ZFP36L2 ATP5PB ATP5F1B RECQL4; do
  get "$PA/api/v1/genes/$g/" "$DATA/panelapp/aus_genes_$g.json"
done
get "$PA/api/v1/panels/137/genes/ZFP36L1/evaluations/" "$DATA/panelapp/aus_137_ZFP36L1_evaluations.json"
get "$PA/api/v1/panels/137/activities/" "$DATA/panelapp/aus_137_activities.json"
for g in ZFP36L1 ATP5PB; do
  get "$PA/panels/137/gene/$g/" "$DATA/panelapp/aus_137_gene_$g.html"
done
for g in ZFP36L1 ZFP36L2; do
  get "https://panelapp.genomicsengland.co.uk/api/v1/genes/$g/" "$DATA/panelapp/england_genes_$g.json"
done
get "$EU/efetch.fcgi?db=pubmed&retmode=xml&id=34611029,22367205,15342461,29408237,36239646,35025765" "$DATA/pubmed/cited_records.xml"
get "https://github.com/obophenotype/human-phenotype-ontology/releases/latest/download/genes_to_disease.txt" \
    "$DATA/resources/hpo_genes_to_disease.txt"
get "https://www.orphadata.com/data/xml/en_product6.xml" "$DATA/resources/orphanet_en_product6.xml"
get "https://search.clinicalgenome.org/kb/gene-validity/download" "$DATA/resources/clingen_gene_validity.csv"
get "$EU/esummary.fcgi?db=medgen&id=1824041&retmode=json" "$DATA/resources/medgen_1824041.json"
get "https://api-v3.monarchinitiative.org/v3/api/association?object=MONDO:0859330&limit=100" \
    "$DATA/resources/monarch_MONDO_0859330.json"
get "https://api-v3.monarchinitiative.org/v3/api/association?subject=HGNC:1107&limit=500" \
    "$DATA/resources/monarch_HGNC_1107.json"
get "https://api.genome.ucsc.edu/getData/track?genome=hg38;track=genCC;chrom=chr14;start=68787655;end=68796253" \
    "$DATA/resources/ucsc_hg38_genCC_ZFP36L1.json"
get "https://api.genome.ucsc.edu/getData/track?genome=hg38;track=genCC;chrom=chr2;start=43222402;end=43226606" \
    "$DATA/resources/ucsc_hg38_genCC_ZFP36L2.json"
get "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz" "$PUBLIC/raw/clinvar_variant_summary.txt.gz"

# Expression
get "$GEO/series/GSE107nnn/GSE107746/suppl/GSE107746_Folliculogenesis_FPKM.log2.txt.gz" \
    "$DATA/geo/GSE107746/GSE107746_Folliculogenesis_FPKM.log2.txt.gz"
get "$GEO/series/GSE107nnn/GSE107746/matrix/GSE107746_series_matrix.txt.gz" "$DATA/geo/GSE107746/GSE107746_series_matrix.txt.gz"
get "$GEO/series/GSE95nnn/GSE95477/suppl/GSE95477_Differentially_Expressed_Genes_and_RPKM_Values.csv.gz" \
    "$DATA/geo/GSE95477/GSE95477_Differentially_Expressed_Genes_and_RPKM_Values.csv.gz"
get "$GEO/series/GSE95nnn/GSE95477/matrix/GSE95477_series_matrix.txt.gz" "$DATA/geo/GSE95477/GSE95477_series_matrix.txt.gz"
get "$GEO/series/GSE36nnn/GSE36552/matrix/GSE36552_series_matrix.txt.gz" "$DATA/geo/GSE36552/GSE36552_series_matrix.txt.gz"
if [ "$CHECK_ONLY" != "1" ]; then
  # one per-sample RPKM table per GEO sample, as listed in the series matrix
  zcat "$DATA/geo/GSE36552/GSE36552_series_matrix.txt.gz" | grep '^!Sample_supplementary_file' | tr '\t' '\n' \
    | grep -o 'GSM[0-9]*_[^"]*expression.txt.gz' | sort -u | while read -r f; do
      gsm="${f%%_*}"
      get "$GEO/samples/${gsm:0:6}nnn/$gsm/suppl/$f" "$DATA/geo/GSE36552/samples/$f"
    done
fi
get "$GEO/series/GSE44nnn/GSE44183/suppl/GSE44183_human_expression_mat.txt.gz" "$DATA/geo/GSE44183/GSE44183_human_expression_mat.txt.gz"
get "$GEO/series/GSE44nnn/GSE44183/suppl/GSE44183_mouse_expression_mat.txt.gz" "$DATA/geo/GSE44183/GSE44183_mouse_expression_mat.txt.gz"
get "https://www.proteinatlas.org/download/tsv/rna_single_cell_type.tsv.zip" "$DATA/hpa/rna_single_cell_type.tsv.zip"
get "https://www.proteinatlas.org/download/tsv/rna_single_cell_cluster.tsv.zip" "$DATA/hpa/rna_single_cell_cluster.tsv.zip"

# Titles and abstracts of every paper cited by a GenCC Limited or Moderate assertion (PubMed E-utilities)
if [ "$CHECK_ONLY" != "1" ]; then
  $PY $A/fetch_pubmed.py "$DATA/gencc/gencc_submissions.tsv" "$DATA/pubmed/pubmed_cache.jsonl"
fi
echo "fetch_data.sh done"
