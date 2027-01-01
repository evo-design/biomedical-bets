#!/usr/bin/env bash
# Download every public input used by analysis/pter-cortex-antisense into ${BB_DATA:-data}/pter-cortex-antisense/.
# Run from the repository root. Files that already exist and are non-empty are kept, so a second run downloads nothing.
# All inputs are open access (ENCODE, GTEx portal, recount3, 10x Genomics, SEA-AD on AWS Open Data, Ensembl,
# Human Protein Atlas, ProteomicsDB); none needs a login or a data access agreement.
#
#   bash analysis/pter-cortex-antisense/fetch_data.sh                 # download what is missing (about 7 GB)
#   CHECK_ONLY=1 bash analysis/pter-cortex-antisense/fetch_data.sh    # only check that each source answers
#
# Versions and access dates (25 December 2026): GTEx portal API v2, dataset gtex_v11; Ensembl REST (release 116);
# Human Protein Atlas gene pages (the JSON and XML of that date); ProteomicsDB protein expression API (MS1);
# recount3 release files for GTEx v8 (BRAIN project, GENCODE v26 gene sums); ENCODE files by accession (fixed content);
# SEA-AD dorsolateral prefrontal cortex donor objects dated 2026-06-22. The Ensembl, HPA, and ProteomicsDB records are
# live pages that can change between releases.
set -euo pipefail

A=analysis/pter-cortex-antisense
DATA="${BB_DATA:-data}"
D="$DATA/pter-cortex-antisense"
PY="${BB_PYTHON:-python3}"
CHECK_ONLY="${CHECK_ONLY:-0}"
UA="research-data-client/1.0 (academic data check)"
mkdir -p "$D"

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sgL -A "$UA" --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2 ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSgL -A "$UA" --retry 5 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# ---------------------------------------------------------------- Ensembl REST: gene models and the reference sequence
E=https://rest.ensembl.org
get "$E/lookup/id/ENSG00000165983?expand=1;content-type=application/json" "$D/ensembl/PTER_gene.json"
get "$E/lookup/id/ENSG00000165985?expand=1;content-type=application/json" "$D/ensembl/C1QL3_gene.json"
get "$E/sequence/region/human/10:15000001..18000000:1?content-type=text/x-fasta" "$D/ensembl/chr10_15000001_18000000.fa"

# ---------------------------------------------------------------- GTEx portal API v2 (GTEx v11 medians)
G=https://gtexportal.org/api/v2
get "$G/dataset/collapsedGeneModelExon?gencodeId=ENSG00000165983.15&datasetId=gtex_v11" "$D/gtex/collapsed_v11.json"
get "$G/expression/medianExonExpression?gencodeId=ENSG00000165983.15&datasetId=gtex_v11&itemsPerPage=100000" \
    "$D/gtex/medianExon_v11.json"
get "$G/expression/medianGeneExpression?gencodeId=ENSG00000165983.15&gencodeId=ENSG00000165985.12&datasetId=gtex_v11&itemsPerPage=1000" \
    "$D/gtex/median_gene_v11.json"

# ---------------------------------------------------------------- recount3, GTEx v8 BRAIN project (about 3.3 GB)
R=https://recount-opendata.s3.amazonaws.com/recount3/release/human
get "$R/data_sources/gtex/gene_sums/IN/BRAIN/gtex.gene_sums.BRAIN.G026.gz" "$D/recount3/gtex.gene_sums.BRAIN.G026.gz"
for x in ID RR MM; do
  get "$R/data_sources/gtex/junctions/IN/BRAIN/gtex.junctions.BRAIN.ALL.$x.gz" "$D/recount3/gtex.junctions.BRAIN.ALL.$x.gz"
done
get "$R/data_sources/gtex/metadata/IN/BRAIN/gtex.gtex.BRAIN.MD.gz" "$D/recount3/gtex.gtex.BRAIN.MD.gz"
get "$R/annotations/gene_sums/human.gene_sums.G026.gtf.gz" "$D/recount3/human.gene_sums.G026.gtf.gz"

# ---------------------------------------------------------------- ENCODE long-read RNA-seq: region of each GRCh38 BAM
# For each library in inputs/longread_libraries.tsv the full alignment BAM (0.1 to 15 GB) is streamed from ENCODE and
# only records overlapping chr10:15,000,000-18,000,000 are kept, then sorted and indexed (fetch_longread_region.py).
tail -n +2 $A/inputs/longread_libraries.tsv | while IFS=$'\t' read -r set exp tissue file platform; do
  url="https://www.encodeproject.org/files/$file/@@download/$file.bam"
  if [ "$CHECK_ONLY" = "1" ]; then get "$url" ""; continue; fi
  if [ -s "$D/lr/$file.region.bam.bai" ]; then echo "have $D/lr/$file.region.bam"; continue; fi
  mkdir -p "$D/lr"
  echo "stream $url"
  set +o pipefail
  curl -sSL -A "$UA" --retry 5 --retry-delay 10 "$url" | "$PY" $A/fetch_longread_region.py "$D/lr/$file.unsorted.bam" "$platform"
  rc=("${PIPESTATUS[@]}"); set -o pipefail
  # curl exits with 23 when the extractor stops reading after chr10 in a coordinate-sorted file
  if [ "${rc[1]}" != "0" ]; then echo "extractor failed for $file" >&2; exit 1; fi
  if [ "${rc[0]}" != "0" ] && [ "${rc[0]}" != "23" ]; then echo "curl failed (${rc[0]}) for $file" >&2; exit 1; fi
  samtools sort -o "$D/lr/$file.region.bam" "$D/lr/$file.unsorted.bam"
  samtools index "$D/lr/$file.region.bam"
  rm "$D/lr/$file.unsorted.bam"
done

# ---------------------------------------------------------------- ENCODE stranded short-read signal tracks (bigWig)
# Only the chr10:16,484,000-16,522,000 window of each of the 252 tracks in inputs/encode_short_tracks.tsv is read,
# by HTTP range requests.
CHECK_ONLY=$CHECK_ONLY "$PY" $A/fetch_bigwig_regions.py
# The pool from which the 54 DLPFC experiments come: every released human DLPFC total RNA-seq experiment in the ENCODE
# portal (120 when listed on December 28, 2026; 09_numbers.py counts it and checks that the 54 are among them).
get "https://www.encodeproject.org/search/?type=Experiment&assay_title=total+RNA-seq&biosample_ontology.term_name=dorsolateral+prefrontal+cortex&status=released&replicates.library.biosample.donor.organism.scientific_name=Homo+sapiens&limit=all&field=accession&field=lab.title&field=date_released&format=json" \
    "$D/encode/dlpfc_total_rnaseq_released.json"

# ---------------------------------------------------------------- 10x Genomics "Frozen human healthy brain tissue (3k)"
X=https://cf.10xgenomics.com/samples/cell-arc/1.0.0/human_brain_3k
get "$X/human_brain_3k_filtered_feature_bc_matrix.h5" "$D/tenx/human_brain_3k_filtered_feature_bc_matrix.h5"
get "$X/human_brain_3k_gex_possorted_bam.bam.bai" "$D/tenx/human_brain_3k_gex_possorted_bam.bam.bai"
if [ "$CHECK_ONLY" = "1" ]; then get "$X/human_brain_3k_gex_possorted_bam.bam" "";
elif [ -s "$D/tenx/human_brain_3k_gex_chr10_pter.bam.bai" ]; then echo "have $D/tenx/human_brain_3k_gex_chr10_pter.bam";
else "$PY" $A/fetch_tenx_region.py "$D/tenx/human_brain_3k_gex_possorted_bam.bam.bai" "$D/tenx/human_brain_3k_gex_chr10_pter.bam"; fi

# ---------------------------------------------------------------- SEA-AD dorsolateral prefrontal cortex, 5 donors (about 3 GB)
# The first five donor objects in alphabetical order of the bucket listing.
S3=https://sea-ad-single-cell-profiling.s3.amazonaws.com/PFC/RNAseq/donors_objects
for donor in H19.33.004 H20.33.001 H20.33.002 H20.33.004 H20.33.005; do
  f=${donor}_SEAAD_DFC_RNAseq_final-nuclei.2026-06-22.h5ad
  get "$S3/$f" "$D/seaad/$f"
done

# ---------------------------------------------------------------- protein: Human Protein Atlas and ProteomicsDB
get "https://www.proteinatlas.org/ENSG00000165983.json" "$D/hpa/PTER.json"
get "https://www.proteinatlas.org/ENSG00000165983.xml" "$D/hpa/PTER.xml"
P="https://www.proteomicsdb.org/proteomicsdb/logic/api/proteinexpression.xsodata/InputParams(PROTEINFILTER='Q96BW5',MS_LEVEL=1,TISSUE_ID_SELECTION='',TISSUE_CATEGORY_SELECTION='tissue;fluid',SCOPE_SELECTION=1,GROUP_BY_TISSUE=1,CALCULATION_METHOD=0,EXP_ID=-1)/Results?\$select=UNIQUE_IDENTIFIER,TISSUE_ID,TISSUE_NAME,TISSUE_SAP_SYNONYM,SAMPLE_ID,SAMPLE_NAME,AFFINITY_PURIFICATION,EXPERIMENT_ID,EXPERIMENT_NAME,EXPERIMENT_SCOPE,EXPERIMENT_SCOPE_NAME,PROJECT_ID,PROJECT_NAME,PROJECT_STATUS,UNNORMALIZED_INTENSITY,NORMALIZED_INTENSITY,MIN_NORMALIZED_INTENSITY,MAX_NORMALIZED_INTENSITY,SAMPLES&\$format=json"
get "$P" "$D/proteomicsdb/Q96BW5.json"

echo "fetch_data.sh done"
