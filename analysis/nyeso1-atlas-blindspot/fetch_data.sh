#!/usr/bin/env bash
# Download every public input used by analysis/nyeso1-atlas-blindspot.
#
# Destination: DL = ${BB_DATA:-data}/nyeso1-atlas-blindspot. Run from the repository root. Files that already exist and
# are non-empty are skipped. All inputs are open access (no login or data access agreement).
#
#   bash analysis/nyeso1-atlas-blindspot/fetch_data.sh                # download what is missing (about 250 MB)
#   CHECK_ONLY=1 bash analysis/nyeso1-atlas-blindspot/fetch_data.sh   # only check that every URL answers
#
# Local copies: HPA_CACHE (a directory holding the HPA files below under their HPA names) and PUBLIC_CACHE (holding
# gencode_v44_annotation.gtf.gz and hg38.fa) are linked instead of downloaded when the sizes match.
# SAM_DUMP names the sam-dump binary of the NCBI SRA Toolkit (tested with 3.4.1).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/nyeso1-atlas-blindspot"
PUBLIC="${BB_PUBLIC:-$DATA/public}"
CHECK_ONLY="${CHECK_ONLY:-0}"
HPA_CACHE="${HPA_CACHE:-}"
PUBLIC_CACHE="${PUBLIC_CACHE:-}"
SAM_DUMP="${SAM_DUMP:-sam-dump}"
FAILED=0

get() {  # get URL DEST [LOCAL_COPY [EXPECTED_BYTES]]
  local url="$1" dest="$2" local_copy="${3:-}" bytes="${4:-}"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; FAILED=$((FAILED + 1)) ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then return 0; fi
  mkdir -p "$(dirname "$dest")"
  if [ -n "$local_copy" ] && [ -s "$local_copy" ]; then
    if [ -z "$bytes" ] || [ "$(stat -L -c %s "$local_copy")" = "$bytes" ]; then
      ln -s "$(readlink -f "$local_copy")" "$dest"
      return 0
    fi
    echo "local copy $local_copy has an unexpected size; downloading instead" >&2
  fi
  echo "get  $url -> $dest"
  curl -fsSL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  if [ -n "$bytes" ] && [ "$(stat -c %s "$dest.part")" != "$bytes" ]; then
    echo "size mismatch for $url" >&2; exit 1
  fi
  mv "$dest.part" "$dest"
}

# ---------------------------------------------------------------- Human Protein Atlas release 26 (sizes pin the release)
HPA=https://v26.proteinatlas.org/download/tsv
get "$HPA/rna_single_cell_cluster.tsv.zip" "$DL/hpa/rna_single_cell_cluster.tsv.zip" \
    "${HPA_CACHE:+$HPA_CACHE/rna_single_cell_cluster.tsv.zip}" 203123283
get "$HPA/rna_single_cell_type.tsv.zip" "$DL/hpa/rna_single_cell_type.tsv.zip" \
    "${HPA_CACHE:+$HPA_CACHE/rna_single_cell_type.tsv.zip}" 16426358
get "$HPA/rna_tissue_hpa.tsv.zip" "$DL/hpa/rna_tissue_hpa.tsv.zip" \
    "${HPA_CACHE:+$HPA_CACHE/rna_tissue_hpa.tsv.zip}" 6653963
get "$HPA/rna_tissue_gtex.tsv.zip" "$DL/hpa/rna_tissue_gtex.tsv.zip" \
    "${HPA_CACHE:+$HPA_CACHE/rna_tissue_gtex.tsv.zip}" 4641161
get "$HPA/rna_single_cell_datasets.tsv.zip" "$DL/hpa/rna_single_cell_datasets.tsv.zip" \
    "${HPA_CACHE:+$HPA_CACHE/rna_single_cell_datasets.tsv.zip}" 1205

# ---------------------------------------------------------------- Guo et al. 2018 adult testis 10x, GEO GSE112013
get "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE112nnn/GSE112013/suppl/GSE112013_Combined_UMI_table.txt.gz" \
    "$DL/geo/GSE112013_Combined_UMI_table.txt.gz" "" 24811269
get "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE112013&targ=gsm&form=text&view=brief" \
    "$DL/geo/GSE112013_samples.txt"
# SRA run records of the six runs (run -> GEO sample); the ids are the SRA database ids of SRR6860519-SRR6860524
get "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=5252920,5252921,5252922,5252923,5252924,5252925&rettype=runinfo&retmode=text" \
    "$DL/geo/sra_runinfo.csv"

# ---------------------------------------------------------------- HPA single-cell methods page (accessed 2026-12-25)
get "https://www.proteinatlas.org/humanproteome/single+cell/single+cell+type/method/transcriptomics" \
    "$DL/docs/hpa_single_cell_type_method_transcriptomics.html"

# ---------------------------------------------------------------- GTEx v8 testis medians (portal API v2)
GT=https://gtexportal.org/api/v2/expression
IDS="gencodeId=ENSG00000268651.2&gencodeId=ENSG00000184033.13&gencodeId=ENSG00000126890.13&gencodeId=ENSG00000147381.11"
get "$GT/medianGeneExpression?$IDS&tissueSiteDetailId=Testis&datasetId=gtex_v8" "$DL/gtex/median_gene_testis.json"
get "$GT/medianTranscriptExpression?$IDS&tissueSiteDetailId=Testis&datasetId=gtex_v8" \
    "$DL/gtex/median_transcript_testis.json"

# ---------------------------------------------------------------- GENCODE v44 annotation and hg38 genome
get "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz" \
    "$PUBLIC/raw/gencode_v44_annotation.gtf.gz" "${PUBLIC_CACHE:+$PUBLIC_CACHE/gencode_v44_annotation.gtf.gz}"
if [ "$CHECK_ONLY" = "1" ]; then
  get "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz" "$PUBLIC/hg38/hg38.fa.gz"
elif [ ! -s "$PUBLIC/hg38/hg38.fa" ]; then
  mkdir -p "$PUBLIC/hg38"
  if [ -n "$PUBLIC_CACHE" ] && [ -s "$PUBLIC_CACHE/hg38.fa" ]; then
    ln -s "$(readlink -f "$PUBLIC_CACHE/hg38.fa")" "$PUBLIC/hg38/hg38.fa"
  else
    curl -fL --retry 3 "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz" | gunzip > "$PUBLIC/hg38/hg38.fa.part"
    mv "$PUBLIC/hg38/hg38.fa.part" "$PUBLIC/hg38/hg38.fa"
  fi
fi

# ---------------------------------------------------------------- authors' alignments of the six runs (SRA, slices)
# The runs are stored in SRA as the authors' Cell Ranger BAM files (GRCh38, Ensembl chromosome names). sam-dump
# streams only the alignments in five windows: CTAG1A-CTAG1B-CTAG2, MAGEA4, MAGEA3-MAGEA2B-MAGEA2-MAGEA6,
# SSX2-SSX2B and XAGE1A-XAGE1B.
REGIONS=(X:154580000-154660000 X:151912000-151926000 X:152698000-152770000 X:52696000-52791000
         X:52495000-52521000)
for run in SRR6860519 SRR6860520 SRR6860521 SRR6860522 SRR6860523 SRR6860524; do
  dest="$DL/sra/${run}_regions.sam"
  if [ "$CHECK_ONLY" = "1" ]; then
    get "https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/run_new?acc=$run" /dev/null
    continue
  fi
  if [ -s "$dest" ]; then continue; fi
  mkdir -p "$DL/sra"
  args=()
  for r in "${REGIONS[@]}"; do args+=(--aligned-region "$r"); done
  echo "sam-dump $run -> $dest"
  "$SAM_DUMP" "${args[@]}" "$run" > "$dest.part"
  mv "$dest.part" "$dest"
done

if [ "$CHECK_ONLY" = "1" ] && [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "fetch_data.sh: inputs in $DL"
