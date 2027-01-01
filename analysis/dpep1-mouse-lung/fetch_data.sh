#!/usr/bin/env bash
# Download every public input of the dpep1-mouse-lung analysis. Run from the repository root:
#   bash analysis/dpep1-mouse-lung/fetch_data.sh                 # download what is missing (about 6 GB)
#   CHECK_ONLY=1 bash analysis/dpep1-mouse-lung/fetch_data.sh    # only check that every URL answers
# Files land under ${BB_DATA:-data}/dpep1-mouse-lung/. Existing non-empty files are kept, so a second run downloads
# nothing. All inputs are open access (no login or data access agreement).
#
# Local copies: if CXG_SNAPSHOT points to a directory of CELLxGENE h5ads named <dataset_id>.h5ad, or BULK_CACHE to a
# directory laid out like ours (see the paths below), files of the expected size are linked instead of downloaded.
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/dpep1-mouse-lung"
CHECK_ONLY="${CHECK_ONLY:-0}"
CXG_SNAPSHOT="${CXG_SNAPSHOT:-}"
BULK_CACHE="${BULK_CACHE:-}"
mkdir -p "$DL"/{cellxgene,tsukui,cm2019,gtex,tms}

get() {  # get URL DEST [LOCAL_COPY [EXPECTED_BYTES]]
  local url="$1" dest="$2" local_copy="${3:-}" bytes="${4:-}"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; exit 1 ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then return 0; fi
  if [ -n "$local_copy" ] && [ -s "$local_copy" ]; then
    if [ -z "$bytes" ] || [ "$(stat -L -c %s "$local_copy")" = "$bytes" ]; then
      ln -s "$(readlink -f "$local_copy")" "$dest"
      return 0
    fi
    echo "local copy $local_copy has an unexpected size; downloading instead" >&2
  fi
  echo "get  $url -> $dest"
  curl -fsSL --retry 5 --retry-delay 10 -o "$dest.part" "$url"
  if [ -n "$bytes" ] && [ "$(stat -c %s "$dest.part")" != "$bytes" ]; then
    echo "size mismatch for $url" >&2; exit 1
  fi
  mv "$dest.part" "$dest"
}

# --- CELLxGENE Discover h5ads (raw counts), as served by the Census release of 2023-12-15 ---
#   8c42cfd0  human lung, Travaglini et al. 2020 (Krasnow Lab Human Lung Cell Atlas, 10x)
#   047d57f2  mouse lung, developmental single-cell atlas of the murine lung (Zepp et al. 2021)
#   574e9f9e  human prostate, Joseph et al. 2021 (all human cells)
#   2a262b59  mouse prostate and urethra, Joseph et al. 2021 (all mouse cells)
CXG=https://cellxgene-census-public-us-west-2.s3.us-west-2.amazonaws.com/cell-census/2023-12-15/h5ads
for pair in 8c42cfd0-0b0a-46d5-910c-fc833d83c45e:588959280 047d57f2-4d14-45de-aa98-336c6f583750:744074310 \
            574e9f9e-f8b4-41ef-bf19-89a9964fd9c7:1304137438 2a262b59-7936-4ecd-b656-248247a0559f:915015752; do
  id=${pair%%:*}; bytes=${pair##*:}
  get "$CXG/$id.h5ad" "$DL/cellxgene/$id.h5ad" "$CXG_SNAPSHOT/$id.h5ad" "$bytes"
done

# --- Tsukui et al. 2020, GEO GSE132771: per-sample 10x count matrices (human lung Lin- and all-cell sorts from normal,
#     IPF, and SSc-ILD lungs; mouse Col1a1-GFP+ and GFP- sorts from untreated and bleomycin-treated lungs) ---
GEO=https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM3891nnn
for s in GSM3891612_Bleo1_GFPp GSM3891613_Bleo2_GFPp GSM3891616_UT1_GFPp GSM3891617_UT2_GFPp GSM3891618_UT1_GFPn \
         GSM3891619_UT2_GFPn GSM3891620_NML1_Lin GSM3891621_NML1_All GSM3891622_NML2_Lin GSM3891623_NML2_All \
         GSM3891624_NML3_Lin GSM3891625_NML3_All GSM3891626_IPF1_Lin GSM3891628_IPF2_Lin GSM3891630_IPF3_Lin \
         GSM3891632_SCD1_Lin GSM3891634_SCD2_Lin; do
  gsm=${s%%_*}
  case "$s" in   # four samples name their gene table "features", the rest "genes"
    GSM3891624_*|GSM3891625_*|GSM3891630_*|GSM3891634_*) feat=features ;;
    *) feat=genes ;;
  esac
  for part in barcodes.tsv.gz "$feat.tsv.gz" matrix.mtx.gz; do
    get "$GEO/$gsm/suppl/${s}_$part" "$DL/tsukui/${s}_$part"
  done
done

# --- Cardoso-Moreira et al. 2019 organ development series (ArrayExpress processed RPKM tables) ---
CMC="$BULK_CACHE/embryo_development/CardosoMoreira2019_EvoDevo_7species"
get https://www.ebi.ac.uk/biostudies/files/E-MTAB-6798/Mouse.RPKM.txt "$DL/cm2019/Mouse.RPKM.txt" \
    "$CMC/E-MTAB-6798_Mouse/Mouse.RPKM.txt" 121114240
get https://www.ebi.ac.uk/biostudies/files/E-MTAB-6811/Rat.RPKM.txt "$DL/cm2019/Rat.RPKM.txt" \
    "$CMC/E-MTAB-6811_Rat/Rat.RPKM.txt" 114583508
get https://www.ebi.ac.uk/biostudies/files/E-MTAB-6813/Rhesus.RPKM.txt "$DL/cm2019/Rhesus.RPKM.txt" \
    "$CMC/E-MTAB-6813_Macaque/Rhesus.RPKM.txt" 57778042
get https://www.ebi.ac.uk/biostudies/files/E-MTAB-6814/Human.RPKM.txt "$DL/cm2019/Human.RPKM.txt" \
    "$CMC/E-MTAB-6814_Human/Human.RPKM.txt" 143055113

# --- GTEx v8: gene TPM of every sample and the sample attributes ---
GT=https://storage.googleapis.com/adult-gtex
get "$GT/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz" \
    "$DL/gtex/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz" \
    "$BULK_CACHE/aging_human/GTEx_v8/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz" 1625807147
get "$GT/annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt" \
    "$DL/gtex/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt" \
    "$BULK_CACHE/aging_human/GTEx_v8/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt" 11512258

# --- Tabula Muris Senis bulk RNA-seq of 17 mouse organs (Schaum et al. 2020, GEO GSE132040): counts and metadata ---
TMS=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE132nnn/GSE132040/suppl
TMC="$BULK_CACHE/aging_animal_comparative/GSE132040_TMS_bulk_17organs"
f=GSE132040_190214_A00111_0269_AHH3J3DSXX_190214_A00111_0270_BHHMFWDSXX.csv.gz
get "$TMS/$f" "$DL/tms/$f" "$TMC/$f" 40106215
get "$TMS/GSE132040_MACA_Bulk_metadata.csv.gz" "$DL/tms/GSE132040_MACA_Bulk_metadata.csv.gz" \
    "$TMC/GSE132040_MACA_Bulk_metadata.csv.gz" 17294
echo "fetch done"
