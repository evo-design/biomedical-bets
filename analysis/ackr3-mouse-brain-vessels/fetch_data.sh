#!/usr/bin/env bash
# Download every public input of the ackr3-mouse-brain-vessels analysis. Run from the repository root:
#   bash analysis/ackr3-mouse-brain-vessels/fetch_data.sh                 # download what is missing (about 2.3 GB)
#   CHECK_ONLY=1 bash analysis/ackr3-mouse-brain-vessels/fetch_data.sh    # only check that every URL answers
# Files land under ${BB_DATA:-data}/ackr3-mouse-brain-vessels/. Existing non-empty files are kept, so a second run
# downloads nothing. All inputs are open access (no login or data access agreement).
#
# Local copies: LOCAL_COPY may name a directory with the same layout (supp/, pride/, cellxgene/,
# walchli2024/, vanlandewijck2018/, misc/); files found there are linked instead of downloaded. GEO_CACHE may name a directory laid
# out as geo_GSE256493_walchli2024/mtx/ and geo_GSE98816_GSE99235_vanlandewijck2018/.
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/ackr3-mouse-brain-vessels"
CHECK_ONLY="${CHECK_ONLY:-0}"
LOCAL_COPY="${LOCAL_COPY:-}"
GEO_CACHE="${GEO_CACHE:-}"
mkdir -p "$DL"/{supp,pride,cellxgene,walchli2024,vanlandewijck2018,misc}

link_local() {  # link_local SRC DEST: hard link a local copy inside $DATA when possible, else a symbolic link
  local src
  src=$(readlink -f "$1")
  case "$src" in
    "$(readlink -f "$DATA")"/*) ln "$src" "$2" 2>/dev/null || ln -s "$src" "$2" ;;
    *) ln -s "$src" "$2" ;;
  esac
}

get() {  # get URL DEST [EXTRA_LOCAL_COPY]
  local url="$1" dest="$2" extra="${3:-}" rel
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; exit 1 ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then return 0; fi
  rel="${dest#"$DL"/}"
  if [ -n "$LOCAL_COPY" ] && [ -s "$LOCAL_COPY/$rel" ]; then link_local "$LOCAL_COPY/$rel" "$dest"; return 0; fi
  if [ -n "$extra" ] && [ -s "$extra" ]; then link_local "$extra" "$dest"; return 0; fi
  echo "get  $url -> $dest"
  curl -fsSL --retry 5 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# --- Supplementary tables (PMC open-access bucket) ---
# Kumabe et al. 2025, Fluids and Barriers of the CNS (PMC12124085): human, cynomolgus monkey, and mouse brain
# microvessel and whole-brain proteomes, Additional file 2 (sheets S2 human, S3 mouse, S4 monkey, S5 ortholog table).
get https://pmc-oa-opendata.s3.amazonaws.com/PMC12124085.1/12987_2025_650_MOESM2_ESM.xlsx \
    "$DL/supp/12987_2025_650_MOESM2_ESM.xlsx"
# Song et al. 2020, Scientific Reports (PMC7378255): laser-captured human and mouse brain microvessel RNA-seq (TPM).
get https://pmc-oa-opendata.s3.amazonaws.com/PMC7378255.1/41598_2020_69096_MOESM2_ESM.xlsx \
    "$DL/supp/41598_2020_69096_MOESM2_ESM.xlsx"

# --- PRIDE PXD038483: aged mouse brain microvessel TMT proteome, peptide identifications (mzIdentML) ---
get "https://ftp.ebi.ac.uk/pride-archive/2024/01/PXD038483/Rutkai_110921__Rutkai_110921_SF01_and_17_more.mzid.gz" \
    "$DL/pride/PXD038483.mzid.gz"

# --- CELLxGENE Discover h5ads (raw counts), published dataset versions, saved under short names ---
#   m1_human, m1_marmoset, m1_mouse: Bakken et al. 2021, primary motor cortex non-neuronal nuclei (10x 3' v3)
#   hbca_vascular: Siletti et al. 2023, Human Brain Cell Atlas v1.0, vascular nuclei
#   dlpfc_vascular: Reid et al. 2025, human brain vascular multi-omics, dorsolateral prefrontal cortex
#   tms_brain_nonmyeloid: Tabula Muris Senis 2020, brain non-myeloid cells (FACS, Smart-seq2)
#   ms_white_matter: Jakel et al. 2019, white matter of progressive multiple sclerosis and control donors (10x 3' v2)
CXV=https://datasets.cellxgene.cziscience.com
for row in m1_human:dca77ed0-1f2f-474e-bec7-2f885968c73a m1_marmoset:92a1389d-bb88-4ad0-a09a-70c4727e2f44 \
           m1_mouse:dbeeface-ee53-4a0a-b13d-eac5428e9b6b hbca_vascular:3df231b4-4c8e-4d7b-b854-9c27223d0738 \
           dlpfc_vascular:fd50a30c-3d7e-47c2-9689-fab95ea6f20a \
           tms_brain_nonmyeloid:11554919-8ee5-411b-a088-7be1a7c9a5a6 \
           ms_white_matter:8bbea7c5-c742-4c27-a597-0f1e1383bb48; do
  name=${row%%:*}; ver=${row##*:}
  get "$CXV/$ver.h5ad" "$DL/cellxgene/$name.h5ad"
done

# --- Walchli et al. 2024, Nature, GEO GSE256493: sorted brain endothelial cells (10x filtered matrices) ---
# 11 temporal-lobe libraries from 9 patients and 8 glioblastoma libraries from 8 patients.
GEOS=https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8101nnn
WL="${GEO_CACHE:+$GEO_CACHE/geo_GSE256493_walchli2024/mtx}"
for s in GSM8101534_Epilepsy_26112018 GSM8101535_Epilepsy_13122018 GSM8101536_temporal_lobe_20190219 \
         GSM8101537_TLE_19_03_2019 GSM8101538_TL_10-10-2019_ECs GSM8101539_TL_27-01-2020_EC \
         GSM8101593_TL_patient9_EC_1 GSM8101594_TL_patient9_EC_2 GSM8101597_TL_patient7_EC \
         GSM8101598_TL_patient10_EC_1 GSM8101599_TL_patient10_EC_2 \
         GSM8101549_GBM_28_08_2018 GSM8101550_GBM_07122018 GSM8101551_GBM_15-10-2019_ECs \
         GSM8101552_GBM_EC_19_11_19 GSM8101553_GBM_03-03-2020_sorted_3pr_v3 GSM8101604_GBM_patient6_EC \
         GSM8101605_GBM_patient7_EC GSM8101608_GBM_patient8_EC; do
  gsm=${s%%_*}
  feat=features
  case "$gsm" in GSM8101549|GSM8101608) feat=genes ;; esac
  for part in barcodes $feat matrix; do
    ext=tsv.gz; [ "$part" = matrix ] && ext=mtx.gz
    get "$GEOS/$gsm/suppl/${s}_${part}.$ext" "$DL/walchli2024/${s}_${part}.$ext" "${WL:+$WL/${s}_${part}.$ext}"
  done
done
get https://ftp.ncbi.nlm.nih.gov/geo/series/GSE256nnn/GSE256493/matrix/GSE256493_series_matrix.txt.gz \
    "$DL/walchli2024/GSE256493_series_matrix.txt.gz"

# --- Vanlandewijck et al. 2018, Nature, GEO GSE98816: mouse brain vascular Smart-seq2 read counts ---
get https://ftp.ncbi.nlm.nih.gov/geo/series/GSE98nnn/GSE98816/suppl/GSE98816_Brain_samples_raw_read_counts_matrix.txt.gz \
    "$DL/vanlandewijck2018/GSE98816_Brain_samples_raw_read_counts_matrix.txt.gz" \
    "${GEO_CACHE:+$GEO_CACHE/geo_GSE98816_GSE99235_vanlandewijck2018/GSE98816_Brain_samples_raw_read_counts_matrix.txt.gz}"

# --- MGI mouse-human homology (one-to-one orthologs) ---
get https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt "$DL/misc/HOM_MouseHumanSequence.rpt"
# MGI updates this report in place; warn if the copy differs from the one used for the page (SHA-256 in the README).
MGI_SHA256=f824a9b19408052b1f02fc0869e858e51979f1c7b787ffa9085996ae78c424b3
if [ "$CHECK_ONLY" != "1" ]; then
    got=$(sha256sum "$DL/misc/HOM_MouseHumanSequence.rpt" | cut -d' ' -f1)
    [ "$got" = "$MGI_SHA256" ] || echo "WARNING: HOM_MouseHumanSequence.rpt SHA-256 $got differs from the copy used for the page ($MGI_SHA256); ortholog-based background counts may change" >&2
fi

[ "$CHECK_ONLY" = "1" ] || ( cd "$DL" && find . \( -type f -o -type l \) ! -name download_list.txt | sort > download_list.txt )
echo "fetch done"
