#!/usr/bin/env bash
# Download every public input of the btnl9-cultured-brain-endothelium analysis. Run from the repository root:
#   bash analysis/btnl9-cultured-brain-endothelium/fetch_data.sh                 # download what is missing (about 900 MB)
#   CHECK_ONLY=1 bash analysis/btnl9-cultured-brain-endothelium/fetch_data.sh    # only check that every URL answers
# Files land under ${BB_DATA:-data}/btnl9-cultured-brain-endothelium/. Existing non-empty files are kept, so a second
# run downloads nothing. All inputs are open access (no login or data access agreement).
#
# Local copies: LOCAL_COPY may name a directory with the same layout (supp/, walchli2024/, vanlandewijck2018/, geo/);
# files found there are linked instead of downloaded.
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/btnl9-cultured-brain-endothelium"
CHECK_ONLY="${CHECK_ONLY:-0}"
LOCAL_COPY="${LOCAL_COPY:-}"
mkdir -p "$DL"/{supp,walchli2024,vanlandewijck2018,geo}

link_local() {  # link_local SRC DEST: hard link a local copy inside $DATA when possible, else a symbolic link
  local src
  src=$(readlink -f "$1")
  case "$src" in
    "$(readlink -f "$DATA")"/*) ln "$src" "$2" 2>/dev/null || ln -s "$src" "$2" ;;
    *) ln -s "$src" "$2" ;;
  esac
}

get() {  # get URL DEST
  local url="$1" dest="$2" rel
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; exit 1 ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then return 0; fi
  rel="${dest#"$DL"/}"
  if [ -n "$LOCAL_COPY" ] && [ -s "$LOCAL_COPY/$rel" ]; then link_local "$LOCAL_COPY/$rel" "$dest"; return 0; fi
  echo "get  $url -> $dest"
  curl -fsSL --retry 5 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# --- Supplementary tables (PMC open-access bucket) ---
# Kumabe et al. 2025, Fluids and Barriers of the CNS (PMC12124085): human brain microvessel, whole-brain, and cultured
# endothelial proteomes, Additional file 2 (sheet S5, ortholog table with all human, mouse, and monkey samples).
get https://pmc-oa-opendata.s3.amazonaws.com/PMC12124085.1/12987_2025_650_MOESM2_ESM.xlsx \
    "$DL/supp/12987_2025_650_MOESM2_ESM.xlsx"
# Song et al. 2020, Scientific Reports (PMC7378255): laser-captured human and mouse brain microvessel RNA-seq (TPM).
get https://pmc-oa-opendata.s3.amazonaws.com/PMC7378255.1/41598_2020_69096_MOESM2_ESM.xlsx \
    "$DL/supp/41598_2020_69096_MOESM2_ESM.xlsx"

# --- Fresh and cultured human brain endothelial cell RNA-seq (GEO, FPKM tables) ---
# Zhang et al. 2016, Neuron, GSE73721: acutely immunopanned adult human cortex endothelial cells (two donors).
get https://ftp.ncbi.nlm.nih.gov/geo/series/GSE73nnn/GSE73721/suppl/GSE73721_Human_and_mouse_table.csv.gz \
    "$DL/geo/GSE73721_Human_and_mouse_table.csv.gz"
# GSE97575: cultured primary human brain microvascular endothelial cells (HBMEC) and two stem-cell-derived lines.
for s in GSM2572306_HBMEC GSM2572302_D-BMEC1 GSM2572305_UM-BMEC; do
  gsm=${s%%_*}
  get "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM2572nnn/$gsm/suppl/$s.txt.gz" "$DL/geo/$s.txt.gz"
done
get https://ftp.ncbi.nlm.nih.gov/geo/series/GSE97nnn/GSE97575/matrix/GSE97575_series_matrix.txt.gz \
    "$DL/geo/GSE97575_series_matrix.txt.gz"

# --- Walchli et al. 2024, Nature, GEO GSE256493: sorted brain endothelial cells (10x filtered matrices) ---
# The 11 temporal-lobe (control) libraries from 9 patients.
GEOS=https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8101nnn
for s in GSM8101534_Epilepsy_26112018 GSM8101535_Epilepsy_13122018 GSM8101536_temporal_lobe_20190219 \
         GSM8101537_TLE_19_03_2019 GSM8101538_TL_10-10-2019_ECs GSM8101539_TL_27-01-2020_EC \
         GSM8101593_TL_patient9_EC_1 GSM8101594_TL_patient9_EC_2 GSM8101597_TL_patient7_EC \
         GSM8101598_TL_patient10_EC_1 GSM8101599_TL_patient10_EC_2; do
  gsm=${s%%_*}
  for part in barcodes features matrix; do
    ext=tsv.gz; [ "$part" = matrix ] && ext=mtx.gz
    get "$GEOS/$gsm/suppl/${s}_${part}.$ext" "$DL/walchli2024/${s}_${part}.$ext"
  done
done
get https://ftp.ncbi.nlm.nih.gov/geo/series/GSE256nnn/GSE256493/matrix/GSE256493_series_matrix.txt.gz \
    "$DL/walchli2024/GSE256493_series_matrix.txt.gz"

# --- Vanlandewijck et al. 2018, Nature, GEO GSE98816: mouse brain vascular Smart-seq2 read counts ---
get https://ftp.ncbi.nlm.nih.gov/geo/series/GSE98nnn/GSE98816/suppl/GSE98816_Brain_samples_raw_read_counts_matrix.txt.gz \
    "$DL/vanlandewijck2018/GSE98816_Brain_samples_raw_read_counts_matrix.txt.gz"

# download_list.txt: one line per input file with its size in bytes and sha256 (links are followed).
[ "$CHECK_ONLY" = "1" ] || ( cd "$DL" && find . \( -type f -o -type l \) ! -name download_list.txt | sort |
  while read -r f; do printf '%s\t%s\t%s\n' "$f" "$(stat -L -c %s "$f")" "$(sha256sum < "$f" | cut -d' ' -f1)"; done \
  > download_list.txt )
echo "fetch done"
