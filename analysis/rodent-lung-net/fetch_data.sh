#!/usr/bin/env bash
# Download every public input of the rodent-lung-net analysis. Run from the repository root:
#   bash analysis/rodent-lung-net/fetch_data.sh                 # download what is missing (about 40 GB)
#   CHECK_ONLY=1 bash analysis/rodent-lung-net/fetch_data.sh    # only check that every URL answers
# Files land under ${BB_DATA:-data}/rodent-lung-net/. Existing non-empty files are kept, so a second run downloads
# nothing. All inputs are open access (no login or data access agreement).
#
# Local copies: if CXG_SNAPSHOT points to a directory of CELLxGENE h5ads named <dataset_id>.h5ad (our cluster keeps
# copies at /common_datasets/external/references/cellxgene, used by default when it exists), a copy is linked instead
# of downloaded only when its byte count equals that of the public Census file (listed below); otherwise the public
# file is downloaded. Our local Human Lung Cell Atlas copy (9f222629) is 96,090 bytes smaller than the public file, so
# the public file (S3 ETag 450e08571e8f5e96240d5fd2a5e683d3-2598) is downloaded for it, and the analysis reads the
# public file. The two files hold the same cells, genes, and counts and differ only in the is_primary_data flag, which
# the analysis does not read; step 01 builds results/groups_hlca.tsv identically from either.
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/rodent-lung-net"
CHECK_ONLY="${CHECK_ONLY:-0}"
DEFAULT_CXG=/common_datasets/external/references/cellxgene
if [ -z "${CXG_SNAPSHOT+x}" ] && [ -d "$DEFAULT_CXG" ]; then CXG_SNAPSHOT="$DEFAULT_CXG"; fi
CXG_SNAPSHOT="${CXG_SNAPSHOT:-}"
mkdir -p "$DL"/{cellxgene,raredon}

get() {  # get URL DEST [LOCAL_COPY] [SIZE]  (LOCAL_COPY is linked only if its byte count is SIZE)
  local url="$1" dest="$2" local_copy="${3:-}" size="${4:-}"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; exit 1 ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then return 0; fi
  if [ -n "$local_copy" ] && [ -s "$local_copy" ]; then
    if [ -n "$size" ] && [ "$(stat -L -c %s "$local_copy")" = "$size" ]; then
      ln -s "$(readlink -f "$local_copy")" "$dest"
      return 0
    fi
    echo "local copy $local_copy is not the public file (byte count differs); downloading"
  fi
  echo "get  $url -> $dest"
  curl -fsSL --retry 8 --retry-delay 15 --retry-all-errors -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# --- CELLxGENE Census release 2023-12-15, source h5ads with raw counts (named by dataset id) ---
#   48b37086  Tabula Muris Senis, 10x droplet, all tissues (mouse)
#   98e5ea9f  Tabula Muris Senis, Smart-seq2 (FACS), all tissues (mouse)
#   047d57f2  developmental single-cell atlas of the murine lung (Zepp et al. 2021)
#   53d208b0  Tabula Sapiens, all tissues (human)
#   8c42cfd0  human lung cell atlas, 10x (Travaglini et al. 2020)
#   e04daea4  human lung cell atlas, Smart-seq2 (Travaglini et al. 2020)
#   9f222629  Human Lung Cell Atlas, full (core and extension, 2.28 million cells; Sikkema et al. 2023)
# Each entry is dataset_id:byte count of the public file.
CXG=https://cellxgene-census-public-us-west-2.s3.us-west-2.amazonaws.com/cell-census/2023-12-15/h5ads
for entry in 48b37086-25f7-4ecd-be66-f5bb378e3aea:3656491974 98e5ea9f-16d6-47ec-a529-686e76515e39:2574335918 \
             047d57f2-4d14-45de-aa98-336c6f583750:744074310 53d208b0-2cfd-4366-9866-c3c6114081bc:10023120417 \
             8c42cfd0-0b0a-46d5-910c-fc833d83c45e:588959280 e04daea4-4412-45b5-989e-76a9be070a89:187201763 \
             9f222629-9e39-47d0-b83f-e08d610c7479:21785570251; do
  id=${entry%%:*}; size=${entry##*:}
  get "$CXG/$id.h5ad" "$DL/cellxgene/$id.h5ad" "${CXG_SNAPSHOT:+$CXG_SNAPSHOT/$id.h5ad}" "$size"
  if [ "$CHECK_ONLY" != "1" ] && [ "$(stat -L -c %s "$DL/cellxgene/$id.h5ad")" != "$size" ]; then
    echo "$DL/cellxgene/$id.h5ad: byte count differs from the public file ($size)" >&2; exit 1
  fi
done

# --- Raredon et al. 2019, adult mouse, rat, pig, and human lungs from one laboratory (10x), GEO GSE133747 ---
# The eight samples below, two per species, are used; the 12 other human samples in the series are not.
GEO=https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM3926nnn
for s in GSM3926539_mMouse GSM3926540_fMouse GSM3926541_mRat GSM3926542_fRat GSM3926543_Pig1 GSM3926544_Pig2 \
         GSM3926545_Hum1 GSM3926546_Hum2; do
  gsm=${s%%_*}
  for f in barcodes.tsv.gz genes.tsv.gz raw.data.mtx.gz; do
    get "$GEO/$gsm/suppl/$s.$f" "$DL/raredon/$s.$f"
  done
done
echo "fetch done"
