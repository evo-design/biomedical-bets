#!/usr/bin/env bash
# Download every public input used by analysis/orion-expression-floor.
#
# Destinations follow shared/paths.py:
#   PUBLIC = ${BB_PUBLIC:-${BB_DATA:-data}/public}       shared public resources
#   DL     = ${BB_DATA:-data}/orion-expression-floor/dl  inputs specific to this bet
# Run from the repository root. Files that already exist and are non-empty are skipped, so local copies of the same
# public files can be placed there first to avoid downloading them again. All inputs are open access.
#
#   bash analysis/orion-expression-floor/fetch_data.sh               # download what is missing (about 4.2 GB)
#   CHECK_ONLY=1 bash analysis/orion-expression-floor/fetch_data.sh  # only check that every URL answers
set -euo pipefail

DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/orion-expression-floor/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then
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

# ------------------------------------------------ PIE release of X-Atlas/Orion (Hugging Face, pinned commit)
# arcinstitute/PIE_x_atlas_orion, commit abfa3da0f3bb98c9df9c90082386ed0c7c9282d3 (last modified 2026-10-22).
# The checksums of the arrays are listed in preprocessed/meta.json and verified by 01_compute.py.
PIE_REV=abfa3da0f3bb98c9df9c90082386ed0c7c9282d3
PIE=https://huggingface.co/datasets/arcinstitute/PIE_x_atlas_orion/resolve/$PIE_REV
for f in meta.json contexts.yaml ctx_ids.npy pert_ids.npy ctrl_means.npy tested.npy fdr.npy lfc_true.npy; do
  get "$PIE/preprocessed/$f" "$PUB/data/perturb_pie/x_atlas_orion/$f"                        # 3.8 GB in total
done
get "$PIE/README.md" "$DL/pie_orion_README.md"                                                 # dataset card

# ------------------------------------------------ X-Atlas/Orion (Huang et al. 2025): dataset card and guide library
get "https://huggingface.co/datasets/Xaira-Therapeutics/X-Atlas-Orion/resolve/53a5bc98d49247bcf967500292575c3d3602de31/README.md" \
    "$DL/orion_README.md"
# figshare+ 10.25452/figshare.plus.29190726 (version 3): guide library, all targeted genes
get "https://ndownloader.figshare.com/files/57368587" "$DL/orion_guide_library.csv"

# ------------------------------------------------ Source code of the knockdown filter (read, not run)
# PIE main at commit e6eae9f (2026-11-19); knockdown.py last changed in commit 5f5f5ed (2026-09-30).
PIE_GIT=https://raw.githubusercontent.com/ArcInstitute/pie/e6eae9f78a05961edd6e090183e3bccb15950e8c
get "$PIE_GIT/src/pie/process/knockdown.py"               "$DL/code/pie_knockdown.py"
get "$PIE_GIT/src/pie/configs/process.yaml"                "$DL/code/pie_process.yaml"
get "$PIE_GIT/src/pie/configs/process/dataset/orion.yaml"  "$DL/code/pie_orion.yaml"
# The other dataset overlays at the same commit (which data sets enable the filter) and the commit history of
# knockdown.py up to that commit (when the filter file was last changed); both are read, not run.
for f in arc_vcc_25 jiang replogle; do
  get "$PIE_GIT/src/pie/configs/process/dataset/$f.yaml"   "$DL/code/pie_$f.yaml"
done
get "https://api.github.com/repos/ArcInstitute/pie/commits?path=src/pie/process/knockdown.py&sha=e6eae9f78a05961edd6e090183e3bccb15950e8c" \
    "$DL/code/pie_knockdown_history.json"
get "https://raw.githubusercontent.com/ArcInstitute/cell-load/v0.10.4/src/cell_load/utils/data_utils.py" \
    "$DL/code/cellload_data_utils_v0.10.4.py"

# ------------------------------------------------ Human Protein Atlas cell-line RNA (consensus nTPM; includes HEK293)
# HPA version 23 archive: rna_celline.tsv dated 2023-05-24 (the versions 24 and 25 sites serve a zip with the same size,
# local header, and central directory, including the CRC-32 of rna_celline.tsv). The sha256 is that of the copy used.
HPA_SHA256=e5b11779308c2720cfe89d9cb19932ad4c0c3fea0fa37e8c61a14d501995852a
get "https://v23.proteinatlas.org/download/rna_celline.tsv.zip" "$DL/hpa/rna_celline.tsv.zip"  # 0.2 GB
if [ "$CHECK_ONLY" != "1" ]; then
  echo "$HPA_SHA256  $DL/hpa/rna_celline.tsv.zip" | sha256sum -c --quiet - || { echo "HPA checksum mismatch" >&2; exit 1; }
fi

# ------------------------------------------------ GENCODE v44 annotation (gene TSS for the neighbour check)
get "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz" \
    "$PUB/raw/gencode_v44_annotation.gtf.gz"

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) did not answer" >&2; exit 1; fi
echo "done"
