#!/usr/bin/env bash
# Download every public input used by analysis/gbp1-islet-switch.
#
# Destination: DL = ${BB_DATA:-data}/gbp1-islet-switch. Run from the repository root. Files that already exist and are
# non-empty are skipped, so a second run downloads nothing. All inputs are open access (about 7 GB in total).
#
#   bash analysis/gbp1-islet-switch/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/gbp1-islet-switch/fetch_data.sh   # only check that every URL answers
#
# Local copies (optional): GEO_CACHE is a directory holding single GEO files under their GEO names; TAR_CACHE_<GSE> is a
# directory holding the already extracted members of <GSE>_RAW.tar; CXG_CACHE holds the two CELLxGENE h5ads under the
# names used below; GNOMAD_CACHE holds gnomad.v4.1.constraint_metrics.tsv. Files of the expected size are linked
# instead of downloaded.
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/gbp1-islet-switch"
CHECK_ONLY="${CHECK_ONLY:-0}"
GEO_CACHE="${GEO_CACHE:-}"
CXG_CACHE="${CXG_CACHE:-}"
GNOMAD_CACHE="${GNOMAD_CACHE:-}"
GEO=https://ftp.ncbi.nlm.nih.gov/geo
mkdir -p "$DL"

get() {  # get URL DEST [LOCAL_COPY [EXPECTED_BYTES]]
  local url="$1" dest="$2" local_copy="${3:-}" bytes="${4:-}"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; exit 1 ;; esac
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
  curl -fL --retry 4 --retry-delay 10 -o "$dest.part" "$url"
  if [ -n "$bytes" ] && [ "$(stat -c %s "$dest.part")" != "$bytes" ]; then
    echo "size mismatch for $url" >&2; exit 1
  fi
  mv "$dest.part" "$dest"
}

get_tar() {  # get_tar GSE BYTES : <GSE>_RAW.tar extracted into DL/<GSE>/ (marker file .complete)
  local gse="$1" bytes="$2" sub="${1:0:6}nnn"
  local url="$GEO/series/$sub/$gse/suppl/${gse}_RAW.tar" out="$DL/$gse"
  if [ "$CHECK_ONLY" = "1" ]; then get "$url" /dev/null; return 0; fi
  if [ -f "$out/.complete" ]; then return 0; fi
  mkdir -p "$out"
  local cache_var="TAR_CACHE_$gse"
  local cache="${!cache_var:-}"
  if [ -n "$cache" ] && [ -d "$cache" ]; then
    for f in "$cache"/GSM*.gz; do ln -sf "$(readlink -f "$f")" "$out/$(basename "$f")"; done
  else
    get "$url" "$DL/tar/${gse}_RAW.tar" "" "$bytes"
    tar -xf "$DL/tar/${gse}_RAW.tar" -C "$out"
    rm -f "$DL/tar/${gse}_RAW.tar"
  fi
  for f in "$out"/GSM*.gz; do gzip -t "$f"; done
  touch "$out/.complete"
}

# ---------------------------------------------------------------- Sintov et al. 2022: SC-islet grafts and co-cultures
get_tar GSE200083 614737920
get_tar GSE200084 659128320
for g in GSE200083 GSE200084; do
  get "$GEO/series/GSE200nnn/$g/matrix/${g}_series_matrix.txt.gz" "$DL/geo/${g}_series_matrix.txt.gz" \
      "${GEO_CACHE:+$GEO_CACHE/${g}_series_matrix.txt.gz}"
done

# ---------------------------------------------------------------- bulk islet RNA-seq
get "$GEO/series/GSE310nnn/GSE310965/suppl/GSE310965_Salmon_Batch-Corrected_Normalized_Counts_PIC_and_Vehicle.xlsx" \
    "$DL/geo/GSE310965_Salmon_Batch-Corrected_Normalized_Counts_PIC_and_Vehicle.xlsx" \
    "${GEO_CACHE:+$GEO_CACHE/GSE310965_Salmon_Batch-Corrected_Normalized_Counts_PIC_and_Vehicle.xlsx}" 8131714
get "$GEO/series/GSE205nnn/GSE205853/suppl/GSE205853_Bulk_RNASeq_count.matrix.txt.gz" \
    "$DL/geo/GSE205853_Bulk_RNASeq_count.matrix.txt.gz" "${GEO_CACHE:+$GEO_CACHE/GSE205853_Bulk_RNASeq_count.matrix.txt.gz}" 966660
for f in GSE251911_CYT_RNA-seq_Raw_Count_Matrix.txt.gz GSE251911_ERS_RNA-seq_Raw_Count_Matrix.txt.gz; do
  get "$GEO/series/GSE251nnn/GSE251911/suppl/$f" "$DL/geo/$f" "${GEO_CACHE:+$GEO_CACHE/$f}"
done

# ---------------------------------------------------------------- Maestas et al. 2024 (GSE237448): islets, 48 h treatments
for s in GSM7618316_patient1 GSM7618317_patient2 GSM7618318_Patient3; do
  gsm=${s%%_*}
  for x in barcodes.tsv.gz features.tsv.gz matrix.mtx.gz; do
    get "$GEO/samples/GSM7618nnn/$gsm/suppl/$s.$x" "$DL/GSE237448/$s.$x" "${GEO_CACHE:+$GEO_CACHE/$s.$x}"
  done
done
for s in GSM8144177_Patient4 GSM8144178_Patient5; do
  gsm=${s%%_*}
  for c in DMSO TG BFA IFNG CM IL1B TNFA IL1BIFNG; do
    for x in barcodes.tsv.gz features.tsv.gz matrix.mtx.gz; do
      get "$GEO/samples/GSM8144nnn/$gsm/suppl/${s}${c}_$x" "$DL/GSE237448/${s}${c}_$x" "${GEO_CACHE:+$GEO_CACHE/${s}${c}_$x}"
    done
  done
done

# ---------------------------------------------------------------- GSE274264: islets with poly(I:C) or coxsackievirus B3
get_tar GSE274264 570132480

# ---------------------------------------------------------------- CELLxGENE: HPAP islets (Fasolino 2022) and T2D48 beta cells
get "https://datasets.cellxgene.cziscience.com/b984e7ba-cc0f-4fb4-a18d-af7f4aff55a7.h5ad" "$DL/cxg/fasolino2022_islets.h5ad" \
    "${CXG_CACHE:+$CXG_CACHE/fasolino2022_islets.h5ad}" 818925065
get "https://datasets.cellxgene.cziscience.com/faacd98e-af54-459d-8a7a-74427766bc81.h5ad" "$DL/cxg/t2d48_beta_cells.h5ad" \
    "${CXG_CACHE:+$CXG_CACHE/t2d48_beta_cells.h5ad}" 2477777480

# ---------------------------------------------------------------- gnomAD v4.1 gene constraint
get "https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/constraint/gnomad.v4.1.constraint_metrics.tsv" \
    "$DL/gnomad/gnomad.v4.1.constraint_metrics.tsv" "${GNOMAD_CACHE:+$GNOMAD_CACHE/gnomad.v4.1.constraint_metrics.tsv}" 95546041

echo "fetch_data: done ($DL)"
