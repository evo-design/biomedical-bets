#!/usr/bin/env bash
# Download the public files used by analysis/ntrk2-islet-reversal.
#
# Destination: DL = ${BB_DATA:-data}/ntrk2-islet-reversal/dl. Run from the repository root. Files that already exist and
# are non-empty (or symbolic links to a local copy of the same public file) are skipped, so a second run downloads
# nothing. All inputs are open access (about 0.9 GB). The CZ CELLxGENE Census pull is not here: it is step
# 00_census_pull.py, run through SLURM by run_all.sh and cached in ${BB_DATA:-data}/ntrk2-islet-reversal/census/.
#
#   bash analysis/ntrk2-islet-reversal/fetch_data.sh                # download what is missing
#   CHECK_ONLY=1 bash analysis/ntrk2-islet-reversal/fetch_data.sh   # only check that every URL answers
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/ntrk2-islet-reversal/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
UA="Mozilla/5.0 (compatible; generic-research-client/1.0)"
GEO=https://ftp.ncbi.nlm.nih.gov/geo
CXG=https://datasets.cellxgene.cziscience.com

get() {  # get URL DEST [EXPECTED_BYTES]
  local url="$1" dest="$2" bytes="${3:-}"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL -A "$UA" --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; exit 1 ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fL -A "$UA" --retry 4 --retry-delay 10 -o "$dest.part" "$url"
  if [ -n "$bytes" ] && [ "$(stat -c %s "$dest.part")" != "$bytes" ]; then
    echo "size mismatch for $url" >&2; exit 1
  fi
  mv "$dest.part" "$dest"
}

# ---------------------------------------------------------------- CZ CELLxGENE Discover (raw counts in raw/X)
# Human Pancreas Analysis Program islets (Fasolino et al. 2022), collection 51544e44-293b-4c2b-8c26-560678423380,
# dataset 37b21763-7f0f-41ae-9001-60bad6e2841d (65,266 cells; donors without diabetes, with autoantibodies, or with
# type 1 diabetes).
get "$CXG/b984e7ba-cc0f-4fb4-a18d-af7f4aff55a7.h5ad" "$DL/cxg/hpap_b984e7ba-cc0f-4fb4-a18d-af7f4aff55a7.h5ad" 818925065

# ---------------------------------------------------------------- GEO
# Baron et al. 2016 (inDrop; four human donors and two mice): per-sample UMI tables with the authors' cell labels.
if [ "$CHECK_ONLY" = "1" ]; then
  get "$GEO/series/GSE84nnn/GSE84133/suppl/GSE84133_RAW.tar" /dev/null
elif [ ! -f "$DL/geo/GSE84133/.complete" ]; then
  n=$(ls "$DL"/geo/GSE84133/GSM*_umifm_counts.csv.gz 2>/dev/null | wc -l || true)
  if [ "$n" != "6" ]; then
    get "$GEO/series/GSE84nnn/GSE84133/suppl/GSE84133_RAW.tar" "$DL/geo/GSE84133_RAW.tar"
    mkdir -p "$DL/geo/GSE84133"
    tar -xf "$DL/geo/GSE84133_RAW.tar" -C "$DL/geo/GSE84133"
    rm -f "$DL/geo/GSE84133_RAW.tar"
  fi
  for f in "$DL"/geo/GSE84133/GSM*_umifm_counts.csv.gz; do gzip -t "$f"; done
  touch "$DL/geo/GSE84133/.complete"
fi
# Baron et al. 2016 human series matrix (donor age, sex, BMI, and type 2 diabetes status per sample).
get "$GEO/series/GSE84nnn/GSE84133/matrix/GSE84133-GPL16791_series_matrix.txt.gz" \
    "$DL/geo/GSE84133-GPL16791_series_matrix.txt.gz" 3149
# Blodgett et al. 2015: sorted human alpha and beta cells (TPM).
get "$GEO/series/GSE67nnn/GSE67543/suppl/GSE67543_rna.seq.tpm.xlsx" "$DL/geo/GSE67543_rna.seq.tpm.xlsx" 4148788
# Huising lab (DiGruccio et al. 2016): sorted mouse alpha, beta, and delta cells (RPKM).
get "$GEO/series/GSE80nnn/GSE80673/suppl/GSE80673_Huising_mouse_deltaVSbetaVSalpha_STAR_mm10_RPKM.txt.gz" \
    "$DL/geo/GSE80673_Huising_mouse_deltaVSbetaVSalpha_STAR_mm10_RPKM.txt.gz" 1066772

# ---------------------------------------------------------------- MGI mouse-human homology (updated weekly; we used the
# release of December 21, 2026, stored gzipped)
if [ "$CHECK_ONLY" = "1" ]; then
  get "https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt" /dev/null
elif [ ! -s "$DL/mgi/HOM_MouseHumanSequence.rpt.gz" ]; then
  get "https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt" "$DL/mgi/HOM_MouseHumanSequence.rpt"
  gzip -n "$DL/mgi/HOM_MouseHumanSequence.rpt"
fi
# The page uses the MGI release of December 21, 2026; a later weekly release may shift the ortholog counts slightly.
MGI_SHA=c80c911aad8959db304491209beee7b75f722c4334705d02df40b9e075720ef8
if [ "$CHECK_ONLY" != "1" ] && [ "$(sha256sum "$DL/mgi/HOM_MouseHumanSequence.rpt.gz" | cut -d' ' -f1)" != "$MGI_SHA" ]; then
  echo "warning: $DL/mgi/HOM_MouseHumanSequence.rpt.gz is not the December 21, 2026 release used on the page" >&2
fi

echo "fetch_data: done ($DL)"
