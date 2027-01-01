#!/usr/bin/env bash
# Download the public source data workbook for analysis/bcma-antiviral-titers.
#
# Destination follows shared/paths.py: ${BB_DATA:-data}/bcma-antiviral-titers/
# Run from the repository root:
#   bash analysis/bcma-antiviral-titers/fetch_data.sh
#
# Source:
#   Ozog et al. 2026, Nature Communications (DOI 10.1038/s41467-026-71473-1, PMC13234265),
#   Source Data workbook 41467_2026_71473_MOESM4_ESM.xlsx (individual-patient longitudinal
#   antibody titers in sheet FigS11a_l and cohort seroprotection summaries in FigS7a_l).
#   Existing non-empty files are kept so reruns do not re-download.
set -euo pipefail
DEST="${BB_DATA:-data}/bcma-antiviral-titers"
FILE="$DEST/41467_2026_71473_MOESM4_ESM.xlsx"
EXPECTED_MD5="48aa2a0ae02ef5f7cd74fbe78bfb797c"
mkdir -p "$DEST"

if [ ! -s "$FILE" ]; then
  URL_SPRINGER="https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-71473-1/MediaObjects/41467_2026_71473_MOESM4_ESM.xlsx"
  URL_PMC="https://pmc.ncbi.nlm.nih.gov/articles/instance/13234265/bin/41467_2026_71473_MOESM4_ESM.xlsx"
  echo "fetch: $URL_SPRINGER"
  if ! curl -fsSL -A "Mozilla/5.0" --retry 5 --retry-delay 10 -o "$FILE.part" "$URL_SPRINGER"; then
    echo "fallback fetch: $URL_PMC"
    curl -fsSL -A "Mozilla/5.0" --retry 5 --retry-delay 10 -o "$FILE.part" "$URL_PMC"
  fi
  mv "$FILE.part" "$FILE"
fi

GOT_MD5=$(md5sum "$FILE" | cut -d' ' -f1)
if [ "$GOT_MD5" != "$EXPECTED_MD5" ]; then
  echo "ERROR: $FILE has md5 $GOT_MD5, expected $EXPECTED_MD5" >&2
  exit 1
fi
echo "fetch_data.sh: ok ($FILE)"
