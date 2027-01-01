#!/usr/bin/env bash
# Download the public inputs of analysis/parabiosis-chip-layout (run from the repository root).
#
# Destination: ${BB_DATA:-data}/parabiosis-chip-layout/{geo,rrbs,meer} (see shared/paths.py). Files that already exist
# and are non-empty (or links to cached copies) are kept, so a second run downloads nothing. All files are open access.
#
#   geo/GSE224361_*   parabiosis methylation arrays (HorvathMammalMethylChip40): series matrix (groups, mouse IDs,
#                     ages, IDAT names with BeadChip IDs) and normalized beta values
#   geo/GSE223748_*   Mammalian Methylation Consortium arrays (series matrix and normalized betas, 4.5 GB); the mouse
#                     livers train the array clocks
#   geo/GSE224442_*   same-mouse liver RRBS: series matrix (mouse IDs, ages, file names with sequencing lanes)
#   rrbs/GSM*.cov.gz  Bismark coverage files of the 46 liver RRBS samples (URLs from the GSE224442 series matrix)
#   meer/elife-40675-supp3-v2.xlsx   Meer et al. 2018 RRBS clocks (whole-lifespan, young-age, blood, liver)
#
#   bash analysis/parabiosis-chip-layout/fetch_data.sh               # download what is missing (about 6 GB)
#   CHECK_ONLY=1 bash analysis/parabiosis-chip-layout/fetch_data.sh  # only check that every source answers
set -euo pipefail
DATA="${BB_DATA:-data}"
D="$DATA/parabiosis-chip-layout"
CHECK_ONLY="${CHECK_ONLY:-0}"
mkdir -p "$D"/{geo,rrbs,meer}

get() {  # get URL DEST
  local url="$1" dest="$2" code
  if [ "$CHECK_ONLY" = "1" ]; then
    code=$(curl -sL --retry 3 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; return 1 ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  echo "get  $url -> $dest"
  curl -fsSL --retry 8 --retry-delay 15 --retry-all-errors --max-time 14400 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

GEO=https://ftp.ncbi.nlm.nih.gov/geo/series
get "$GEO/GSE224nnn/GSE224361/matrix/GSE224361_series_matrix.txt.gz" "$D/geo/GSE224361_series_matrix.txt.gz"
get "$GEO/GSE224nnn/GSE224361/suppl/GSE224361_ParabiosisGEObeta_updated.csv.gz" "$D/geo/GSE224361_ParabiosisGEObeta_updated.csv.gz"
get "$GEO/GSE223nnn/GSE223748/matrix/GSE223748_series_matrix.txt.gz" "$D/geo/GSE223748_series_matrix.txt.gz"
get "$GEO/GSE223nnn/GSE223748/suppl/GSE223748_datBetaNormalized.csv.gz" "$D/geo/GSE223748_datBetaNormalized.csv.gz"
get "$GEO/GSE224nnn/GSE224442/matrix/GSE224442_series_matrix.txt.gz" "$D/geo/GSE224442_series_matrix.txt.gz"
get "https://cdn.elifesciences.org/articles/40675/elife-40675-supp3-v2.xlsx" "$D/meer/elife-40675-supp3-v2.xlsx"

# RRBS coverage files: one per liver sample, listed in the GSE224442 series matrix (ftp:// links served over https).
SM="$D/geo/GSE224442_series_matrix.txt.gz"
if [ ! -s "$SM" ]; then
  [ "$CHECK_ONLY" = "1" ] || { echo "missing $SM" >&2; exit 1; }
  SM=$(mktemp); curl -fsSL "$GEO/GSE224nnn/GSE224442/matrix/GSE224442_series_matrix.txt.gz" -o "$SM"
fi
urls=$(${BB_PYTHON:-python3} - "$SM" <<'PY'
import gzip, sys
rows = {}
for line in gzip.open(sys.argv[1], "rt"):
    if line.startswith("!series_matrix_table_begin"):
        break
    p = [x.strip('"') for x in line.rstrip("\n").split("\t")]
    if p[0] == "!Sample_characteristics_ch1" and len(p) > 1 and p[1].startswith("tissue:"):
        rows["tissue"] = p[1:]
    if p[0] == "!Sample_supplementary_file_1":
        rows["file"] = p[1:]
for t, f in zip(rows["tissue"], rows["file"]):
    if t == "tissue: liver" and f.endswith("bismark.cov.gz"):
        print(f.replace("ftp://", "https://", 1))
PY
)
n=$(echo "$urls" | grep -c . || true)
[ "$n" -eq 46 ] || { echo "expected 46 RRBS coverage files, found $n" >&2; exit 1; }
for u in $urls; do
  if [ "$CHECK_ONLY" = "1" ] && [ "$u" != "$(echo "$urls" | head -1)" ]; then continue; fi   # check one file only
  get "$u" "$D/rrbs/$(basename "$u")"
done
