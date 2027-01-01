#!/usr/bin/env bash
# Download every public input used by analysis/orcs-decimal-loss.
#
# Destinations follow shared/paths.py:
#   PUBLIC = ${BB_PUBLIC:-${BB_DATA:-data}/public}   shared public resources (the BioGRID-ORCS screen files)
#   DL     = ${BB_DATA:-data}/orcs-decimal-loss/dl   inputs specific to this bet
# Run from the repository root. Files that already exist and are non-empty are skipped, so local copies of the same
# public files can be placed there first. All inputs are open access; none needs a login.
#
#   bash analysis/orcs-decimal-loss/fetch_data.sh               # download what is missing (about 1.1 GB)
#   CHECK_ONLY=1 bash analysis/orcs-decimal-loss/fetch_data.sh  # only check that every URL answers
set -euo pipefail

DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/orcs-decimal-loss/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0

get() {  # get URL DEST [SHA256]
  local url="$1" dest="$2" sha="${3:-}"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; FAILED=$((FAILED + 1)) ;; esac
    return 0
  fi
  if [ ! -s "$dest" ]; then
    mkdir -p "$(dirname "$dest")"
    echo "get  $url -> $dest"
    curl -fL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
    mv "$dest.part" "$dest"
  else
    echo "have $dest"
  fi
  if [ -n "$sha" ]; then echo "$sha  $dest" | sha256sum -c --quiet; fi
}

# ---------------------------------------------------------------- BioGRID-ORCS release 2.0.19, all human screens
# 2,325 screen files and the index (0.93 GB archive, 3.3 GB unpacked). The same archive is served as
# Latest-Release/BIOGRID-ORCS-ALL-homo_sapiens-LATEST.screens.tar.gz while 2.0.19 is the current release.
ORCS_DIR="$PUB/data/biogrid_orcs"
ORCS_TGZ_URL="https://downloads.thebiogrid.org/Download/BioGRID-ORCS/Release-Archive/BIOGRID-ORCS-2.0.19/BIOGRID-ORCS-ALL-homo_sapiens-2.0.19.screens.tar.gz"
if [ "$CHECK_ONLY" = "1" ]; then
  get "$ORCS_TGZ_URL" "$ORCS_DIR/BIOGRID-ORCS-ALL-homo_sapiens-2.0.19.screens.tar.gz"
elif [ -s "$ORCS_DIR/screens/BIOGRID-ORCS-SCREEN_INDEX-2.0.19.index.tab.txt" ]; then
  echo "have $ORCS_DIR/screens (release 2.0.19)"
else
  get "$ORCS_TGZ_URL" "$ORCS_DIR/BIOGRID-ORCS-ALL-homo_sapiens-2.0.19.screens.tar.gz" \
      104aba53df0616a0d0fe329985b9fce8225b1b993089c7dae26a28683411c815
  mkdir -p "$ORCS_DIR/screens"
  tar -xzf "$ORCS_DIR/BIOGRID-ORCS-ALL-homo_sapiens-2.0.19.screens.tar.gz" -C "$ORCS_DIR/screens"
fi

# ---------------------------------------------------------------- Chen et al. 2024 (source of ORCS 2373)
# The authors' spreadsheet as linked from the ORCS record ("Download Source Supplementary File").
get "https://orcs.thebiogrid.org/uploads/processed/6750aaa112b73/TKO_V3%20screen%20in%20SK-N-DZ.xlsx" \
    "$DL/orcs_source_2373/src.xlsx" ee3b8be0476bedda3d3f2db8bb86e60ad47a688eec2f9ad6a78d0d7f463352e7
# Mendeley Data dhcf8jbhd4: file lists (names and SHA-256) of versions 3 and 4, and the version 4 archive.
for v in 3 4; do
  get "https://data.mendeley.com/public-api/datasets/dhcf8jbhd4/files?folder_id=root&version=$v" "$DL/mendeley/files_v$v.json"
done
get "https://data.mendeley.com/public-api/zip/dhcf8jbhd4/download/4" "$DL/mendeley/dhcf8jbhd4-4.zip"
if [ "$CHECK_ONLY" != "1" ]; then
  if [ ! -s "$DL/mendeley/v4/TKO_library_Figure 1E.csv" ]; then
    unzip -o -j "$DL/mendeley/dhcf8jbhd4-4.zip" "Chen_et_al_Molecular_Cell/TKO_library_Figure 1E.csv" -d "$DL/mendeley/v4"
  fi
  echo "c8c33e14dbf1b0a2bbd80af39b93e8568f7d7909a4a40e325ed2cf932261b3de  $DL/mendeley/v4/TKO_library_Figure 1E.csv" \
    | sha256sum -c --quiet
fi

# ---------------------------------------------------------------- Zhang et al. 2022 (source of ORCS 2139 and 2140)
# Table S1, "MAGeCK results" (Excel 97 workbook, 39 MB), from the journal's supplement server.
get "https://ars.els-cdn.com/content/image/1-s2.0-S2666379122001872-mmc2.xls" "$DL/zhang2022/mmc2.xls" \
    c3b884707c4c8b0083cf221934c2418cf7269bfacc84835fb504bf751534d1ed
# The copy of the same table linked from ORCS records 2139 and 2140 ("Download Source Supplementary File").
get "https://orcs.thebiogrid.org/uploads/processed/65c3b3ce9a626/mmc2%20(2).xls" "$DL/orcs_source_2139/src.xls" \
    586c2fb51ad4eb32aaaac2f475170e089c7072cc80cf21dd8690d3aaa02209f3
# xlrd 2.0.1 (pure Python) reads the Excel 97 file; the pinned wheel is imported directly by 03_sources.py.
get "https://files.pythonhosted.org/packages/a6/0c/c2a72d51fe56e08a08acc85d13013558a2d793028ae7385448a6ccdfae64/xlrd-2.0.1-py2.py3-none-any.whl" \
    "$DL/pylib/xlrd-2.0.1-py2.py3-none-any.whl" 6a33ee89877bd9abc1158129f6e94be74e2679636b8a205b43b85206c3f0bbdd

# ---------------------------------------------------------------- AssayBench (benchmark built from ORCS screens)
# Rows of the "biogrid" configuration for the three screens, through the Hugging Face datasets server. The server
# always serves the current revision of the dataset, so a fresh download first checks that the dataset is still at
# the commit used here (fa2ed41) and stops otherwise.
AB_COMMIT=fa2ed4195d2eea1e5ed570d1a67c21e47650962d
for sid in 2373 2139 2140; do
  url="https://datasets-server.huggingface.co/filter?dataset=Genentech/assaybench&config=biogrid&split=train&where=%22dataset_name%22%3D%27$sid%27&length=5"
  dest="$DL/assaybench/screen_$sid.json"
  if [ "$CHECK_ONLY" = "1" ]; then get "$url" "$dest"; continue; fi
  if [ -s "$dest" ] && grep -q '"num_rows_total"' "$dest"; then echo "have $dest"; continue; fi
  meta=$(curl -sfL --retry 3 --max-time 120 "https://huggingface.co/api/datasets/Genentech/assaybench")
  current=$(printf '%s' "$meta" | "${BB_PYTHON:-python3}" -I -c 'import json, sys; print(json.load(sys.stdin)["sha"])')
  if [ "$current" != "$AB_COMMIT" ]; then
    echo "AssayBench is at commit '${current}', not $AB_COMMIT; its rows may differ from those analyzed" >&2
    exit 1
  fi
  mkdir -p "$DL/assaybench"
  ok=0
  for attempt in 1 2 3 4 5 6; do
    if curl -sfL --max-time 300 -o "$dest.part" "$url" && grep -q '"num_rows_total"' "$dest.part"; then
      mv "$dest.part" "$dest"; ok=1; break
    fi
    echo "AssayBench query for $sid failed (attempt $attempt); retrying in 60 s" >&2
    sleep 60
  done
  [ "$ok" = "1" ] || { echo "could not fetch AssayBench rows for screen $sid" >&2; exit 1; }
done

# ---------------------------------------------------------------- Release and correction check
# Has ORCS released a newer version or corrected the three records? Saved together, once, with the date (UTC) in
# check_date.txt: the Latest-Release listing, the SHA-256 of the current human archive (streamed through sha256sum,
# not stored), and the live record pages of screens 2373, 2139, and 2140. 04b_release_check.py reads them. The saved
# files are kept; delete $DL/release_check/ to repeat the check on a later date.
RC="$DL/release_check"
LISTING_URL="https://downloads.thebiogrid.org/BioGRID-ORCS/Latest-Release/"
LATEST_URL="https://downloads.thebiogrid.org/Download/BioGRID-ORCS/Latest-Release/BIOGRID-ORCS-ALL-homo_sapiens-LATEST.screens.tar.gz"
if [ "$CHECK_ONLY" = "1" ]; then
  get "$LISTING_URL" "$RC/latest_listing.html"
  get "$LATEST_URL" "$RC/latest_human_archive.sha256"
  for sid in 2373 2139 2140; do get "https://orcs.thebiogrid.org/Screen/$sid" "$RC/screen_$sid.html"; done
elif [ -s "$RC/check_date.txt" ]; then
  echo "have $RC (checked $(cat "$RC/check_date.txt"))"
else
  mkdir -p "$RC"
  echo "release check -> $RC"
  curl -fsL --retry 3 --retry-delay 10 -o "$RC/latest_listing.html" "$LISTING_URL"
  rm -f "$RC/latest_human_archive.sha256"
  latest_sha=$(curl -fsL --retry 3 --retry-delay 10 "$LATEST_URL" | sha256sum | cut -d' ' -f1)
  echo "$latest_sha" > "$RC/latest_human_archive.sha256"
  for sid in 2373 2139 2140; do
    curl -fsL --retry 3 --retry-delay 10 -o "$RC/screen_$sid.html" "https://orcs.thebiogrid.org/Screen/$sid"
  done
  date -u +%Y-%m-%d > "$RC/check_date.txt"
fi

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) did not answer" >&2; exit 1; fi
echo "done"
