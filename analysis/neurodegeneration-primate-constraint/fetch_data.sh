#!/usr/bin/env bash
# Download every public input used by analysis/neurodegeneration-primate-constraint (run from the repository root).
#
# Destination: DL = ${BB_DATA:-data}/neurodegeneration-primate-constraint/dl (see shared/paths.py). Files that already
# exist and are non-empty are kept, so a second run downloads nothing. An Open Targets dataset directory may be a
# symbolic link to an existing complete copy of the same release; links are only checked, never written to. If the
# repository's shared public folder (${BB_PUBLIC:-data/public}) holds the phyloP bigWigs, they are hard-linked (or
# symlinked across file systems) instead of downloaded; the URLs below are always the source of record. The analysis
# used copies downloaded on December 25-26, 2026. All inputs are open access (about 23 GB in total).
#
#   bash analysis/neurodegeneration-primate-constraint/fetch_data.sh               # download what is missing
#   CHECK_ONLY=1 bash analysis/neurodegeneration-primate-constraint/fetch_data.sh  # only check that every source answers
#
# Inputs
#   1. Open Targets Platform release 26.12 parquet outputs: study (2 files), credible_set (1), credible_set_variant
#      (20), from http://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output/<dataset>/ (the HTTPS address
#      of the same server was unreachable from our cluster in December 2026; HTTP serves identical files).
#   2. UCSC hg38 phyloP bigWigs of the 447-way Cactus alignment: the mammal-wide track (hg38.phyloP447way.bw) and the
#      primate-subtree track (hg38.phyloP447wayPrimates.bw), checked against UCSC's md5sum.txt.
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/neurodegeneration-primate-constraint/dl"
PUBLIC="${BB_PUBLIC:-$DATA/public}"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0
OTURL="http://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output"
UCSC="https://hgdownload.soe.ucsc.edu/goldenPath/hg38/phyloP447way"
mkdir -p "$DL/bw" "$DL/opentargets_26.12"

check() {  # check URL: a 1-byte range request must answer 200 or 206
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

link() {  # link <local copy> <destination>: hard link, or symlink if on another file system
  ln "$1" "$2" 2>/dev/null || ln -s "$(readlink -f "$1")" "$2"
  echo "link $2 <- $1"
}

get() {  # get URL DEST [local copy] (whole file, resumable)
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  if [ -L "$(dirname "$dest")" ]; then
    echo "ERROR: $dest is missing from a linked copy; remove the link to download afresh" >&2; exit 1
  fi
  if [ -n "${3:-}" ] && [ -s "$3" ]; then link "$3" "$dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --retry 8 --retry-delay 15 --retry-all-errors -C - -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# ------------------------------------------------ 1. Open Targets Platform 26.12 (bulk parquet)
# Release 26.12 is fixed. A dataset that already has all its files is not listed again; otherwise the server
# directory is listed and every missing file is downloaded.
for spec in study:2 credible_set:1 credible_set_variant:20; do
  ds="${spec%%:*}"; n="${spec##*:}"
  if [ "$CHECK_ONLY" = "1" ]; then check "$OTURL/$ds/"; continue; fi
  have=0   # a dataset folder that does not exist yet holds no files
  if [ -d "$DL/opentargets_26.12/$ds" ]; then
    have=$(find -L "$DL/opentargets_26.12/$ds" -maxdepth 1 -name '*.parquet' -size +0 | wc -l)
  fi
  if [ "$have" -lt "$n" ]; then
    listing=$(curl -fsSL --retry 5 --retry-delay 20 --max-time 300 "$OTURL/$ds/")
    files=$(printf '%s\n' "$listing" | { grep -o 'href="[^"/?]*\.parquet"' || true; } | sed 's/^href="//; s/"$//' | sort -u)
    [ -n "$files" ] || { echo "ERROR: no parquet files listed at $OTURL/$ds/" >&2; exit 1; }
    for f in $files; do
      dest="$DL/opentargets_26.12/$ds/$f"
      [ -s "$dest" ] && continue
      get "$OTURL/$ds/$f" "$dest"
    done
    have=$(find -L "$DL/opentargets_26.12/$ds" -maxdepth 1 -name '*.parquet' -size +0 | wc -l)
  fi
  echo "have $DL/opentargets_26.12/$ds ($have of $n parquet files)"
  [ "$have" -ge "$n" ] || { echo "ERROR: $ds incomplete" >&2; exit 1; }
done

# ------------------------------------------------ 2. UCSC 447-way phyloP (mammal-wide and primate subtree)
ZOO="$PUBLIC/data/comp_genomics/zoonomia_447way_phylop"
get "$UCSC/md5sum.txt" "$DL/bw/phyloP447way_md5sum.txt"
for f in hg38.phyloP447way.bw hg38.phyloP447wayPrimates.bw; do
  get "$UCSC/$f" "$DL/bw/$f" "$ZOO/$f"
  if [ "$CHECK_ONLY" != "1" ] && [ ! -s "$DL/bw/$f.md5ok" ]; then
    want=$(awk -v f="$f" '$2==f{print $1}' "$DL/bw/phyloP447way_md5sum.txt")
    have=$(md5sum "$DL/bw/$f" | cut -d' ' -f1)
    [ -n "$want" ] && [ "$want" = "$have" ] || { echo "md5 mismatch for $f ($have vs $want)" >&2; exit 1; }
    echo "$have" > "$DL/bw/$f.md5ok"
  fi
done

if [ "$CHECK_ONLY" = "1" ]; then
  [ "$FAILED" = 0 ] || { echo "$FAILED source(s) did not answer" >&2; exit 1; }
  echo "all sources answer"
fi
echo "fetch_data.sh: done"
