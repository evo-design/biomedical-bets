#!/usr/bin/env bash
# Download every public input used by analysis/cfap298-pol2 into DL = ${BB_DATA:-data}/cfap298-pol2/dl.
# Run from the repository root. Files that already exist and are non-empty are kept. All inputs are open access;
# none needs a login or a data access agreement.
#
#   bash analysis/cfap298-pol2/fetch_data.sh               # download what is missing (about 1.2 GB at most)
#   CHECK_ONLY=1 bash analysis/cfap298-pol2/fetch_data.sh  # only check that every URL answers
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/cfap298-pol2/dl"
FS=https://ndownloader.figshare.com/files
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0

check() {
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

get() {  # get URL DEST [MD5]
  local url="$1" dest="$2" md5="${3:-}"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then
    echo "have $dest"
  else
    mkdir -p "$(dirname "$dest")"
    echo "get  $url -> $dest"
    curl -fL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
    mv "$dest.part" "$dest"
  fi
  if [ -n "$md5" ]; then
    local got
    got=$(md5sum "$dest" | cut -d' ' -f1)
    [ "$got" = "$md5" ] || echo "NOTE $dest has md5 $got; the analysis used $md5 (a newer copy?)" >&2
  fi
}

# ------------------------------------------------------------- Sanger Project Score (Behan et al. 2019)
# Read inside the zip: EssentialityMatrices/01_corrected_logFCs.tsv (17,995 genes x 325 lines).
get https://cog.sanger.ac.uk/cmp/download/essentiality_matrices.zip "$DL/projectscore/essentiality_matrices.zip" \
  ed53315f884503cfcc191fc20d02649b                                                  # 0.24 GB

# ------------------------------------------------------------- DepMap Public 26Q1 Chronos gene effect
# figshare article 31660582, file gene_effect.csv (1,208 lines).
get "$FS/67214582" "$DL/depmap_26q1/CRISPRGeneEffect_26Q1.csv" c89e3ec7e2c3682e5c3535172177a1ee      # 0.41 GB

# ------------------------------------------------------------- DepMap 24Q4 model table (figshare article 27993248)
# Maps Project Score cell line names to DepMap model IDs (step 01b).
get "$FS/51065297" "$DL/depmap_24q4/Model.csv" 675210d17675f3517b0ce39a3c274f16                       # 0.6 MB

# ------------------------------------------------------------- DEMETER2 RNAi (McFarland et al. 2018), v6
# figshare article 6025238, file D2_combined_gene_dep_scores.csv.
get "$FS/13515395" "$DL/demeter2/D2_combined_gene_dep_scores.csv" e82566a48993753c20ea5f480f1867ec   # 0.16 GB

# ------------------------------------------------------------- Replogle et al. 2022 K562 Perturb-seq (figshare 20029387)
# Genome-wide CRISPRi screen, pseudobulk profiles z-normalised to non-targeting controls.
get "$FS/35773217" "$DL/replogle2022/K562_gwps_normalized_bulk_01.h5ad" a3dfaa94ea8724217f5ecb1e14a5f0c8 # 0.37 GB

# ------------------------------------------------------------- OpenCell (Cho et al. 2022) protein interactions
get https://opencell.czbiohub.org/data/datasets/opencell-protein-interactions.csv \
  "$DL/opencell/opencell-protein-interactions.csv" ef93a4efa35ed49c41a79b2db617ba91

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) did not answer" >&2; exit 1; fi
echo "done"
