#!/usr/bin/env bash
# Download every public input used by analysis/fignl1-nbn-mouse.
#
# Destination: DL = ${BB_DATA:-data}/fignl1-nbn-mouse. Run from the repository root.
# Existing non-empty files are kept.
#
#   bash analysis/fignl1-nbn-mouse/fetch_data.sh                # download missing files
#   CHECK_ONLY=1 bash analysis/fignl1-nbn-mouse/fetch_data.sh   # check that every URL answers
#
# Inputs:
#   depmap24q4/  DepMap Public 24Q4 (figshare 27993248): Chronos gene effect, dependency probability,
#                model table, somatic mutation matrices, Achilles control genes, Humagne guide map & LFC
#   depmap26q1/  DepMap Public 26Q1 Chronos gene effect (figshare 31660582)
#   nextgen/     DepMap NextGen 2026 organoid vs 2D dependency tests (figshare 29472362)
#   sanger/      Sanger Project Score BAGEL Bayes factors (02a_BayesianFactors.tsv)
#   orcs/        BioGRID ORCS 2.0.19 mouse and human screen archives
#   mgi/         MGI HOM_MouseHumanSequence.rpt (mouse-human homology classes; MGI release of December 21, 2026)
#
# Sanger 02a_BayesianFactors.tsv and the MGI report are checked against MD5 sums. MGI replaces the report in place
# with each release; if the downloaded report no longer matches the December 21, 2026 release used here, the script
# stops. Set ALLOW_NEW_MGI=1 to continue with a newer release (ortholog counts and ranks may then change).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/fignl1-nbn-mouse"
CHECK_ONLY="${CHECK_ONLY:-0}"
ALLOW_NEW_MGI="${ALLOW_NEW_MGI:-0}"
SANGER_02A_MD5=40e1e747950c15a91f596c19886c5ea3   # 02a_BayesianFactors.tsv inside essentiality_matrices.zip
MGI_RPT_MD5=9b6a05f6476d465cae604e35ef98cfe9      # uncompressed HOM_MouseHumanSequence.rpt, December 21, 2026
mkdir -p "$DL"

get() {  # get URL DEST [EXPECTED_BYTES]
  local url="$1" dest="$2" bytes="${3:-}"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2 ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  if [ -n "$bytes" ] && [ "$(stat -c %s "$dest.part")" != "$bytes" ]; then
    echo "size mismatch for $url" >&2; exit 1
  fi
  mv "$dest.part" "$dest"
}

FS=https://ndownloader.figshare.com/files

# DepMap Public 24Q4 (figshare 27993248)
get $FS/51063560 "$DL/depmap24q4/AchillesCommonEssentialControls.csv"        17015
get $FS/51063566 "$DL/depmap24q4/AchillesNonessentialControls.csv"           11490
get $FS/51064631 "$DL/depmap24q4/CRISPRGeneDependency.csv"                   421115594
get $FS/51064667 "$DL/depmap24q4/CRISPRGeneEffect.csv"                       428678699
get $FS/51065297 "$DL/depmap24q4/Model.csv"                                  645696
get $FS/51065747 "$DL/depmap24q4/OmicsSomaticMutationsMatrixDamaging.csv"    147655356
get $FS/51065750 "$DL/depmap24q4/OmicsSomaticMutationsMatrixHotspot.csv"     4210723
get $FS/51065234 "$DL/depmap24q4/HumagneGuideMap.csv"                        5595009
get $FS/51065237 "$DL/depmap24q4/HumagneLogfoldChange.csv"                   49092046
get $FS/51065159 "$DL/depmap24q4/CRISPRScreenMap.csv"                        36443

# DepMap Public 26Q1 Chronos (figshare 31660582)
get $FS/67214582 "$DL/depmap26q1/gene_effect.csv"                            413544937

# DepMap NextGen 2026 (figshare 29472362)
get $FS/64494534 "$DL/nextgen/organoids_vs_2d_gene_dependency_tests_full.csv" 2360446

# Sanger Project Score (Behan et al. 2019)
if [ "$CHECK_ONLY" = "1" ]; then
  get https://cog.sanger.ac.uk/cmp/download/essentiality_matrices.zip "$DL/sanger/essentiality_matrices.zip"
elif [ ! -s "$DL/sanger/02a_BayesianFactors.tsv" ]; then
  mkdir -p "$DL/sanger"
  get https://cog.sanger.ac.uk/cmp/download/essentiality_matrices.zip "$DL/sanger/essentiality_matrices.zip"
  (cd "$DL/sanger" && unzip -o -j essentiality_matrices.zip '*02a_BayesianFactors.tsv')
fi
if [ "$CHECK_ONLY" != "1" ]; then
  got=$(md5sum < "$DL/sanger/02a_BayesianFactors.tsv" | cut -d' ' -f1)
  if [ "$got" != "$SANGER_02A_MD5" ]; then
    echo "MD5 mismatch for Sanger 02a_BayesianFactors.tsv: $got (expected $SANGER_02A_MD5)" >&2; exit 1
  fi
fi

# BioGRID ORCS 2.0.19 screen archives
ORCS=https://downloads.thebiogrid.org/Download/BioGRID-ORCS/Release-Archive/BIOGRID-ORCS-2.0.19
get "$ORCS/BIOGRID-ORCS-ALL-mus_musculus-2.0.19.screens.tar.gz" "$DL/orcs/BIOGRID-ORCS-ALL-mus_musculus-2.0.19.screens.tar.gz" 66905546
get "$ORCS/BIOGRID-ORCS-ALL-homo_sapiens-2.0.19.screens.tar.gz" "$DL/orcs/BIOGRID-ORCS-ALL-homo_sapiens-2.0.19.screens.tar.gz" 928996255

# MGI mouse-human homology classes
if [ "$CHECK_ONLY" = "1" ]; then
  get https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt "$DL/mgi/HOM_MouseHumanSequence.rpt.gz"
elif [ ! -s "$DL/mgi/HOM_MouseHumanSequence.rpt.gz" ]; then
  mkdir -p "$DL/mgi"
  curl -fsSL --retry 3 https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt | gzip -n > "$DL/mgi/HOM_MouseHumanSequence.rpt.gz"
fi
if [ "$CHECK_ONLY" != "1" ]; then
  got=$(gzip -dc "$DL/mgi/HOM_MouseHumanSequence.rpt.gz" | md5sum | cut -d' ' -f1)
  if [ "$got" != "$MGI_RPT_MD5" ]; then
    if [ "$ALLOW_NEW_MGI" = "1" ]; then
      echo "WARNING: MGI report differs from the December 21, 2026 release ($got); continuing with ALLOW_NEW_MGI=1" >&2
    else
      echo "MD5 mismatch for MGI HOM_MouseHumanSequence.rpt: $got (expected $MGI_RPT_MD5, December 21, 2026 release)." >&2
      echo "Set ALLOW_NEW_MGI=1 to continue with the newer release." >&2
      exit 1
    fi
  fi
fi

echo "fetch_data.sh: inputs present in $DL"
