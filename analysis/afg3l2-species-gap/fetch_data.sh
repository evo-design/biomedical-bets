#!/usr/bin/env bash
# Download every public input used by analysis/afg3l2-species-gap.
#
# Destination: DL = ${BB_DATA:-data}/afg3l2-species-gap. Run from the repository root. Files that already exist and
# are non-empty are kept. All inputs are open access (about 2 GB, most of it the human BioGRID ORCS archive).
#
#   bash analysis/afg3l2-species-gap/fetch_data.sh                # download what is missing
#   CHECK_ONLY=1 bash analysis/afg3l2-species-gap/fetch_data.sh   # only check that every URL answers
#
#   depmap/   DepMap Public 24Q4 (figshare 27993248): gene effect (Chronos), dependency probability, model table,
#             Achilles common-essential and nonessential control genes, inferred common essentials
#   sanger/   Sanger Project Score BAGEL Bayes factors (02a_BayesianFactors.tsv, Behan et al. 2019)
#   orcs/     BioGRID ORCS 2.0.19 screen archives for mouse, human, and African green monkey (the screens used are
#             extracted by compute.sbatch)
#   mgi/      MGI HOM_MouseHumanSequence.rpt (mouse-human homology classes)
#   hart/     Hart et al. 2017 core-essential (CEGv2) and nonessential (NEGv1) reference genes (BAGEL repository)
#   protein/  RefSeq proteins: mouse Afg3l1 NP_473411.2, mouse Afg3l2 NP_081406.1, human AFG3L2 NP_006787.2
#   PUBLIC/hg38/hg38.fa  UCSC hg38 (shared with other analyses)
#
# Local copies: if TC_DATA points at a folder that holds the same public files in the layout below, files of the
# expected size are linked instead of downloaded. MGI publishes only its current HOM report; the analysis used the
# copy of December 21, 2026, whose uncompressed sha256 is checked below (a mismatch prints a warning).
set -euo pipefail

DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/afg3l2-species-gap"
CHECK_ONLY="${CHECK_ONLY:-0}"
TC_DATA="${TC_DATA:-/nonexistent}"
mkdir -p "$DL"

get() {  # get URL DEST [LOCAL_COPY [EXPECTED_BYTES]]
  local url="$1" dest="$2" local_copy="${3:-}" bytes="${4:-}"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2 ;; esac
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
  curl -fsSL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  if [ -n "$bytes" ] && [ "$(stat -c %s "$dest.part")" != "$bytes" ]; then
    echo "size mismatch for $url" >&2; exit 1
  fi
  mv "$dest.part" "$dest"
}

# ---------------------------------------------------------------- DepMap Public 24Q4 (figshare 27993248)
FS=https://ndownloader.figshare.com/files
DM="$TC_DATA/depmap_24Q4/raw"
get $FS/51063560 "$DL/depmap/AchillesCommonEssentialControls.csv" "$DM/AchillesCommonEssentialControls.csv" 17015
get $FS/51063566 "$DL/depmap/AchillesNonessentialControls.csv"    "$DM/AchillesNonessentialControls.csv" 11490
get $FS/51064631 "$DL/depmap/CRISPRGeneDependency.csv"            "$DM/CRISPRGeneDependency.csv" 421115594
get $FS/51064667 "$DL/depmap/CRISPRGeneEffect.csv"                "$DM/CRISPRGeneEffect.csv" 428678699
get $FS/51064916 "$DL/depmap/CRISPRInferredCommonEssentials.csv"  "$DM/CRISPRInferredCommonEssentials.csv" 20795
get $FS/51065297 "$DL/depmap/Model.csv"                           "$DM/Model.csv" 645696

# ---------------------------------------------------------------- Sanger Project Score (Behan et al. 2019)
SP="$TC_DATA/sanger_projectscore_2019/raw/EssentialityMatrices"
if [ "$CHECK_ONLY" = "1" ]; then
  get https://cog.sanger.ac.uk/cmp/download/essentiality_matrices.zip "$DL/sanger/essentiality_matrices.zip"
elif [ ! -s "$DL/sanger/02a_BayesianFactors.tsv" ]; then
  mkdir -p "$DL/sanger"
  if [ -s "$SP/02a_BayesianFactors.tsv" ]; then
    ln -sf "$(readlink -f "$SP/02a_BayesianFactors.tsv")" "$DL/sanger/02a_BayesianFactors.tsv"
  else
    get https://cog.sanger.ac.uk/cmp/download/essentiality_matrices.zip "$DL/sanger/essentiality_matrices.zip"
    (cd "$DL/sanger" && unzip -o -j essentiality_matrices.zip '*02a_BayesianFactors.tsv')
  fi
fi

# ---------------------------------------------------------------- BioGRID ORCS 2.0.19 screen archives
ORCS=https://downloads.thebiogrid.org/Download/BioGRID-ORCS/Release-Archive/BIOGRID-ORCS-2.0.19
for sp_bytes in mus_musculus:66905546 homo_sapiens:928996255 chlorocebus_sabaeus:4007324; do
  sp=${sp_bytes%%:*}; bytes=${sp_bytes##*:}
  f=BIOGRID-ORCS-ALL-$sp-2.0.19.screens.tar.gz
  get "$ORCS/$f" "$DL/orcs/$f" "$TC_DATA/biogrid_orcs_2.0.19/$f" "$bytes"
done

# ---------------------------------------------------------------- MGI mouse-human homology classes
if [ "$CHECK_ONLY" = "1" ]; then
  get https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt "$DL/mgi/HOM_MouseHumanSequence.rpt.gz"
elif [ ! -s "$DL/mgi/HOM_MouseHumanSequence.rpt.gz" ]; then
  mkdir -p "$DL/mgi"
  if [ -s "$TC_DATA/mgi_hom_20261221/HOM_MouseHumanSequence.rpt.gz" ]; then
    ln -s "$(readlink -f "$TC_DATA/mgi_hom_20261221/HOM_MouseHumanSequence.rpt.gz")" "$DL/mgi/HOM_MouseHumanSequence.rpt.gz"
  else
    curl -fsSL --retry 3 https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt | gzip -n > "$DL/mgi/HOM_MouseHumanSequence.rpt.gz"
  fi
fi
# The copy of December 21, 2026 (15,099,058 bytes uncompressed) has this sha256. MGI replaces the report over time, so
# a newer copy can change the one-to-one universe, the gap ranks, and gene symbols; say so loudly.
MGI_SHA256=f824a9b19408052b1f02fc0869e858e51979f1c7b787ffa9085996ae78c424b3
if [ "$CHECK_ONLY" != "1" ]; then
  got=$(gzip -dc "$DL/mgi/HOM_MouseHumanSequence.rpt.gz" | sha256sum | cut -d' ' -f1)
  if [ "$got" != "$MGI_SHA256" ]; then
    echo "WARNING: $DL/mgi/HOM_MouseHumanSequence.rpt.gz differs from the December 21, 2026 copy used for the page" >&2
    echo "         (sha256 $got, expected $MGI_SHA256); homology-based numbers may differ" >&2
  fi
fi

# ---------------------------------------------------------------- Hart et al. 2017 reference genes (pinned commit)
BAGEL=https://raw.githubusercontent.com/hart-lab/bagel/c6af2172f7cdec2344cccca9e5ae5eae79b2703a
get "$BAGEL/CEGv2.txt" "$DL/hart/CEGv2.txt"
get "$BAGEL/NEGv1.txt" "$DL/hart/NEGv1.txt"

# ---------------------------------------------------------------- RefSeq proteins (NCBI E-utilities)
EU="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&rettype=fasta&retmode=text&id"
get "$EU=NP_473411.2" "$DL/protein/mm_Afg3l1.fa"
get "$EU=NP_081406.1" "$DL/protein/mm_Afg3l2.fa"
get "$EU=NP_006787.2" "$DL/protein/hs_AFG3L2.fa"

# ---------------------------------------------------------------- hg38 (UCSC)
if [ "$CHECK_ONLY" = "1" ]; then
  get https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz "$PUB/hg38/hg38.fa.gz"
elif [ ! -s "$PUB/hg38/hg38.fa" ]; then
  mkdir -p "$PUB/hg38"
  curl -fsSL --retry 3 https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz | gunzip > "$PUB/hg38/hg38.fa.part"
  mv "$PUB/hg38/hg38.fa.part" "$PUB/hg38/hg38.fa"
fi
echo "fetch_data.sh: inputs present in $DL"
