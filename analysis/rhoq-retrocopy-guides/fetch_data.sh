#!/usr/bin/env bash
# Download every public input used by analysis/rhoq-retrocopy-guides.
#
# Destination: DL = ${BB_DATA:-data}/rhoq-retrocopy-guides. Run from the repository root. Files that already exist
# and are non-empty are kept. All inputs are open access.
#
#   bash analysis/rhoq-retrocopy-guides/fetch_data.sh                # download what is missing (about 9 GB)
#   CHECK_ONLY=1 bash analysis/rhoq-retrocopy-guides/fetch_data.sh   # only check that every URL answers
#
#   depmap/     DepMap Public 24Q4 (figshare 27993248): gene effect and dependency, guide maps, guide-level log fold
#               changes of the Avana, KY, and Humagne-CD libraries, screen map, Chronos guide efficacy, common
#               essential and nonessential control genes, inferred common essentials, model table, TP53 calls
#   demeter2/   DEMETER2 v6 combined RNAi gene dependency scores (figshare 6025238)
#   sanger/     Sanger Project Score essentiality matrices (Behan et al. 2019)
#   orcs/       BioGRID ORCS 2.0.19 mouse screens (tarball; the screens used are extracted by 03_gene_level.py)
#   mgi/        MGI HOM_MouseHumanSequence.rpt (mouse-human homology classes)
#   genomes/    GRCm39 (mouse), NHGRI mPanPan1 v2.1 (bonobo), and mPonAbe1 v2.1 (Sumatran orangutan) assemblies from
#               NCBI RefSeq, with assembly reports
#   PUBLIC/hg38/hg38.fa and PUBLIC/raw/gencode_v44_{annotation.gtf,transcripts.fa}.gz (UCSC hg38; GENCODE v44)
#
# Local copies: if TC_DATA points at a folder that holds the same public files in the layout below (CG_DATA for the
# two ape assemblies, MOUSE_FNA for an uncompressed GRCm39 FASTA), files of the expected size are linked instead of
# downloaded. MGI publishes only its current HOM report; the analysis used the
# copy of December 21, 2026 (uncompressed SHA-256 below, MGI_SHA256); a later download is kept but flagged if it differs.
MGI_SHA256=f824a9b19408052b1f02fc0869e858e51979f1c7b787ffa9085996ae78c424b3
set -euo pipefail

DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/rhoq-retrocopy-guides"
CHECK_ONLY="${CHECK_ONLY:-0}"
TC_DATA="${TC_DATA:-/nonexistent}"
CG="${CG_DATA:-/nonexistent}"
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
LF="$TC_DATA/depmap_24Q4_guide_lfc/raw"
get $FS/51063560 "$DL/depmap/AchillesCommonEssentialControls.csv" "$DM/AchillesCommonEssentialControls.csv" 17015
get $FS/51063566 "$DL/depmap/AchillesNonessentialControls.csv"    "$DM/AchillesNonessentialControls.csv" 11490
get $FS/51063575 "$DL/depmap/AvanaGuideMap.csv"                   "$DM/AvanaGuideMap.csv" 15972027
get $FS/51065258 "$DL/depmap/KYGuideMap.csv"                      "$DM/KYGuideMap.csv" 5939867
get $FS/51065234 "$DL/depmap/HumagneGuideMap.csv"                 "$DM/HumagneGuideMap.csv" 5595009
get $FS/51063578 "$DL/depmap/AvanaLogfoldChange.csv"              "$LF/AvanaLogfoldChange.csv" 3400393731
get $FS/51065282 "$DL/depmap/KYLogfoldChange.csv"                 "$LF/KYLogfoldChange.csv" 1591098780
get $FS/51065237 "$DL/depmap/HumagneLogfoldChange.csv"            "$LF/HumagneLogfoldChange.csv" 49092046
get $FS/51065828 "$DL/depmap/ScreenSequenceMap.csv"               "$DM/ScreenSequenceMap.csv" 346653
get $FS/51064631 "$DL/depmap/CRISPRGeneDependency.csv"            "$DM/CRISPRGeneDependency.csv" 421115594
get $FS/51064667 "$DL/depmap/CRISPRGeneEffect.csv"                "$DM/CRISPRGeneEffect.csv" 428678699
get $FS/51064916 "$DL/depmap/CRISPRInferredCommonEssentials.csv"  "$DM/CRISPRInferredCommonEssentials.csv" 20795
get $FS/51064919 "$DL/depmap/CRISPRInferredGuideEfficacy.csv"     "$DM/CRISPRInferredGuideEfficacy.csv" 7721713
get $FS/51065297 "$DL/depmap/Model.csv"                           "$DM/Model.csv" 645696
get $FS/51065747 "$DL/depmap/OmicsSomaticMutationsMatrixDamaging.csv" "$DM/OmicsSomaticMutationsMatrixDamaging.csv" 147655356
get $FS/51065750 "$DL/depmap/OmicsSomaticMutationsMatrixHotspot.csv"  "$DM/OmicsSomaticMutationsMatrixHotspot.csv" 4210723

# ---------------------------------------------------------------- DEMETER2 v6 (McFarland et al. 2018; figshare 6025238)
get $FS/13515395 "$DL/demeter2/D2_combined_gene_dep_scores.csv" "$TC_DATA/demeter2_rnai_v6/raw/D2_combined_gene_dep_scores.csv" 160616970

# ---------------------------------------------------------------- Sanger Project Score (Behan et al. 2019)
SP="$TC_DATA/sanger_projectscore_2019/raw/EssentialityMatrices"
if [ "$CHECK_ONLY" = "1" ]; then
  get https://cog.sanger.ac.uk/cmp/download/essentiality_matrices.zip "$DL/sanger/essentiality_matrices.zip"
elif [ ! -s "$DL/sanger/04_binaryDepScores.tsv" ] || [ ! -s "$DL/sanger/02a_BayesianFactors.tsv" ]; then
  mkdir -p "$DL/sanger"
  if [ -s "$SP/04_binaryDepScores.tsv" ] && [ -s "$SP/02a_BayesianFactors.tsv" ]; then
    ln -sf "$(readlink -f "$SP/04_binaryDepScores.tsv")" "$DL/sanger/04_binaryDepScores.tsv"
    ln -sf "$(readlink -f "$SP/02a_BayesianFactors.tsv")" "$DL/sanger/02a_BayesianFactors.tsv"
  else
    get https://cog.sanger.ac.uk/cmp/download/essentiality_matrices.zip "$DL/sanger/essentiality_matrices.zip"
    (cd "$DL/sanger" && unzip -o -j essentiality_matrices.zip '*04_binaryDepScores.tsv' '*02a_BayesianFactors.tsv')
  fi
fi

# ---------------------------------------------------------------- BioGRID ORCS 2.0.19 (mouse) and MGI homology
get https://downloads.thebiogrid.org/Download/BioGRID-ORCS/Release-Archive/BIOGRID-ORCS-2.0.19/BIOGRID-ORCS-ALL-mus_musculus-2.0.19.screens.tar.gz \
    "$DL/orcs/BIOGRID-ORCS-ALL-mus_musculus-2.0.19.screens.tar.gz" "$TC_DATA/biogrid_orcs_2.0.19/BIOGRID-ORCS-ALL-mus_musculus-2.0.19.screens.tar.gz" 66905546
if [ "$CHECK_ONLY" = "1" ]; then
  get https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt "$DL/mgi/HOM_MouseHumanSequence.rpt.gz"
elif [ ! -s "$DL/mgi/HOM_MouseHumanSequence.rpt.gz" ]; then
  mkdir -p "$DL/mgi"
  if [ -s "$TC_DATA/mgi_hom_20261221/HOM_MouseHumanSequence.rpt.gz" ]; then
    ln -s "$(readlink -f "$TC_DATA/mgi_hom_20261221/HOM_MouseHumanSequence.rpt.gz")" "$DL/mgi/HOM_MouseHumanSequence.rpt.gz"
  else
    curl -fsSL --retry 3 https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt | gzip -n > "$DL/mgi/HOM_MouseHumanSequence.rpt.gz.part"
    mv "$DL/mgi/HOM_MouseHumanSequence.rpt.gz.part" "$DL/mgi/HOM_MouseHumanSequence.rpt.gz"
  fi
fi
if [ "$CHECK_ONLY" != "1" ] && [ "$(gzip -dc "$DL/mgi/HOM_MouseHumanSequence.rpt.gz" | sha256sum | cut -d' ' -f1)" != "$MGI_SHA256" ]; then
  echo "WARNING: MGI HOM_MouseHumanSequence.rpt differs from the December 21, 2026 copy used; mouse-screen scaling may shift" >&2
fi

# ---------------------------------------------------------------- Genomes (NCBI RefSeq) and GENCODE v44
NCBI=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF
MMB=$NCBI/000/001/635/GCF_000001635.27_GRCm39/GCF_000001635.27_GRCm39
PPB=$NCBI/029/289/425/GCF_029289425.2_NHGRI_mPanPan1-v2.1_pri/GCF_029289425.2_NHGRI_mPanPan1-v2.1_pri
PAB=$NCBI/028/885/655/GCF_028885655.2_NHGRI_mPonAbe1-v2.1_pri/GCF_028885655.2_NHGRI_mPonAbe1-v2.1_pri
MOUSE_LOCAL="${MOUSE_FNA:-/nonexistent}"
if [ "$CHECK_ONLY" = "1" ]; then
  get ${MMB}_genomic.fna.gz "$DL/genomes/mouse_GRCm39.fna"
elif [ ! -s "$DL/genomes/mouse_GRCm39.fna" ]; then
  mkdir -p "$DL/genomes"
  if [ -s "$MOUSE_LOCAL" ]; then
    ln -s "$(readlink -f "$MOUSE_LOCAL")" "$DL/genomes/mouse_GRCm39.fna"
  else
    curl -fsSL --retry 3 ${MMB}_genomic.fna.gz | gunzip > "$DL/genomes/mouse_GRCm39.fna.part"
    mv "$DL/genomes/mouse_GRCm39.fna.part" "$DL/genomes/mouse_GRCm39.fna"
  fi
fi
get ${MMB}_assembly_report.txt "$DL/genomes/mouse_GRCm39_assembly_report.txt"
get ${PPB}_genomic.fna.gz "$DL/genomes/bonobo_mPanPan1.fna.gz" "$CG/Pan_paniscus__GCF_029289425.2/GCF_029289425.2_NHGRI_mPanPan1-v2.1_pri_genomic.fna.gz" 947929659
get ${PPB}_assembly_report.txt "$DL/genomes/bonobo_mPanPan1_assembly_report.txt" "$CG/Pan_paniscus__GCF_029289425.2/GCF_029289425.2_NHGRI_mPanPan1-v2.1_pri_assembly_report.txt"
get ${PAB}_genomic.fna.gz "$DL/genomes/orangutan_mPonAbe1.fna.gz" "$CG/Pongo_abelii__GCF_028885655.2/GCF_028885655.2_NHGRI_mPonAbe1-v2.1_pri_genomic.fna.gz" 963398504
get ${PAB}_assembly_report.txt "$DL/genomes/orangutan_mPonAbe1_assembly_report.txt" "$CG/Pongo_abelii__GCF_028885655.2/GCF_028885655.2_NHGRI_mPonAbe1-v2.1_pri_assembly_report.txt"
if [ "$CHECK_ONLY" = "1" ]; then
  get https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz "$PUB/hg38/hg38.fa"
elif [ ! -s "$PUB/hg38/hg38.fa" ]; then
  mkdir -p "$PUB/hg38"
  curl -fsSL --retry 3 https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz | gunzip > "$PUB/hg38/hg38.fa.part"
  mv "$PUB/hg38/hg38.fa.part" "$PUB/hg38/hg38.fa"
fi
GC=https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44
get $GC/gencode.v44.annotation.gtf.gz "$PUB/raw/gencode_v44_annotation.gtf.gz"
get $GC/gencode.v44.transcripts.fa.gz "$PUB/raw/gencode_v44_transcripts.fa.gz"
echo "fetch_data.sh: inputs present in $DL"
