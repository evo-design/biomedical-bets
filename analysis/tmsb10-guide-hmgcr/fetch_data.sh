#!/usr/bin/env bash
# Download every public input used by analysis/tmsb10-guide-hmgcr.
#
# Destinations follow shared/paths.py:
#   PUBLIC = ${BB_PUBLIC:-${BB_DATA:-data}/public}   shared public resources (hg38 reference)
#   DL     = ${BB_DATA:-data}/tmsb10-guide-hmgcr/dl  inputs specific to this bet
# Run from the repository root. Files that already exist and are non-empty are skipped, so local copies of the same
# public files can be placed (or linked) there first to avoid downloading them again. All inputs are open access.
# In total about 60 GB, most of it the HCT116 screen (46.6 GB) and the VIPerturb-seq K562 objects (7.3 GB).
# Two further inputs are read remotely by HTTP range requests inside 01_remote_extract.py (primary CD4 T cells and
# Jurkat), so they are not downloaded whole.
#
#   bash analysis/tmsb10-guide-hmgcr/fetch_data.sh               # download what is missing
#   CHECK_ONLY=1 bash analysis/tmsb10-guide-hmgcr/fetch_data.sh  # only check that every URL answers
set -euo pipefail

DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/tmsb10-guide-hmgcr/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; FAILED=$((FAILED + 1)) ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --retry 5 --retry-delay 15 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# ---------------------------------------------------------------- hg38 reference (UCSC)
if [ ! -s "$PUB/hg38/hg38.fa" ]; then
  get "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz" "$PUB/hg38/hg38.fa.gz"
  [ "$CHECK_ONLY" = "1" ] || { gunzip -c "$PUB/hg38/hg38.fa.gz" > "$PUB/hg38/hg38.fa"; rm -f "$PUB/hg38/hg38.fa.gz"; }
fi

# ---------------------------------------------------------------- MANE Select v1.5 (NCBI RefSeq / Ensembl)
get "https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5/MANE.GRCh38.v1.5.summary.txt.gz" \
    "$DL/mane/MANE.GRCh38.v1.5.summary.txt.gz"

# ---------------------------------------------------------------- differential-expression tables (Hugging Face, pinned)
# H1 embryonic stem cells, Virtual Cell Challenge 2025 (arcinstitute/PIE_arc_vcc_25, revision c743ddc)
HF=https://huggingface.co/datasets/arcinstitute
for f in competition_train competition_val; do
  get "$HF/PIE_arc_vcc_25/resolve/c743ddc38de52cd5e748f740302fa35c270ae015/de/$f.parquet" "$DL/pie/$f.parquet"
done
# K562 essential, RPE1 and HepG2 essential-gene screens (arcinstitute/PIE_replogle_nadig_essential, revision 5119439)
for f in K562 RPE1 hepg2; do
  get "$HF/PIE_replogle_nadig_essential/resolve/5119439699a8a02b0f6ebe593cf0dd373891bd37/de/$f.parquet" "$DL/pie/$f.parquet"
done

# ---------------------------------------------------------------- K562 genome-wide Perturb-seq bulk (figshare 20029387)
FS=https://ndownloader.figshare.com/files
get "$FS/35774443" "$DL/gwps/K562_gwps_raw_bulk_01.h5ad"          # 375 MB, mean UMIs per perturbation
get "$FS/35773217" "$DL/gwps/K562_gwps_normalized_bulk_01.h5ad"   # 375 MB, z-normalized

# ---------------------------------------------------------------- guide libraries
# hCRISPRi-v2 (Horlbeck et al. 2016), ScreenProcessing repository
get "https://raw.githubusercontent.com/mhorlbeck/ScreenProcessing/master/library_tables/CRISPRi_v2_human_librarytable.txt" \
    "$DL/lib/CRISPRi_v2_human_librarytable.txt"
# K562 genome-wide dual-guide pairs and VIPerturb-seq guides, as distributed with the seed off-target pipeline (pinned)
HR=https://raw.githubusercontent.com/AustinHartman/perturb_seed/acf4ccfafb279e5611e3132e732d94ad0eafd35d/guide_libraries
get "$HR/sgrna_replogle.csv" "$DL/lib/sgrna_replogle.csv"
get "$HR/sgrna_bradu.csv" "$DL/lib/sgrna_bradu.csv"
# X-Atlas/Orion guide library (figshare+ 29190726)
get "$FS/57368587" "$DL/lib/xaira_guide_library.csv"
# Primary CD4 T-cell screen guide metadata (public S3 bucket of the screen)
get "https://genome-scale-tcell-perturb-seq.s3.amazonaws.com/marson2025_data/suppl_tables/sgrna_library_metadata.suppl_table.csv" \
    "$DL/lib/cd4_sgrna_library_metadata.suppl_table.csv"

# ---------------------------------------------------------------- seed off-target candidate tables (pinned)
HP=https://raw.githubusercontent.com/AustinHartman/perturb_seed_reproduce/db5d481e1b0b18cd1916ca6cdc653c7343ad07ed/data
get "$HP/K562_seed_hits.tsv" "$DL/hartman/K562_seed_hits.tsv"
get "$HP/replogle_k562_2kb_filt_no_lfc_cutoff_off_target_candidates.csv.gz" \
    "$DL/hartman/replogle_k562_2kb_filt_no_lfc_cutoff_off_target_candidates.csv.gz"
get "$HP/xaira_hct116_2kb_filt_no_lfc_cutoff_off_target_candidates.csv.gz" \
    "$DL/hartman/xaira_hct116_2kb_filt_no_lfc_cutoff_off_target_candidates.csv.gz"
get "$HP/zhu_cd4t_d1_8hr_2kb_filt_no_lfc_cutoff_off_target_candidates.csv.gz" \
    "$DL/hartman/zhu_cd4t_d1_8hr_2kb_filt_no_lfc_cutoff_off_target_candidates.csv.gz"
get "$HP/bradu_k562_2kb_filt_no_lfc_cutoff_off_target_candidates.csv.gz" \
    "$DL/hartman/bradu_k562_2kb_filt_no_lfc_cutoff_off_target_candidates.csv.gz"

# ---------------------------------------------------------------- hiPSC genome-scale CRISPRi, per-guide LFC (figshare 26819743)
get "$FS/49291672" "$DL/feng/GenomeWideScreen_LFC_byGuide.tsv.gz"  # 1.8 GB

# ---------------------------------------------------------------- VIPerturb-seq K562 genome-wide objects (Zenodo 18460279)
for f in genome_wide_manifest.txt genome_wide_binA.RDS genome_wide_binB.RDS; do  # RDS 3.6 and 3.8 GB
  get "https://zenodo.org/api/records/18460279/files/$f/content" "$DL/bradu/$f"
done

# ---------------------------------------------------------------- X-Atlas/Orion HCT116 (Hugging Face, pinned revision)
XR=https://huggingface.co/datasets/Xaira-Therapeutics/X-Atlas-Orion/resolve/53a5bc98d49247bcf967500292575c3d3602de31
get "$XR/metadata/gene_metadata.parquet" "$DL/xaira/gene_metadata.parquet"
for i in $(seq 1 109); do  # 109 files, 46.6 GB
  if [ "$CHECK_ONLY" = "1" ] && [ "$i" -gt 1 ]; then break; fi
  get "$XR/data/HCT116_Batch$i.parquet" "$DL/xaira/HCT116_Batch$i.parquet"
done

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) did not answer" >&2; exit 1; fi

# ---------------------------------------------------------------- checksums of the two downloads that are not version-pinned
# (hCRISPRi-v2 table from ScreenProcessing master; CD4 sgRNA table on S3). A mismatch stops the run.
if [ "$CHECK_ONLY" != "1" ]; then
  sha256sum -c - <<EOF
71d1689171f51cd6b7381830bef9ad1601ff24d46e4c3c90c6aedf262f9ca2c7  $DL/lib/CRISPRi_v2_human_librarytable.txt
00a1bec2afc2082fc79765531696d7e22672a8ba904ea54c035858f425a657a8  $DL/lib/cd4_sgrna_library_metadata.suppl_table.csv
EOF
fi
echo "fetch_data: all inputs present"
