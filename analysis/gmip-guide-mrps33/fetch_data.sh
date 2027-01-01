#!/usr/bin/env bash
# Download every public input used by analysis/gmip-guide-mrps33.
#
# Destinations follow shared/paths.py:
#   PUBLIC = ${BB_PUBLIC:-${BB_DATA:-data}/public}   shared public resources (hg38 reference)
#   DL     = ${BB_DATA:-data}/gmip-guide-mrps33/dl   inputs specific to this bet
# Run from the repository root. Files that already exist and are non-empty are skipped, so local copies of the same
# public files can be placed (or linked) there first to avoid downloading them again. All inputs are open access.
# In total about 52 GB, most of it the X-Atlas/Orion HCT116 single-cell screen (46.6 GB in 109 files).
#
#   bash analysis/gmip-guide-mrps33/fetch_data.sh               # download what is missing
#   CHECK_ONLY=1 bash analysis/gmip-guide-mrps33/fetch_data.sh  # only check that every URL answers
set -euo pipefail

DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/gmip-guide-mrps33/dl"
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
  curl -fsSL --retry 5 --retry-delay 15 -A "Mozilla/5.0" -o "$dest.part" "$url"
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

# ---------------------------------------------------------------- Replogle et al. 2022 Perturb-seq pseudobulk (figshare 20029387)
# z-normalized mean expression per perturbation; md5 a3dfaa94... (K562 genome-wide) and 6f1e7d6a... (RPE1)
FS=https://ndownloader.figshare.com/files
get "$FS/35773217" "$DL/gwps/K562_gwps_normalized_bulk_01.h5ad"   # 375 MB
get "$FS/35775512" "$DL/gwps/rpe1_normalized_bulk_01.h5ad"        # 95 MB
# Supplementary Table S3 of the Cell paper (perturbation clusters, members and nearby genes)
get "https://ars.els-cdn.com/content/image/1-s2.0-S0092867422005979-mmc3.xlsx" "$DL/replogle_cell/mmc3.xlsx"

# ---------------------------------------------------------------- guide library and growth screen
# K562 genome-wide dual-guide pairs, as distributed with the seed off-target pipeline (pinned commit)
HR=https://raw.githubusercontent.com/AustinHartman/perturb_seed/acf4ccfafb279e5611e3132e732d94ad0eafd35d/guide_libraries
get "$HR/sgrna_replogle.csv" "$DL/lib/sgrna_replogle.csv"
# hCRISPRi-v2 guide activity scores (Horlbeck et al. 2016, eLife supplementary file 1)
get "https://cdn.elifesciences.org/articles/19760/elife-19760-supp1-v2.xlsx" "$DL/elife/elife-19760-supp1-v2.xlsx"
# K562 CRISPRi growth phenotypes of the dual-guide library (Replogle et al. 2022, eLife supplementary file 2)
get "https://cdn.elifesciences.org/articles/81856/elife-81856-supp2-v2.csv" "$DL/elife/elife-81856-supp2-v2.csv"

# ---------------------------------------------------------------- seed off-target candidate table, K562 (pinned commit)
HP=https://raw.githubusercontent.com/AustinHartman/perturb_seed_reproduce/db5d481e1b0b18cd1916ca6cdc653c7343ad07ed/data
get "$HP/replogle_k562_2kb_filt_no_lfc_cutoff_off_target_candidates.csv.gz" \
    "$DL/hartman/replogle_k562_2kb_filt_no_lfc_cutoff_off_target_candidates.csv.gz"

# ---------------------------------------------------------------- PIE differential-expression tables of X-Atlas/Orion
# arcinstitute/PIE_x_atlas_orion, pinned commit; HCT116 3,395,023,058 bytes, HEK293T 1,820,568,723 bytes
PIE=https://huggingface.co/datasets/arcinstitute/PIE_x_atlas_orion/resolve/abfa3da0f3bb98c9df9c90082386ed0c7c9282d3
get "$PIE/de/hct116.parquet" "$DL/orion/hct116.parquet"
get "$PIE/de/hek293t.parquet" "$DL/orion/hek293t.parquet"

# ---------------------------------------------------------------- X-Atlas/Orion HCT116 single cells (Hugging Face, pinned)
XR=https://huggingface.co/datasets/Xaira-Therapeutics/X-Atlas-Orion/resolve/53a5bc98d49247bcf967500292575c3d3602de31
get "$XR/metadata/gene_metadata.parquet" "$DL/xaira/gene_metadata.parquet"
for i in $(seq 1 109); do  # 109 files, 46.6 GB
  if [ "$CHECK_ONLY" = "1" ] && [ "$i" -gt 1 ]; then break; fi
  get "$XR/data/HCT116_Batch$i.parquet" "$DL/xaira/HCT116_Batch$i.parquet"
done

# ---------------------------------------------------------------- DepMap Public 26Q1 Chronos gene effect (figshare 31660582)
get "$FS/67214582" "$DL/depmap_26q1/CRISPRGeneEffect_26Q1.csv"   # 0.41 GB

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) did not answer" >&2; exit 1; fi
echo "fetch_data: all inputs present"
