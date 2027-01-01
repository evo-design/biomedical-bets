#!/usr/bin/env bash
# Fetch the public inputs of loh-allele-sensor into $BB_DATA/loh-allele-sensor/dl/ (default data/loh-allele-sensor/dl/).
# Run from the repository root. Existing files are kept. If a local mirror of a file exists (LOCAL_MIRROR, see below),
# it is linked instead of downloaded. Every fixed-release file is checked against the MD5 sum recorded here.
#   bash analysis/loh-allele-sensor/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/loh-allele-sensor/fetch_data.sh   # only check that each URL answers
set -euo pipefail
DATA="${BB_DATA:-data}"
DL="$DATA/loh-allele-sensor/dl"
MIRROR="${LOCAL_MIRROR:-}"   # optional directory holding local copies (mirror-path column); empty: download everything
mkdir -p "$DL"

GH=https://raw.githubusercontent.com/sandberg-lab
# path-in-DL  url  md5  mirror-path
SANDBERG=(
  "lncRNAs_bursting/ss3_n682_fibs_umiCountsC57.csv|$GH/lncRNAs_bursting/main/data/ss3_n682_fibs_umiCountsC57.csv|b38bd12d01875a857eb307bfb4d295f8|sandberg_allelic_scrna_github_20261223/lncRNAs_bursting/data/ss3_n682_fibs_umiCountsC57.csv"
  "lncRNAs_bursting/ss3_n682_fibs_umiCountsCast.csv|$GH/lncRNAs_bursting/main/data/ss3_n682_fibs_umiCountsCast.csv|4bbe006b4de4db099e987bf7a13e0fe5|sandberg_allelic_scrna_github_20261223/lncRNAs_bursting/data/ss3_n682_fibs_umiCountsCast.csv"
  "lncRNAs_bursting/GRCm38.p6.csv|$GH/lncRNAs_bursting/main/data/GRCm38.p6.csv|25d4522310186576bd3dcc8a1928e0db|sandberg_allelic_scrna_github_20261223/lncRNAs_bursting/data/GRCm38.p6.csv"
  "lncRNAs_bursting/ActD_fibroblasts_decayRates.rds|$GH/lncRNAs_bursting/main/data/ActD_fibroblasts_decayRates.rds|4ca9257aab29083ad1e8f00eeb25b8f7|sandberg_allelic_scrna_github_20261223/lncRNAs_bursting/data/ActD_fibroblasts_decayRates.rds"
  "lncRNAs_bursting/ss3_n4298_fibs_siKD_meta.rds|$GH/lncRNAs_bursting/main/data/ss3_n4298_fibs_siKD_meta.rds|d593074c26e505650420137728e92118|sandberg_allelic_scrna_github_20261223/lncRNAs_bursting/data/ss3_n4298_fibs_siKD_meta.rds"
  "lncRNAs_bursting/ss3_n4298_fibs_siKD_umiC57.rds|$GH/lncRNAs_bursting/main/data/ss3_n4298_fibs_siKD_umiC57.rds|a7abb4ec575c7b89b6e929fee47a6f5a|sandberg_allelic_scrna_github_20261223/lncRNAs_bursting/data/ss3_n4298_fibs_siKD_umiC57.rds"
  "lncRNAs_bursting/ss3_n4298_fibs_siKD_umiCast.rds|$GH/lncRNAs_bursting/main/data/ss3_n4298_fibs_siKD_umiCast.rds|1900fa92832daaf8319235ef71a555ac|sandberg_allelic_scrna_github_20261223/lncRNAs_bursting/data/ss3_n4298_fibs_siKD_umiCast.rds"
  "txburst/SS3_c57_UMIs_concat.csv|$GH/txburst/master/data/SS3_c57_UMIs_concat.csv|f718e826ff18ec1d0352c2b4354c5218|sandberg_allelic_scrna_github_20261223/txburst/data/SS3_c57_UMIs_concat.csv"
  "txburst/SS3_cast_UMIs_concat.csv|$GH/txburst/master/data/SS3_cast_UMIs_concat.csv|6b19abf0d0179ada2939c6255cc38142|sandberg_allelic_scrna_github_20261223/txburst/data/SS3_cast_UMIs_concat.csv"
  "txburst/SS3_c57_UMIs_mESC.csv|$GH/txburst/master/data/SS3_c57_UMIs_mESC.csv|967034b852b7025d9fc17da5880b0638|sandberg_allelic_scrna_github_20261223/txburst/data/SS3_c57_UMIs_mESC.csv"
  "txburst/SS3_cast_UMIs_mESC.csv|$GH/txburst/master/data/SS3_cast_UMIs_mESC.csv|ec9850a4983c3df52fe74c0eae548b8e|sandberg_allelic_scrna_github_20261223/txburst/data/SS3_cast_UMIs_mESC.csv"
  "txburst/slam_seq.csv|$GH/txburst/master/data/slam_seq.csv|ee33afbf6dc2809364e402f105f51c26|sandberg_allelic_scrna_github_20261223/txburst/data/slam_seq.csv"
  "aRME_and_bursting/umiSplit_c57.qc.maxl.ci.wfilt1.csv|$GH/aRME_and_bursting/main/data/F1_ref/umiSplit_c57.qc.maxl.ci.wfilt1.csv|2c309e8137cca94c85745b80f623d223|sandberg_allelic_scrna_github_20261223/aRME_and_bursting/data/F1_ref/umiSplit_c57.qc.maxl.ci.wfilt1.csv"
  "aRME_and_bursting/umiSplit_cast.qc.maxl.ci.wfilt1.csv|$GH/aRME_and_bursting/main/data/F1_ref/umiSplit_cast.qc.maxl.ci.wfilt1.csv|e9d672baf1bbdb0a0f94a3e8b5366921|sandberg_allelic_scrna_github_20261223/aRME_and_bursting/data/F1_ref/umiSplit_cast.qc.maxl.ci.wfilt1.csv"
  # Human Protein Atlas release 26 redistribution of GTEx v8 tissue TPM (fixed release)
  "hpa_v26/rna_tissue_gtex.tsv.zip|https://v26.proteinatlas.org/download/tsv/rna_tissue_gtex.tsv.zip|be30038f26e70e626326c2acea5d6d71|hpa_v26/rna_tissue_gtex.tsv.zip"
  # TCGA PanCanAtlas arm-level copy-number calls (Taylor et al. 2018), GDC PanCanAtlas publication page (open access)
  "tcga_arms/PANCAN_ArmCallsAndAneuploidyScore_092817.txt|https://api.gdc.cancer.gov/data/4c35f34f-b0f3-4891-8794-4840dd748aad|a610bbd79b25e09e3cda61b99706e0cf|../../biomedical_bets/data/PANCAN_ArmCallsAndAneuploidyScore_092817.txt"
)
# Live files (updated by their maintainers): the MD5 of the copy used for the page is recorded; a different copy only
# prints a warning, because orthology and HGNC records change slowly.
LIVE=(
  "mgi/HOM_MouseHumanSequence.rpt.gz|https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt|e10317f584ecf77f2788ad7e8da3919d|mgi_hom_20261221/HOM_MouseHumanSequence.rpt.gz"
  "hgnc/hgnc_complete_set.txt.gz|https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt|03f1b6f5ff1af5243d5daf85a084b77e|hgnc_20261218/hgnc_complete_set.txt.gz"
)
GTEX_TAR_URL=https://storage.googleapis.com/adult-gtex/bulk-qtl/v8/single-tissue-cis-qtl/GTEx_Analysis_v8_eQTL.tar
GTEX_TAR_SIZE=1562828800

if [ "${CHECK_ONLY:-0}" = "1" ]; then
  for e in "${SANDBERG[@]}" "${LIVE[@]}"; do
    IFS='|' read -r rel url md5 mir <<< "$e"
    code=$(curl -s -o /dev/null -I -L -w '%{http_code}' "$url" || true)
    echo "$code $url"
  done
  echo "$(curl -s -o /dev/null -I -w '%{http_code}' "$GTEX_TAR_URL" || true) $GTEX_TAR_URL"
  exit 0
fi

get() {  # get <rel> <url> <md5> <mirror> <strict:1|0>
  local rel="$1" url="$2" md5="$3" mir="$4" strict="$5" dest="$DL/$1"
  mkdir -p "$(dirname "$dest")"
  if [ ! -e "$dest" ]; then
    if [ -f "$MIRROR/$mir" ]; then
      ln -s "$MIRROR/$mir" "$dest"; echo "linked $rel"
    else
      echo "downloading $url"
      if [[ "$rel" == *.gz && "$url" != *.gz ]]; then
        curl -sfL --retry 3 "$url" | gzip -n > "$dest.tmp"
      else
        curl -sfL --retry 3 "$url" -o "$dest.tmp"
      fi
      mv "$dest.tmp" "$dest"
    fi
  fi
  local got
  got=$(md5sum < "$dest" | cut -d' ' -f1)
  if [ "$got" != "$md5" ]; then
    if [ "$strict" = "1" ]; then echo "MD5 MISMATCH $rel: $got (expected $md5)" >&2; exit 1; fi
    echo "WARNING: $rel differs from the copy used for the page (md5 $got, page used $md5)" >&2
  fi
}
for e in "${SANDBERG[@]}"; do IFS='|' read -r rel url md5 mir <<< "$e"; get "$rel" "$url" "$md5" "$mir" 1; done
for e in "${LIVE[@]}"; do IFS='|' read -r rel url md5 mir <<< "$e"; get "$rel" "$url" "$md5" "$mir" 0; done

# GTEx v8 single-tissue eGene tables (49 tissues), extracted from the eQTL tar
EG="$DL/gtex_v8_egenes"
if [ ! -e "$EG" ]; then
  if [ -d "$MIRROR/gtex_v8_eqtl_egenes/GTEx_Analysis_v8_eQTL" ]; then
    ln -s "$MIRROR/gtex_v8_eqtl_egenes/GTEx_Analysis_v8_eQTL" "$EG"; echo "linked gtex_v8_egenes"
  else
    tmp="$DATA/loh-allele-sensor/tmp_gtex"; mkdir -p "$tmp"
    curl -sfL --retry 3 "$GTEX_TAR_URL" -o "$tmp/eqtl.tar"
    [ "$(stat -c %s "$tmp/eqtl.tar")" = "$GTEX_TAR_SIZE" ] || { echo "GTEx tar size mismatch" >&2; exit 1; }
    tar -tf "$tmp/eqtl.tar" | grep 'egenes.txt.gz$' > "$tmp/list.txt"
    tar -xf "$tmp/eqtl.tar" -C "$tmp" -T "$tmp/list.txt"
    mv "$tmp/GTEx_Analysis_v8_eQTL" "$EG"; rm -rf "$tmp"
  fi
fi
n=$(ls "$EG"/*.v8.egenes.txt.gz | wc -l)
[ "$n" = "49" ] || { echo "expected 49 GTEx eGene tables, found $n" >&2; exit 1; }
echo "inputs ready in $DL"
