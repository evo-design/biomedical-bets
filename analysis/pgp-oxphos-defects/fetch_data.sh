#!/usr/bin/env bash
# Download every public input used by analysis/pgp-oxphos-defects.
#
# Destinations follow shared/paths.py:
#   PUBLIC = ${BB_PUBLIC:-${BB_DATA:-data}/public}    shared public resources (BioGRID ORCS, DepMap)
#   DL     = ${BB_DATA:-data}/pgp-oxphos-defects/dl   inputs specific to this bet
# Run from the repository root. Files that already exist and are non-empty are skipped, so a local copy of the same
# public file (for example the ProCan matrix) may be linked into place before running.
# All inputs are open access; none needs a portal login or a data access agreement.
#
#   bash analysis/pgp-oxphos-defects/fetch_data.sh               # download what is missing (about 2 GB)
#   CHECK_ONLY=1 bash analysis/pgp-oxphos-defects/fetch_data.sh  # only check that every URL answers
#
# md5 sums are those of the copies the analysis used (downloaded 22 to 24 December 2026); a different sum is
# reported, not refused.
set -euo pipefail

DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/pgp-oxphos-defects/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0

check() {  # check URL: ask for the first byte only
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
    [ "$got" = "$md5" ] || echo "NOTE $dest has md5 $got, the analysis used $md5 (a newer copy?)" >&2
  fi
}

# ---------------------------------------------------------------- BioGRID ORCS release 2.0.19 (human screens)
# Screens used (IDs in the release index):
#   2695, 2698-2918   the 222 HAP1 query-knockout screens of Billmann et al. 2026 (qGI score, FDR, log2 fold change)
#   1364, 1367-1372   K562 respiratory-chain and mitochondrial drug screens of To et al. 2019 (dZ score, hit call;
#                     1364, 1367 and 1370-1372 also for the phosphofructokinase isoforms in Figure 3)
#   2002              NALM-6 mubritinib screen of Baccelli et al. 2019 (RANKS score, p value, FDR)
#   1365, 1366        NALM-6 ONC201 and ONC212 screens of Jacques et al. 2020 (RANKS score, FDR)
#   2573              RKO IMT1 screen of Mennuni et al. 2022 (log2 fold change, -log10 p)
ORCS_URL="https://downloads.thebiogrid.org/Download/BioGRID-ORCS/Release-Archive/BIOGRID-ORCS-2.0.19/BIOGRID-ORCS-ALL-homo_sapiens-2.0.19.screens.tar.gz"
ORCS_DIR="$PUB/data/biogrid_orcs/screens"
ORCS_FILES="BIOGRID-ORCS-SCREEN_INDEX-2.0.19.index.tab.txt"
for s in 2695 $(seq 2698 2918) 1364 1367 1368 1369 1370 1371 1372 2002 1365 1366 2573; do
  ORCS_FILES="$ORCS_FILES BIOGRID-ORCS-SCREEN_${s}-2.0.19.screen.tab.txt"
done
if [ "$CHECK_ONLY" = "1" ]; then
  check "$ORCS_URL"
else
  missing=0
  for f in $ORCS_FILES; do [ -s "$ORCS_DIR/$f" ] || missing=1; done
  if [ "$missing" = "1" ]; then
    get "$ORCS_URL" "$DL/orcs/BIOGRID-ORCS-ALL-homo_sapiens-2.0.19.screens.tar.gz" ec6f72a28d8e07e4bf2e65369bb11e8d  # 0.9 GB
    mkdir -p "$ORCS_DIR"
    # shellcheck disable=SC2086
    tar -xzf "$DL/orcs/BIOGRID-ORCS-ALL-homo_sapiens-2.0.19.screens.tar.gz" -C "$ORCS_DIR" $ORCS_FILES
  else
    echo "have $ORCS_DIR (all 234 files used here)"
  fi
fi

# ---------------------------------------------------------------- HEK293 chloramphenicol and actinonin screens
# Monteuuis et al. 2025, GEO GSE261899: MAGeCK MLE gene summary (supplementary file of the series).
get "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE261nnn/GSE261899/suppl/GSE261899_CRISPR_vATPase_output_.mle.gene_summary.txt.gz" \
    "$DL/geo/GSE261899_CRISPR_vATPase_output_.mle.gene_summary.txt.gz" c0f1678c3862936431d7d023401e9a5e

# ---------------------------------------------------------------- MitoCarta3.0 (Rath et al. 2021)
# The HTML table lists the 1,136 human MitoCarta3.0 genes with their Entrez IDs ("gene:<id>" among the synonyms);
# the GMX file lists the genes of each MitoPathway. Both carry the same content as sheets A and C of
# Human.MitoCarta3.0.xls and avoid an Excel reader.
MC=https://personal.broadinstitute.org/scalvo/MitoCarta3.0
get "$MC/human.mitocarta3.0.html" "$DL/mitocarta/human.mitocarta3.0.html" 7835358d8b9eb1e6fe8a0bf8975be24f
get "$MC/Human.MitoPathways3.0.gmx" "$DL/mitocarta/Human.MitoPathways3.0.gmx" e99f1a9919001c8ab2e71d8d2a5ff611

# ---------------------------------------------------------------- DepMap Public 24Q4 (figshare article 27993248)
FS=https://ndownloader.figshare.com/files
get "$FS/51064667" "$PUB/data/depmap_24q4/CRISPRGeneEffect.csv" 6edf7ade09b9b34199210b559d4745d3  # 0.43 GB, Chronos
get "$FS/51065297" "$PUB/data/depmap_24q4/Model.csv" 675210d17675f3517b0ce39a3c274f16
# RNA expression, log2(TPM + 1), for the phosphofructokinase isoforms (Figure 3, step 08)
get "$FS/51065489" "$PUB/data/depmap_24q4/OmicsExpressionProteinCodingGenesTPMLogp1.csv" 71794802b750ce77c422dad0720a40af  # 0.51 GB

# ---------------------------------------------------------------- ProCan-DepMapSanger proteomics (figshare 19345397)
get "$FS/34411172" "$DL/procan/ProCan-DepMapSanger_protein_matrix_8498_averaged.txt" 940812e0362385ee5219166053201062  # 94 MB

# ---------------------------------------------------------------- HGNC complete set (UniProt accession to symbol)
# Updated continuously; the analysis used the copy of 22 December 2026.
get https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt \
    "$PUB/data/hgnc/hgnc_complete_set.tsv" c4e32e3ba2c6a3b8f82c681d1c4a7247

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) did not answer" >&2; exit 1; fi
echo "done"
