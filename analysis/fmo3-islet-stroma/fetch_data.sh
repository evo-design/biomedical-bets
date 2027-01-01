#!/usr/bin/env bash
# Download every public input used by analysis/fmo3-islet-stroma.
#
# Destination: DL = ${BB_DATA:-data}/fmo3-islet-stroma/dl. Run from the repository root. Files that already exist and
# are non-empty are skipped, so a second run downloads nothing. All inputs are open access (about 8 GB).
#
#   bash analysis/fmo3-islet-stroma/fetch_data.sh                # download what is missing
#   CHECK_ONLY=1 bash analysis/fmo3-islet-stroma/fetch_data.sh   # only check that every URL answers
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/fmo3-islet-stroma/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0
UA="Mozilla/5.0 (compatible; generic-research-client/1.0)"

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL -A "$UA" --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; FAILED=$((FAILED + 1)) ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL -A "$UA" --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

CXG=https://datasets.cellxgene.cziscience.com
# Islet single-cell atlas of 48 donors (Bandesh et al. 2026), CZ CELLxGENE collection 58e85c2f-d52e-4c19-8393-b854b84d516e,
# dataset "Integrated transcriptomes of the 14 pancreatic islet cell types" (245,878 cells; raw counts in raw/X).
get "$CXG/464a2c70-ebab-48c2-818d-be44c0a9c29e.h5ad" "$DL/cxg/islet48_464a2c70-ebab-48c2-818d-be44c0a9c29e.h5ad"
# Human Pancreas Analysis Program islets (Fasolino et al. 2022), collection 51544e44-293b-4c2b-8c26-560678423380 (65,266 cells).
get "$CXG/b984e7ba-cc0f-4fb4-a18d-af7f4aff55a7.h5ad" "$DL/cxg/hpap_b984e7ba-cc0f-4fb4-a18d-af7f4aff55a7.h5ad"
# Tabula Muris Senis pancreas, Smart-seq2 (mouse; CELLxGENE dataset e3b8c485-7811-407e-99ed-c7d574be9d7c; 3,384 cells).
get "$CXG/5b9778d0-b584-4b40-a288-e9aec89f74e9.h5ad" "$DL/cxg/tms_pancreas_ss2_5b9778d0-b584-4b40-a288-e9aec89f74e9.h5ad"

# Segerstolpe 2016 (Smart-seq2), Muraro 2016 (CEL-seq2) and Lawlor 2017 (Fluidigm C1) islet cells with author labels,
# as packaged by the Bioconductor scRNAseq package (gypsum store; the original deposits are E-MTAB-5061, GSE85241 and
# GSE86469).
GYP=https://gypsum.artifactdb.com/file
for ds in segerstolpe-pancreas-2016/2023-12-19 muraro-pancreas-2016/2023-12-19 lawlor-pancreas-2017/2023-12-17; do
  name=${ds%%/*}
  assay=assays/0/matrix.h5
  [ "$name" = "lawlor-pancreas-2017" ] && assay=assays/0/array.h5
  for f in $assay column_data/basic_columns.h5 row_data/basic_columns.h5; do
    key=$(python3 -c "import urllib.parse,sys;print(urllib.parse.quote(sys.argv[1],safe=''))" "scRNAseq/$ds/$f")
    get "$GYP/$key" "$DL/gypsum/$name/$(echo "$f" | tr '/' '_')"
  done
done

GEO=https://ftp.ncbi.nlm.nih.gov/geo
# Enge et al. 2017 (Smart-seq2, per-cell htseq counts) and its series matrix (cell labels, donors).
get "$GEO/series/GSE81nnn/GSE81547/suppl/GSE81547_RAW.tar" "$DL/geo/GSE81547_RAW.tar"
get "$GEO/series/GSE81nnn/GSE81547/matrix/GSE81547_series_matrix.txt.gz" "$DL/geo/GSE81547_series_matrix.txt.gz"
# Blodgett et al. 2015: sorted human alpha and beta cells, TPM table.
get "$GEO/series/GSE67nnn/GSE67543/suppl/GSE67543_rna.seq.tpm.xlsx" "$DL/geo/GSE67543_rna.seq.tpm.xlsx"
# nPOD laser-captured single islets (GSE284772; Affymetrix HuGene 2.0 ST) and the platform annotation.
get "$GEO/series/GSE284nnn/GSE284772/matrix/GSE284772_series_matrix.txt.gz" "$DL/geo/GSE284772_series_matrix.txt.gz"
# The platform record alone, as SOFT text from the GEO platform page (186 MB, CRLF line ends); the family SOFT file
# also holds every sample (7.6 GB). Only its platform table section is kept (columns ID, gene_assignment, ...). The
# table used here has MD5 f86c5fb627119b477f552e1647c0c4c9 (uncompressed, LF line ends), checked below.
GPL17586="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL17586&targ=self&form=text&view=data"
if [ "$CHECK_ONLY" = "1" ]; then
  get "$GPL17586" "$DL/geo/GPL17586_platform.soft.txt"
elif [ ! -s "$DL/geo/GPL17586_platform_table.tsv.gz" ]; then
  get "$GPL17586" "$DL/geo/GPL17586_platform.soft.txt"
  tr -d '\r' < "$DL/geo/GPL17586_platform.soft.txt" \
    | awk '/^!platform_table_begin/{f=1;next} /^!platform_table_end/{f=0} f' > "$DL/geo/GPL17586_platform_table.tsv.part"
  md5=$(md5sum < "$DL/geo/GPL17586_platform_table.tsv.part" | cut -d' ' -f1)
  if [ "$md5" != f86c5fb627119b477f552e1647c0c4c9 ]; then
    echo "ERROR: GPL17586 platform table has MD5 $md5, not the f86c5fb627119b477f552e1647c0c4c9 used here" >&2; exit 1
  fi
  gzip -n < "$DL/geo/GPL17586_platform_table.tsv.part" > "$DL/geo/GPL17586_platform_table.tsv.gz.part"
  mv "$DL/geo/GPL17586_platform_table.tsv.gz.part" "$DL/geo/GPL17586_platform_table.tsv.gz"
  rm -f "$DL/geo/GPL17586_platform_table.tsv.part" "$DL/geo/GPL17586_platform.soft.txt"
else
  echo "have $DL/geo/GPL17586_platform_table.tsv.gz"
fi

# Tosti et al. 2021 adult whole-pancreas single-nucleus RNA (Human Cell Atlas data portal, catalog dcp60).
AZ=https://service.azul.data.humancellatlas.org/repository/files
get "$AZ/9812e9e6-2d77-4aee-81ba-73af9ea54697?catalog=dcp60&version=2024-09-12T13%3A36%3A26.839000Z" "$DL/hca/tosti_adult_meta.tsv"
get "$AZ/f430140e-1ef1-434b-af92-3f3163fc56db?catalog=dcp60&version=2024-09-12T13%3A36%3A26.821000Z" "$DL/hca/tosti_adult_exprMatrix.tsv.gz"

# CPTAC pan-cancer harmonized proteome (Baylor College of Medicine pipeline; Proteomic Data Commons file
# 06d29d79-6b87-41ab-9e7c-6e3da1ba9ca9). The PDC endpoint returns a signed download URL.
Z="$DL/cptac/Proteome_BCM_GENCODE_v34_harmonized_v1.zip"
PDC="https://pdc.cancer.gov/pdcapi/file/signedURLFromUuid/06d29d79-6b87-41ab-9e7c-6e3da1ba9ca9"
if [ "$CHECK_ONLY" = "1" ]; then
  get "$PDC" "$Z"
elif [ ! -s "$Z" ]; then
  mkdir -p "$(dirname "$Z")"
  url=$(curl -fsSL -A "$UA" "$PDC" | python3 -c "import json,sys;print(json.load(sys.stdin)['data']['signedUrl']['url'])") || {
    echo "ERROR: the PDC signed-URL endpoint gave no download link. Download Proteome_BCM_GENCODE_v34_harmonized_v1.zip" >&2
    echo "from the PDC CPTAC pan-cancer page and place it at $Z; the SHA-256 check below verifies it." >&2
    exit 1
  }
  get "$url" "$Z"
else
  echo "have $Z"
fi
# The analysis used the copy with this SHA-256; check it, including a copy placed by hand.
if [ "$CHECK_ONLY" != "1" ]; then
  sha=$(sha256sum < "$Z" | cut -d' ' -f1)
  if [ "$sha" != 4b14a6fe378bbd3d115b0cc7e89a6170c70ab6723d7f13654072bd186f827324 ]; then
    echo "ERROR: $Z has SHA-256 $sha, not the 4b14a6fe378bbd3d115b0cc7e89a6170c70ab6723d7f13654072bd186f827324 used here" >&2
    exit 1
  fi
fi

if [ "$CHECK_ONLY" = "1" ]; then
  echo "$FAILED URL(s) failed"; [ "$FAILED" = "0" ]
fi
