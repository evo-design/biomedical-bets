#!/usr/bin/env bash
# Download every public input used by analysis/iapp-insulin-aging.
#
# Destination: D = ${BB_DATA:-data}/iapp-insulin-aging. Run from the repository root. Files that already exist and
# are non-empty are skipped, so a second run downloads nothing. All inputs are open access (about 6.1 GB, nearly all of
# it the single-cell islet atlas).
#
#   bash analysis/iapp-insulin-aging/fetch_data.sh                # download what is missing
#   CHECK_ONLY=1 bash analysis/iapp-insulin-aging/fetch_data.sh   # only check that every URL answers
set -euo pipefail

DATA="${BB_DATA:-data}"
D="$DATA/iapp-insulin-aging"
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
  curl -fsSL -A "$UA" --retry 5 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# 1. GTEx v8 pancreas: gene TPM for the 328 pancreas samples, and the public sample and donor annotations (age in
#    10-year bins, sex, Hardy death scale, RIN, ischemic time, collection center, expression batch date).
G=https://storage.googleapis.com/adult-gtex
get "$G/bulk-gex/v8/rna-seq/tpms-by-tissue/gene_tpm_2017-06-05_v8_pancreas.gct.gz" "$D/gtex/gene_tpm_2017-06-05_v8_pancreas.gct.gz"
get "$G/annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt" "$D/gtex/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt"
get "$G/annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt" "$D/gtex/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt"

# 2. Islet bulk transcriptomes from GEO: GSE152111 (RNA-seq, DESeq-normalized values in a supplementary workbook),
#    GSE50397 (Affymetrix Human Gene 1.0 ST, GPL6244; read from the GPL6244 matrix of its SuperSeries GSE50398), and GSE76894 (Affymetrix HG-U133 Plus 2.0, GPL570), with
#    platform annotations.
Q=https://ftp.ncbi.nlm.nih.gov/geo
get "$Q/series/GSE152nnn/GSE152111/matrix/GSE152111_series_matrix.txt.gz" "$D/geo/GSE152111_series_matrix.txt.gz"
get "$Q/series/GSE152nnn/GSE152111/suppl/GSE152111_hg38-islets-deseq-all-entities.xlsx" "$D/geo/GSE152111_hg38-islets-deseq-all-entities.xlsx"
get "$Q/series/GSE50nnn/GSE50398/matrix/GSE50398-GPL6244_series_matrix.txt.gz" "$D/geo/GSE50398-GPL6244_series_matrix.txt.gz"
get "$Q/series/GSE76nnn/GSE76894/matrix/GSE76894_series_matrix.txt.gz" "$D/geo/GSE76894_series_matrix.txt.gz"
get "$Q/platforms/GPL6nnn/GPL6244/annot/GPL6244.annot.gz" "$D/geo/GPL6244.annot.gz"
get "$Q/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz" "$D/geo/GPL570.annot.gz"

# 3. Single-cell islet atlas of 48 donors (CZ CELLxGENE Discover dataset 464a2c70-ebab-48c2-818d-be44c0a9c29e,
#    245,878 cells; raw UMI counts in raw/X).
get "https://datasets.cellxgene.cziscience.com/464a2c70-ebab-48c2-818d-be44c0a9c29e.h5ad" "$D/atlas/islet48_464a2c70-ebab-48c2-818d-be44c0a9c29e.h5ad"

# 4. HumanIslets (www.humanislets.com) bulk export: donor, isolation, cell_pro, gsis, proc_prot, and proc_rnaseq
#    tables as CSV (the unprocessed RNA-seq counts and protein intensities come bundled). The portal prepares the zip
#    on request through its public API: open a guest session, select all donors with bulk omics, request the tables,
#    then download the zip. The analysis used an export made on 2026-12-26; a later export may include more donors.
HI="$D/humanislets/humanislets_bulk_export.zip"
API=https://api2.xialab.ca/api
if [ "$CHECK_ONLY" = "1" ]; then
  get "$API/login" /dev/null
elif [ -s "$HI" ]; then
  echo "have $HI"
else
  mkdir -p "$(dirname "$HI")"
  usr=$(curl -fsS -A "$UA" "$API/login")
  body='{"usrDir": "'"$usr"'", "omics": "bulk", "avail": "true|", "sex": "false|Male,Female", "diagnosis": "false|None,Type1,Type2", "age": "false|20,80", "bmi": "false|20,45", "hba1c": "false|10,12", "corDiag": "false|None,Pre.T2D,Type2,Type1", "donType": "false|NDD,DCD,MAID", "hla2Type": "false|Positive,Negative", "perIEQRec": "false|50,100", "distIPI": "false|0.1,2.7", "distInsPerIEQ": "false|20,70", "distInsDNA": "false|5,30", "cultTime": "false|0,72", "cit": "false|2,40", "pancWeight": "false|0,200", "digTime": "false|10,45", "purityPer": "false|75,100", "totIEQ": "false|100000,1004000", "isletParticles": "false|100000,800000", "isoIPI": "false|2,30", "IEQPerPanc": "false|220,12000", "insContent": "false|400,20000", "isoInsPerIEQ": "false|10,100", "DNAContent": "false|1000,35000", "isoInsDNA": "false|2,30", "cryotubesremaining": "false|1,22", "sftubesremaining": "false|1,18", "lgcp": "false|0.2,3138.1", "lgpi": "false|0.08,386.9", "hgcp": "false|0,23719.7", "hgpi": "false|0.4,2984.3", "lysatecp": "false|4.9,208656.5", "lysatepi": "false|0,161273.1", "lgcppi": "false|0.2,487.1", "lgpicp": "false|0,4.7", "hgcppi": "false|0,1108.6", "hgpicp": "false|0,3.99", "lysatecppi": "false|0,11048.1", "lysatepicp": "false|0,11.1"}'
  res=$(curl -fsS -A "$UA" -H "Content-Type: application/json" --data "$body" "$API/getdonors?version=v1")
  case "$res" in *RES-OK*) echo "HumanIslets donors selected: ${res%RES-OK}" ;; *) echo "HumanIslets donor selection failed: $res" >&2; exit 1 ;; esac
  zipname=$(curl -fsS -A "$UA" "$API/hitables/$usr?tables=donor,isolation,cell_pro,gsis,proc_prot,proc_rnaseq&filetype=csv&version=v1")
  case "$zipname" in *RES-OK) zipname="${zipname%RES-OK}" ;; *) echo "HumanIslets export failed: $zipname" >&2; exit 1 ;; esac
  curl -fsS -A "$UA" -o "$HI.part" "$API/download/$usr/$zipname"
  mv "$HI.part" "$HI"
fi

if [ "$CHECK_ONLY" = "1" ]; then
  if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
  echo "all URLs answer"
fi
