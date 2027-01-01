#!/usr/bin/env bash
# Download every public input used by analysis/cmtm6-cd27.
#
# Destination: DL = ${BB_DATA:-data}/cmtm6-cd27/dl (see shared/paths.py). Run from the repository root. Files that
# already exist and are non-empty are kept, so a second run only checks. All inputs are open access and need no login.
# Retrieved December 29, 2026.
#
#   bash analysis/cmtm6-cd27/fetch_data.sh                # download what is missing
#   CHECK_ONLY=1 bash analysis/cmtm6-cd27/fetch_data.sh   # only check that every source answers
#
# Needs curl, unzip, gzip, the tabix command (htslib; BB_TABIX to override) and python3 (BB_PYTHON).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/cmtm6-cd27/dl"
A=analysis/cmtm6-cd27
PY="${BB_PYTHON:-python3}"
TABIX="${BB_TABIX:-tabix}"
CHECK_ONLY="${CHECK_ONLY:-0}"
GWAS=http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics
mkdir -p "$DL"/{orru,ukbppp,bloodvariome,bioplex,uniprot}

check() {  # a 1-byte range request must answer 200 or 206
  local code
  code=$(curl -sL -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; exit 1 ;; esac
}

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  echo "get  $url -> $dest"
  curl -fsSL --retry 5 --retry-delay 10 --retry-all-errors -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# 1. Orru et al. 2020 (Nature Genetics) flow-cytometry immune traits, 3,757 Sardinians: GRCh37 summary statistics
#    on the GWAS Catalog FTP (GCST90001xxx-GCST90002xxx). Only the rows at the variants listed in orru_targets.tsv are
#    read, by binary search over HTTP range requests (the files have no tabix index).
if [ "$CHECK_ONLY" = "1" ]; then
  check "$GWAS/GCST90001001-GCST90002000/GCST90001798/GCST90001798_buildGRCh37.tsv.gz"
else
  "$PY" "$A/00_fetch_orru.py" "$A/orru_targets.tsv" "$DL/orru"
fi

# 2. UK Biobank Pharma Proteomics Project Olink plasma proteins (Loya et al. 2025), GWAS Catalog harmonized GRCh38
#    files, read by remote tabix: CD274 (PD-L1) GCST90468613, CD27 GCST90468615, CD40 GCST90468633, CD58 GCST90468638.
ukbppp() {  # ukbppp ACC TAG REGION
  local acc="$1" tag="$2" reg="$3" n lo url dest
  n=$((10#${acc#GCST})); lo=$(( (n - 1) / 1000 * 1000 + 1 ))
  url=$(printf '%s/GCST%08d-GCST%08d/%s/harmonised/%s.h.tsv.gz' "$GWAS" "$lo" $((lo + 999)) "$acc" "$acc")
  dest="$DL/ukbppp/${acc}__${tag}.tsv"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url.tbi"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  echo "tabix $url $reg -> $dest"
  ( cd "$DL/ukbppp" && "$TABIX" "$url" "$reg" > "${acc}__${tag}.tsv.part" )
  [ -s "$dest.part" ] || { echo "no rows for $acc $reg" >&2; exit 1; }
  mv "$dest.part" "$dest"
}
for acc in GCST90468613 GCST90468615 GCST90468633 GCST90468638; do
  ukbppp "$acc" rs35574803 3:32491700-32491800          # CMTM6 Thr91Ala, GRCh38 3:32,491,754
done
ukbppp GCST90468615 rs4810485 20:46119250-46119350      # CD40 upstream variant
ukbppp GCST90468615 rs25680 12:6445400-6445500          # CD27 missense
ukbppp GCST90468615 rs34101571 1:30738000-30740100      # LAPTM5 Pro135Ser
ukbppp GCST90468615 rs1801274 1:161508900-161511000     # FCGR2A His131Arg

# 3. BloodVariome preprint (Lopez de Lapuente Portilla et al. 2026), supplementary tables, from Europe PMC
#    (preprint PPR1217052; the zip holds EMS215071-supplement-Supplementary_Tables.xlsx).
BVX="$DL/bloodvariome/EMS215071-supplement-Supplementary_Tables.xlsx"
BVURL="https://www.ebi.ac.uk/europepmc/webservices/rest/PPR1217052/supplementaryFiles"
if [ "$CHECK_ONLY" = "1" ]; then check "$BVURL"
elif [ -s "$BVX" ]; then echo "have $BVX"
else
  get "$BVURL" "$DL/bloodvariome/PPR1217052_supplementaryFiles.zip"
  unzip -o -j "$DL/bloodvariome/PPR1217052_supplementaryFiles.zip" "*Supplementary_Tables.xlsx" -d "$DL/bloodvariome"
fi

# 4. BioPlex 3.0 HCT116 and HEK293T interaction networks (Huttlin et al. 2021)
get https://bioplex.hms.harvard.edu/data/BioPlex_HCT116_Network_5.5K_Dec_2019.tsv \
  "$DL/bioplex/BioPlex_HCT116_Network_5.5K_Dec_2019.tsv"
get https://bioplex.hms.harvard.edu/data/BioPlex_293T_Network_10K_Dec_2019.tsv \
  "$DL/bioplex/BioPlex_293T_Network_10K_Dec_2019.tsv"

# 5. UniProtKB/Swiss-Prot human proteome (gene names, subcellular location, domains, InterPro). The analysis used
#    release 2026_04 (November 4, 2026; 20,429 entries, streamed from the same API with further columns); 04_bioplex.py
#    reads only the gene-name, subcellular-location, and InterPro columns.
UP="$DL/uniprot/uniprot_human_sp.tsv.gz"
UPURL="https://rest.uniprot.org/uniprotkb/stream?format=tsv&query=%28reviewed%3Atrue%29%20AND%20%28organism_id%3A9606%29&fields=accession%2Cid%2Cgene_primary%2Cgene_names%2Ccc_subcellular_location%2Cft_domain%2Cxref_interpro"
if [ "$CHECK_ONLY" = "1" ]; then check "$UPURL"
elif [ -s "$UP" ]; then echo "have $UP"
else
  curl -fsSL --retry 5 --retry-delay 10 "$UPURL" | gzip -n > "$UP.part"
  mv "$UP.part" "$UP"
fi
echo "fetch_data.sh: done"
