#!/usr/bin/env bash
# Download every public input used by analysis/scara5-tenascin (run from the repository root).
#
# Destination: DL = ${BB_DATA:-data}/scara5-tenascin/dl (see shared/paths.py). Files that already exist and are non-empty
# are kept, so a second run downloads nothing. The analysis used copies downloaded on December 28 and 29, 2026. All
# inputs are open access; none needs a login or a data access agreement.
#
#   bash analysis/scara5-tenascin/fetch_data.sh               # everything (about 50 MB kept)
#   CHECK_ONLY=1 bash analysis/scara5-tenascin/fetch_data.sh  # only check that every source answers
#
# Needs curl, the tabix command (htslib; BB_TABIX to override), and Python (BB_PYTHON, default python3) with pandas.
set -euo pipefail

A=analysis/scara5-tenascin
DATA="${BB_DATA:-data}"
ROOT="$(pwd)"
DL="$DATA/scara5-tenascin/dl"
case "$DL" in /*) ;; *) DL="$ROOT/$DL" ;; esac   # absolute, so the helpers below can run from /tmp
PY="${BB_PYTHON:-python3}"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0
mkdir -p "$DL"/{rows,tbi,gwascat,gtex,ensembl,1kg}

check() {  # check URL: answer must be 200 or 206
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

api() {  # api DEST SUBCOMMAND ARGS... : run fetch_api.py unless DEST exists
  local dest="$1"; shift
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  (cd /tmp && "$PY" -I "$ROOT/$A/fetch_api.py" "$@" "$dest")
}

if [ "$CHECK_ONLY" = "1" ]; then
  check "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90470001-GCST90471000/GCST90470895/harmonised/GCST90470895.h.tsv.gz.tbi"
  check "https://www.ebi.ac.uk/gwas/rest/api/v2/studies/GCST90470895"
  check "https://gtexportal.org/api/v2/"
  check "https://rest.ensembl.org/info/ping?content-type=application/json"
  check "https://1000genomes.s3.amazonaws.com/release/20130502/ALL.chr8.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz.tbi"
  if [ "$FAILED" -gt 0 ]; then echo "$FAILED sources failed" >&2; exit 1; fi
  exit 0
fi

# 1. GWAS Catalog harmonized summary statistics (GRCh38), windows listed in regions.tsv, read by remote tabix:
#    UK Biobank Pharma Proteomics Project (UKB-PPP) Olink SCARA5, TNC, MATN2, TNN, TNXB, TNR, VWF, CLU, and PRELP across
#    chr8:27.55-28.10 Mb (Loya et al. 2025); Qatar SomaScan TNC; mass-spectrometry TNC in children (Niu et al. 2025);
#    Knight ADRC SomaScan SCARA5; and cerebrospinal fluid TNC, SCARA5, TNN, and MATN2 (Western et al. 2024 and 2026).
(cd /tmp && "$PY" -I "$ROOT/$A/fetch_regions.py" "$ROOT/$A/regions.tsv" "$DL")

# 2. GWAS Catalog study records of every accession used, and the cataloged associations of rs2685412 (Fenland
#    SomaScan) and rs2685417 (AGES-Reykjavik SomaScan; that harmonized file has no tabix index).
ACCS=$(tail -n +2 "$ROOT/$A/regions.tsv" | cut -f1 | sort -u | paste -sd, -),GCST90249798,GCST90088611
api "$DL/gwascat/study_records.json" study "$ACCS"
api "$DL/gwascat/assoc_rs2685412.json" assoc rs2685412
api "$DL/gwascat/assoc_rs2685417.json" assoc rs2685417

# 3. GTEx Portal API v2: single-tissue eQTLs of rs2685412 in GTEx v8 and v10.
api "$DL/gtex/rs2685412_v8.json" gtex chr8_27953086_C_G_b38 gtex_v8
api "$DL/gtex/rs2685412_v10.json" gtex chr8_27953086_C_G_b38 gtex_v10

# 4. Ensembl REST: LD (1000 Genomes phase 3 Europeans) between rs2685412 and the other leads, the Open Targets SCARA5
#    lead rs2726951, the AGES lead rs2685417, and rs2685421, the TNC lead reported by Deming et al. 2016 (Ensembl reports
#    no value for the low-frequency rs77422482, so it is not queried); protein-coding
#    genes in the window.
for p in rs2685421 rs2685417 rs2726951 rs1996775 rs11783561; do
  api "$DL/ensembl/ld_rs2685412_$p.json" ld rs2685412 $p
done
api "$DL/ensembl/ld_rs1996775_rs11783561.json" ld rs1996775 rs11783561
api "$DL/ensembl/genes_chr8_27550000_28100000.json" genes 8:27550000-28100000

# 5. 1000 Genomes phase 3 (GRCh37) phased genotypes across the four leads (8:27,700,000-27,830,000 on GRCh37, which
#    spans rs77422482 to rs11783561), the VCF column header, and the sample panel, for signed LD among the leads in
#    Europeans (03_annot.py). Read by remote tabix from the 1000 Genomes copy on AWS.
KG=https://1000genomes.s3.amazonaws.com/release/20130502
KGV="$KG/ALL.chr8.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz"
TABIX="${BB_TABIX:-tabix}"
if [ ! -s "$DL/1kg/integrated_call_samples_v3.20130502.ALL.panel" ]; then
  curl -sfL --retry 3 --retry-delay 5 --max-time 300 -o "$DL/1kg/integrated_call_samples_v3.20130502.ALL.panel" \
    "$KG/integrated_call_samples_v3.20130502.ALL.panel"
fi
if [ ! -s "$DL/1kg/region_chr8_27700000_27830000.vcf" ]; then
  T="$(mktemp -d)"
  (cd "$T" && "$TABIX" "$KGV" 8:27700000-27830000) > "$DL/1kg/region_chr8_27700000_27830000.vcf.part"
  mv "$DL/1kg/region_chr8_27700000_27830000.vcf.part" "$DL/1kg/region_chr8_27700000_27830000.vcf"
  rm -rf "$T"
fi
if [ ! -s "$DL/1kg/header.vcf" ]; then
  T="$(mktemp -d)"
  (cd "$T" && "$TABIX" -H "$KGV") | tail -n 1 > "$DL/1kg/header.vcf"
  rm -rf "$T"
fi

echo "fetch_data.sh: done"
