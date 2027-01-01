#!/usr/bin/env bash
# Download every public input used by analysis/adgrl2-flrt2 (run from the repository root).
#
# Destination: DL = ${BB_DATA:-data}/adgrl2-flrt2/dl (see shared/paths.py). Files that already exist and are non-empty
# are kept, so a second run downloads nothing. The analysis used copies downloaded on December 29, 2026. All inputs are
# open access; none needs a login or a data access agreement.
#
#   bash analysis/adgrl2-flrt2/fetch_data.sh               # everything (about 10 MB kept)
#   CHECK_ONLY=1 bash analysis/adgrl2-flrt2/fetch_data.sh  # only check that every source answers
#
# Variant: rs3748770 (GRCh38 chr1:81,800,220 G>A), 714 bp upstream of ADGRL2.
# Needs curl and Python (BB_PYTHON, default python3) with pandas.
set -euo pipefail

A=analysis/adgrl2-flrt2
DATA="${BB_DATA:-data}"
ROOT="$(pwd)"
DL="$DATA/adgrl2-flrt2/dl"
case "$DL" in /*) ;; *) DL="$ROOT/$DL" ;; esac   # absolute, so the helpers below can run from /tmp
PY="${BB_PYTHON:-python3}"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0
mkdir -p "$DL"/{rows,tbi,gwascat,gtex,ensembl,ages}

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
  check "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90469001-GCST90470000/GCST90469248/harmonised/GCST90469248.h.tsv.gz.tbi"
  check "https://www.ebi.ac.uk/gwas/rest/api/v2/studies/GCST90469248"
  check "https://gtexportal.org/api/v2/"
  check "https://rest.ensembl.org/info/ping?content-type=application/json"
  if [ "$FAILED" -gt 0 ]; then echo "$FAILED sources failed" >&2; exit 1; fi
  exit 0
fi

# 1. GWAS Catalog harmonized summary statistics (GRCh38), windows listed in regions.tsv, read by remote tabix:
#    UKB-PPP FLRT2 around ADGRL2 and at the TENM2, LRP1, and ADGRL3 variants (and NELL1 and CNTN2 at LRP1); UK
#    Biobank serum GGT at rs3748770 and at rs1363490 and rs7726117 (to align the TENM2 alleles); FLRT2 in
#    the Greek isolate Olink cohort of Png et al. 2021; SomaScan FLRT2, FLRT1, FLRT3, and the latrophilin aptamer in
#    the Qatar Genome Programme, Knight ADRC (European and African ancestry), AASK, and Shetland cohorts; and
#    cerebrospinal fluid FLRT2 (Olink and SomaScan) and latrophilin.
(cd /tmp && "$PY" -I "$ROOT/$A/fetch_regions.py" "$ROOT/$A/regions.tsv" "$DL")

# 2. AGES-Reykjavik SomaScan FLRT2 (GCST90087388): this harmonized file has no tabix index, so the window is read
#    from the start of the file in 8 MB HTTP ranges.
f="$DL/ages/GCST90087388_chr1_81790000_81810000.tsv"
[ -s "$f" ] || (cd /tmp && "$PY" -I "$ROOT/$A/fetch_ages.py" \
  "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90087001-GCST90088000/GCST90087388" \
  "$f" 1:81790000-81810000)

# 3. GWAS Catalog study records (trait, sample size, PubMed ID) of every accession used.
ACCS=$(tail -n +2 "$ROOT/$A/regions.tsv" | cut -f1 | sort -u | paste -sd, -),GCST90087388
api "$DL/gwascat/study_records.json" study "$ACCS"

# 4. GTEx Portal API v2: single-tissue eQTLs of rs3748770 in GTEx v8 and v10.
api "$DL/gtex/rs3748770_v8.json" gtex chr1_81800220_G_A_b38 gtex_v8
api "$DL/gtex/rs3748770_v10.json" gtex chr1_81800220_G_A_b38 gtex_v10
#    The independent liver eQTLs of ADGRL2 in GTEx v8 (rank 1 is the liver lead), and for the ADGRL3 intron variant
#    rs35872772 its GTEx variant records (it is genotyped in both releases) and its single-tissue eQTLs.
api "$DL/gtex/adgrl2_liver_independent_v8.json" gtexindep ENSG00000117114.19 Liver gtex_v8
for rel in v8 v10; do
  api "$DL/gtex/rs35872772_variant_$rel.json" gtexvar rs35872772 "gtex_$rel"
  api "$DL/gtex/rs35872772_$rel.json" gtex chr4_61358200_T_C_b38 "gtex_$rel"
done

# 5. Ensembl REST: LD between rs3748770 and rs3811468 and between rs1363490 and the liver TENM2 chromatin and
#    expression QTL rs7726117 (1000 Genomes phase 3 Europeans), protein-coding genes within 500 kb of rs3748770, and
#    the canonical ADGRL2 transcript.
api "$DL/ensembl/ld_rs3748770_rs3811468.json" ld rs3748770 rs3811468
api "$DL/ensembl/ld_rs1363490_rs7726117.json" ld rs1363490 rs7726117
api "$DL/ensembl/genes_chr1_81300000_82300000.json" genes 1:81300000-82300000
api "$DL/ensembl/adgrl2_canonical.json" canonical ENSG00000117114

# 6. Ensembl VEP (canonical transcripts): the consequences stated on the page for rs141826184 (LRP1), rs35872772
#    (ADGRL3), and rs1363490 (TENM2).
for rs in rs141826184 rs35872772 rs1363490; do
  api "$DL/ensembl/vep_$rs.json" vep "$rs"
done

echo "fetch_data.sh: done"
