#!/usr/bin/env bash
# Download every public input used by analysis/cd163l1-leaked-enzymes (run from the repository root).
#
# Destination: DL = ${BB_DATA:-data}/cd163l1-leaked-enzymes/dl (see shared/paths.py). Files that already exist and are
# non-empty are kept, so a second run downloads nothing. The analysis used copies downloaded on December 29, 2026. All
# inputs are open access; none needs a login or a data access agreement.
#
#   bash analysis/cd163l1-leaked-enzymes/fetch_data.sh               # everything (a few minutes)
#   CHECK_ONLY=1 bash analysis/cd163l1-leaked-enzymes/fetch_data.sh  # only check that every source answers
#
# Variants: rs4072797 (GRCh38 chr12:7,396,413 C>T; GRCh37 7,549,009), the CD163L1 Asp588Asn missense, and rs76502535
# (GRCh38 chr12:7,407,872 C>T; GRCh37 7,560,468), an intronic variant in complete linkage disequilibrium with it.
# Needs curl, the tabix command (htslib; BB_TABIX to override) and Python (BB_PYTHON, default python3).
set -euo pipefail

A=analysis/cd163l1-leaked-enzymes
DATA="${BB_DATA:-data}"
ROOT="$(pwd)"
DL="$DATA/cd163l1-leaked-enzymes/dl"
case "$DL" in /*) ;; *) DL="$ROOT/$DL" ;; esac   # absolute, so the helpers below can run from /tmp
PY="${BB_PYTHON:-python3}"
TABIX="${BB_TABIX:-tabix}"
TABIX="$(command -v "$TABIX")"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0
mkdir -p "$DL"/{uniprot,gwascat,ensembl,panukb,loya_rows}

check() {  # check URL: answer must be 200 or 206
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 \
    -H 'Accept: application/json' "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

get() {  # get URL DEST (whole file)
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  echo "get  $url -> $dest"
  curl -fsSL --retry 8 --retry-delay 15 --retry-all-errors --max-time 900 -H 'Accept: application/json' \
    -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# 1. UniProt reviewed human proteome: gene names, signal peptides, transmembrane segments, subcellular location, and
#    EC numbers (release 2026_04 on the download date), to annotate the proteins moved by the haplotype.
get "https://rest.uniprot.org/uniprotkb/stream?compressed=true&format=tsv&query=%28reviewed%3Atrue%29%20AND%20%28organism_id%3A9606%29&fields=accession%2Cgene_primary%2Cgene_synonym%2Cprotein_name%2Cec%2Cft_signal%2Cft_transmem%2Ccc_subcellular_location" \
  "$DL/uniprot/human_sp.tsv.gz"

# 2. Ensembl REST: variants in linkage disequilibrium with rs4072797 in 1000 Genomes phase 3 Europeans (r2 >= 0.8,
#    500 kb window), the pairwise r2 with rs76502535, and the alleles of every variant (to align catalogued effects).
get "https://rest.ensembl.org/ld/human/rs4072797/1000GENOMES:phase_3:EUR?r2=0.8" "$DL/ensembl/ld_rs4072797_eur.json"
get "https://rest.ensembl.org/ld/human/pairwise/rs4072797/rs76502535?population_name=1000GENOMES:phase_3:EUR" \
  "$DL/ensembl/pair_rs4072797_rs76502535_eur.json"
#    Pairwise r2 and D' with rs4072797 in the ancestry of the two non-European cohorts quoted on the page: the AASK
#    lead variants in 1000 Genomes Africans and the Korean LDH lead in 1000 Genomes East Asians.
for rs in rs117950871 rs4075106 rs76502535 rs12300843; do
  get "https://rest.ensembl.org/ld/human/pairwise/rs4072797/$rs?population_name=1000GENOMES:phase_3:AFR" \
    "$DL/ensembl/pair_rs4072797_${rs}_afr.json"
done
get "https://rest.ensembl.org/ld/human/pairwise/rs4072797/rs7973752?population_name=1000GENOMES:phase_3:EAS" \
  "$DL/ensembl/pair_rs4072797_rs7973752_eas.json"
if [ "$CHECK_ONLY" = "1" ]; then
  check "https://rest.ensembl.org/variation/homo_sapiens/rs4072797?content-type=application/json"
elif [ -s "$DL/ensembl/alleles.tsv" ]; then
  echo "have $DL/ensembl/alleles.tsv"
else
  (cd /tmp && "$PY" -I "$ROOT/$A/fetch_gwascat.py" alleles "$DL/ensembl/ld_rs4072797_eur.json" rs4072797 \
    "$DL/ensembl/alleles.tsv")
fi

# 3. GWAS Catalog REST API v2: every catalogued association of rs4072797 and of each proxy (other cohorts, platforms,
#    and fluids, including serum LDH in Iceland), and the study list of the UK Biobank Olink reanalysis (Loya et al.
#    2025, PubMed 39789286; 3,049 traits) with the summary-statistics folder of each study.
if [ "$CHECK_ONLY" = "1" ]; then
  check "https://www.ebi.ac.uk/gwas/rest/api/v2/associations?rs_id=rs4072797&size=1"
  check "https://www.ebi.ac.uk/gwas/rest/api/v2/studies?pubmed_id=39789286&size=1"
else
  f="$DL/gwascat/assoc_rs4072797_proxies.tsv"
  [ -s "$f" ] && echo "have $f" || (cd /tmp && "$PY" -I "$ROOT/$A/fetch_gwascat.py" assoc \
    "$DL/ensembl/ld_rs4072797_eur.json" rs4072797 "$f")
  f="$DL/gwascat/studies_39789286.tsv"
  [ -s "$f" ] && echo "have $f" || (cd /tmp && "$PY" -I "$ROOT/$A/fetch_gwascat.py" studies 39789286 "$f")
fi

# 4. Pan-UK Biobank (2021 release, flat files on AWS): serum AST, ALT, GGT, and ALP (inverse-rank-normalized, both
#    sexes), the rows at both variants (GRCh37) and the header, by remote tabix.
for code in 30650 30620 30730 30610; do
  url="https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files/biomarkers-$code-both_sexes-irnt.tsv.bgz"
  dest="$DL/panukb/biomarkers-$code.tsv"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; continue; fi
  if [ -s "$dest" ]; then echo "have $dest"; continue; fi
  tmp=$(mktemp -d)
  (cd /tmp && "$PY" -I "$ROOT/$A/fetch_gwascat.py" header "$url") > "$dest.part"
  (cd "$tmp" && "$TABIX" "$url" 12:7549009-7549009 12:7560468-7560468 >> "$dest.part")
  rm -rf "$tmp"
  [ "$(grep -vc '^chr' "$dest.part")" -ge 2 ] || { echo "Pan-UKB $code: rows missing" >&2; exit 1; }
  mv "$dest.part" "$dest"
done

# 5. UK Biobank Olink (Loya et al. 2025): the rows at both variants in the harmonised file of each protein below, by
#    remote tabix (header line plus rows). The list is the proteins reported to move at the haplotype (GPI, SORD, ASS1,
#    BLMH, PCBD1, and, with the same allele, DNPEP, GSR, NADK, and NPTX2) and the neighboring receptor CD163.
if [ "$CHECK_ONLY" != "1" ]; then
  (cd /tmp && "$PY" -I "$ROOT/$A/fetch_olink_rows.py" "$DL/gwascat/studies_39789286.tsv" "$DL/loya_rows" "$TABIX" 3 \
    GPI SORD ASS1 BLMH DNPEP GSR PCBD1 NADK NPTX2 CD163)
fi

if [ "$CHECK_ONLY" = "1" ] && [ "$FAILED" -gt 0 ]; then echo "$FAILED sources failed" >&2; exit 1; fi
echo "fetch_data.sh: done"
