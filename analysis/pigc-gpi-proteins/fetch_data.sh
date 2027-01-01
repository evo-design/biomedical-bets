#!/usr/bin/env bash
# Download every public input used by analysis/pigc-gpi-proteins (run from the repository root).
#
# Destination: DL = ${BB_DATA:-data}/pigc-gpi-proteins/dl (see shared/paths.py). Files that already exist and are
# non-empty are kept, so a second run downloads nothing. An Open Targets dataset directory or a GWAS Catalog bulk file
# may be a symbolic link to an existing complete copy of the same release; links are only checked, never written to.
# The analysis used copies downloaded on December 24-29, 2026. All inputs are open access.
#
#   bash analysis/pigc-gpi-proteins/fetch_data.sh static   # study lists, UniProt, Lee 2020, Open Targets, catalog, Ensembl
#   bash analysis/pigc-gpi-proteins/fetch_data.sh scan     # Olink rows at rs1063412 for the proteins of results/scan_set.tsv
#   bash analysis/pigc-gpi-proteins/fetch_data.sh a2d      # alpha2delta-1 (Niu et al.) and alpha2delta-3 (AGES) rows
#   CHECK_ONLY=1 bash analysis/pigc-gpi-proteins/fetch_data.sh static  # only check that every source answers
#
# Inputs
#   GWAS Catalog REST API v2: every study of the UK Biobank Olink reanalysis (Loya et al. 2025, PubMed 39789286) with
#     its summary-statistics folder
#   UK Biobank Olink harmonised summary statistics (Loya et al. 2025, n 47,745), the row at rs1063412 (chr1:172,441,827,
#     PIGC Pro266Ser) read by remote tabix (fetch_olink_scan.py) from the file of every protein listed by 01_sets.py in
#     results/scan_set.tsv (every GPI-anchored protein of the panel, the proteins graded by Lee et al. 2020, the
#     proteins named near PIGC, and 200 random proteins)
#   Harmonised summary statistics of CACNA2D1 in Niu et al. 2025 (mass spectrometry; GCST90453244, GCST90453655,
#     GCST90454030) and of CACNA2D3 in AGES-Reykjavik (Gudjonsson et al. 2022; GCST90090359), chr1:172,441,500-172,449,500
#     read by sequential HTTP byte ranges (fetch_window.py; the AGES files are plain gzip)
#   UniProt reviewed human proteome (gene names, lipidation, keywords, subcellular location), REST stream
#   Lee et al. 2020 J Biol Chem (PMC7573272) article page, whose Table 1 grades 56 GPI-anchored proteins
#   Open Targets Platform release 26.12 parquet outputs (study, credible_set, credible_set_variant, target),
#     http://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output/<dataset>/
#   GWAS Catalog bulk release of December 8, 2026: all associations (ontology-annotated full table) and all studies
#   Ensembl REST (GRCh38): pairwise LD in 1000 Genomes phase 3 GBR between rs1063412 and the cohort lead variants, and
#     VEP for rs1063412-A
#   eQTLGen phase I cis-eQTLs in whole blood (release 2019-12-11, FDR 0.05 file), the rows of rs1063412
# Needs curl, the tabix command (htslib; BB_TABIX to override), and Python (BB_PYTHON, default python3).
set -euo pipefail

A=analysis/pigc-gpi-proteins
DATA="${BB_DATA:-data}"
ROOT="$(pwd)"
DL="$DATA/pigc-gpi-proteins/dl"
case "$DL" in /*) ;; *) DL="$ROOT/$DL" ;; esac   # absolute, so the helpers below can run from /tmp
PY="${BB_PYTHON:-python3}"
TABIX="${BB_TABIX:-tabix}"
CHECK_ONLY="${CHECK_ONLY:-0}"
STAGE="${1:-static}"
FAILED=0
OTURL="http://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output"
GC="http://ftp.ebi.ac.uk/pub/databases/gwas/releases/2026/12/08"
SS="http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics"
ENS="https://rest.ensembl.org"
REGIONS="1:172441827-172441827"
WINDOW="1:172441500-172449500"
mkdir -p "$DL"/{gwascat,loya_scan,a2d,uniprot,lee2020,ensembl,eqtlgen,opentargets_26.12}

check() {  # check URL: a 1-byte range request must answer 200 or 206
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 \
    -H 'Accept: application/json' "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

get() {  # get URL DEST (whole file)
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  if [ -L "$(dirname "$dest")" ]; then
    echo "ERROR: $dest is missing from a linked copy; remove the link to download afresh" >&2; exit 1
  fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --retry 8 --retry-delay 15 --retry-all-errors --max-time 1800 -H 'Accept: application/json' \
    -A "biomedical-bets-analysis/1.0" -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
  sleep 0.2
}

if [ "$STAGE" = "static" ]; then
# 1. GWAS Catalog REST API v2: every study of the UK Biobank Olink reanalysis (3,049 traits).
if [ "$CHECK_ONLY" = "1" ]; then
  check "https://www.ebi.ac.uk/gwas/rest/api/v2/studies?pubmed_id=39789286&size=1"
elif [ -s "$DL/gwascat/studies_39789286.tsv" ]; then
  echo "have $DL/gwascat/studies_39789286.tsv"
else
  (cd /tmp && "$PY" -I "$ROOT/$A/fetch_gwascat.py" studies 39789286 "$DL/gwascat/studies_39789286.tsv")
fi

# 2. UniProt reviewed human proteome (release 2026_04 on the download date; 20,429 entries).
get "https://rest.uniprot.org/uniprotkb/stream?compressed=true&format=tsv&query=%28reviewed%3Atrue%29%20AND%20%28organism_id%3A9606%29&fields=accession%2Cgene_primary%2Cgene_synonym%2Cft_lipid%2Ckeyword%2Ccc_subcellular_location%2Cft_signal%2Cft_transmem" \
  "$DL/uniprot/human_sp.tsv.gz"

# 3. Lee et al. 2020 (PMC7573272): the article page, parsed for Table 1 by 00_lee_table.py.
if [ "$CHECK_ONLY" = "1" ]; then
  check "https://pmc.ncbi.nlm.nih.gov/articles/PMC7573272/"
elif [ -s "$DL/lee2020/PMC7573272.html" ]; then
  echo "have $DL/lee2020/PMC7573272.html"
else
  curl -fsSL --retry 5 --retry-delay 15 -A "Mozilla/5.0" -o "$DL/lee2020/PMC7573272.html.part" \
    "https://pmc.ncbi.nlm.nih.gov/articles/PMC7573272/"
  mv "$DL/lee2020/PMC7573272.html.part" "$DL/lee2020/PMC7573272.html"
fi

# 4. Open Targets Platform 26.12 (bulk parquet). Release 26.12 is fixed: study has 2 parquet files, credible_set 1,
#    credible_set_variant 20, target 1. A dataset that already has all its files is not listed again; otherwise the
#    server directory is listed and every missing file is downloaded.
for spec in study:2 credible_set:1 credible_set_variant:20 target:1; do
  ds="${spec%%:*}"; n="${spec##*:}"
  if [ "$CHECK_ONLY" = "1" ]; then check "$OTURL/$ds/"; continue; fi
  mkdir -p "$DL/opentargets_26.12/$ds"
  have=$(find -L "$DL/opentargets_26.12/$ds" -maxdepth 1 -name '*.parquet' -size +0 | wc -l)
  if [ "$have" -lt "$n" ]; then
    listing=$(curl -fsSL --retry 5 --retry-delay 20 --max-time 300 "$OTURL/$ds/")
    files=$(printf '%s\n' "$listing" | grep -o 'href="[^"/?]*\.parquet"' | sed 's/^href="//; s/"$//' | sort -u)
    [ -n "$files" ] || { echo "ERROR: no parquet files listed at $OTURL/$ds/" >&2; exit 1; }
    for f in $files; do
      dest="$DL/opentargets_26.12/$ds/$f"
      [ -s "$dest" ] && continue
      get "$OTURL/$ds/$f" "$dest"
    done
    have=$(find -L "$DL/opentargets_26.12/$ds" -maxdepth 1 -name '*.parquet' -size +0 | wc -l)
  fi
  echo "have $DL/opentargets_26.12/$ds ($have of $n parquet files)"
  [ "$have" -ge "$n" ] || { echo "ERROR: $ds incomplete" >&2; exit 1; }
done

# 5. GWAS Catalog bulk release (December 8, 2026): every curated association (p <= 1e-5) and every study.
get "$GC/gwas-catalog-associations_ontology-annotated-full.zip" "$DL/gwascat/gwas-catalog-associations_ontology-annotated-full.zip"
get "$GC/gwas-catalog-download-studies-v1.0.3.1.tsv" "$DL/gwascat/gwas-catalog-download-studies-v1.0.3.1.tsv"

# 6. Ensembl REST: pairwise LD (1000 Genomes phase 3 GBR) between rs1063412 and the lead variants named in the
#    analysis, and the VEP consequence of rs1063412-A.
for v in rs2269615 rs2301455 rs3213563 rs200139225 rs10752957 rs2285170 rs4145436 rs12076560 rs35527973; do
  get "$ENS/ld/human/pairwise/rs1063412/$v?population_name=1000GENOMES:phase_3:GBR;content-type=application/json" \
    "$DL/ensembl/ld_rs1063412_${v}_GBR.json"
done
get "$ENS/vep/human/region/1:172441827-172441827:1/A?content-type=application/json" "$DL/ensembl/vep_1_172441827_A.json"

# 7. eQTLGen phase I cis-eQTLs (whole blood, release 2019-12-11, FDR 0.05 file, 323 MB; may be a symbolic link to an
#    existing complete copy), then the rows of rs1063412.
EQF=2019-12-11-cis-eQTLsFDR0.05-ProbeLevel-CohortInfoRemoved-BonferroniAdded.txt.gz
get "https://molgenis26.gcc.rug.nl/downloads/eqtlgen/cis-eqtl/$EQF" "$DL/eqtlgen/$EQF"
if [ "$CHECK_ONLY" != "1" ]; then
  if [ -s "$DL/eqtlgen/eqtlgen_cis_rs1063412.tsv" ]; then
    echo "have $DL/eqtlgen/eqtlgen_cis_rs1063412.tsv"
  else
    gzip -dc "$DL/eqtlgen/$EQF" | awk -F'\t' 'NR == 1 || $2 == "rs1063412"' > "$DL/eqtlgen/eqtlgen_cis_rs1063412.tsv.part"
    mv "$DL/eqtlgen/eqtlgen_cis_rs1063412.tsv.part" "$DL/eqtlgen/eqtlgen_cis_rs1063412.tsv"
  fi
fi

elif [ "$STAGE" = "scan" ]; then
# 7. UK Biobank Olink (Loya et al. 2025): the row at rs1063412 in the harmonised file of every protein in
#    results/scan_set.tsv (01_sets.py), by remote tabix (about 10 s per file when the server answers).
if [ "$CHECK_ONLY" = "1" ]; then
  check "$SS/GCST90468001-GCST90469000/GCST90468598/harmonised/GCST90468598.h.tsv.gz.tbi"
else
  list="$ROOT/$A/results/scan_set.tsv"
  [ -s "$list" ] || { echo "ERROR: $list missing; run 00_lee_table.py and 01_sets.py first" >&2; exit 1; }
  (cd /tmp && "$PY" -I "$ROOT/$A/fetch_olink_scan.py" "$list" "$DL/loya_scan" "$REGIONS" "$(command -v "$TABIX")" 6)
fi

elif [ "$STAGE" = "a2d" ]; then
# 8. alpha2delta-1 (CACNA2D1, Niu et al. 2025, plasma mass spectrometry: two HOLBAEK samples and one GALAXY sample)
#    and alpha2delta-3 (CACNA2D3, AGES-Reykjavik SomaScan, Gudjonsson et al. 2022): rows in the window around PIGC.
for spec in GCST90453244:GCST90453001-GCST90454000 GCST90453655:GCST90453001-GCST90454000 \
            GCST90454030:GCST90454001-GCST90455000 GCST90090359:GCST90090001-GCST90091000; do
  acc="${spec%%:*}"; rng="${spec##*:}"
  if [ "$CHECK_ONLY" = "1" ]; then check "$SS/$rng/$acc/harmonised/"; continue; fi
  if [ -s "$DL/a2d/$acc.tsv" ]; then echo "have $DL/a2d/$acc.tsv"; continue; fi
  (cd /tmp && "$PY" -I "$ROOT/$A/fetch_window.py" "$SS/$rng/$acc" "$DL/a2d/$acc.tsv" "$WINDOW")
done
else
  echo "usage: $0 [static|scan|a2d]" >&2; exit 2
fi

if [ "$CHECK_ONLY" = "1" ]; then
  [ "$FAILED" = 0 ] || { echo "$FAILED source(s) did not answer" >&2; exit 1; }
  echo "all sources answer"
fi
echo "fetch_data.sh $STAGE done"
