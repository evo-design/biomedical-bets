#!/usr/bin/env bash
# Download every public input used by analysis/tmem8b-rgma (run from the repository root).
#
# Destination: DL = ${BB_DATA:-data}/tmem8b-rgma/dl (see shared/paths.py). Files that already exist and are non-empty
# are kept, so a second run downloads nothing. An Open Targets dataset directory or the GWAS Catalog association archive
# may be a symbolic link to an existing complete copy of the same release; links are only checked, never written to.
# The analysis used copies downloaded on December 24-29, 2026. All inputs are open access.
#
#   bash analysis/tmem8b-rgma/fetch_data.sh static              # study lists, Open Targets, GWAS Catalog, Ensembl
#   bash analysis/tmem8b-rgma/fetch_data.sh scan                # rows at the locus for the studies of 01_scan_list.py
#   CHECK_ONLY=1 bash analysis/tmem8b-rgma/fetch_data.sh static # only check that every source answers
#
# Inputs
#   GWAS Catalog REST API v2: every study of the UK Biobank Olink reanalysis (Loya et al. 2025, PubMed 39789286) with
#     its summary-statistics folder
#   GWAS Catalog bulk release of December 8, 2026: all studies (gives the RGMA, RGMB, and HJV studies of the
#     cerebrospinal fluid SomaScan study of Western et al. 2024, PubMed 39528825, and the African-ancestry plasma
#     SomaScan RGMA study of Yang et al. 2025, PubMed 40789849) and all associations (ontology-annotated full table)
#   Harmonised summary statistics of the RGMA, RGMB, and hemojuvelin (HJV) studies of the first two publications and
#     of the Yang et al. RGMA study, rows at five
#     GRCh38 positions read by remote tabix (fetch_olink_scan.py): rs1885372 (chr9:35,838,033 A>G) and rs10738948
#     (chr9:35,833,451 T>C), the two lead variants of the plasma RGMA signal in TMEM8B; chr15:93,066,542 A>G, the lead
#     of the SomaScan RGMA and HJV signals inside RGMA; and chr1:109,274,968 G>T (rs12740374) and chr1:109,275,908 C>T,
#     two CELSR2-PSRC1-SORT1 variants used as a positive control for the HJV assays
#   Open Targets Platform release 26.12 parquet outputs (study, credible_set, credible_set_variant, target,
#     colocalisation), http://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output/<dataset>/
#   Ensembl REST (GRCh38): pairwise LD in 1000 Genomes phase 3 GBR and YRI between rs1885372 and the lead variants of
#     the other cohorts
# Needs curl, the tabix command (htslib; BB_TABIX to override), and Python (BB_PYTHON, default python3).
set -euo pipefail

A=analysis/tmem8b-rgma
DATA="${BB_DATA:-data}"
ROOT="$(pwd)"
DL="$DATA/tmem8b-rgma/dl"
case "$DL" in /*) ;; *) DL="$ROOT/$DL" ;; esac   # absolute, so the helpers below can run from /tmp
PY="${BB_PYTHON:-python3}"
TABIX="${BB_TABIX:-tabix}"
CHECK_ONLY="${CHECK_ONLY:-0}"
STAGE="${1:-static}"
FAILED=0
OTURL="http://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output"
GC="http://ftp.ebi.ac.uk/pub/databases/gwas/releases/2026/12/08"
ENS="https://rest.ensembl.org"
REGIONS="9:35838033-35838033,9:35833451-35833451,15:93066542-93066542,1:109274968-109274968,1:109275908-109275908"
mkdir -p "$DL"/{gwascat,loya_scan,csf_scan,afr_scan,ensembl,opentargets_26.12}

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
  # 1. GWAS Catalog REST API v2: every study of Loya et al. 2025 (3,049 Olink traits).
  for pmid in 39789286; do
    if [ "$CHECK_ONLY" = "1" ]; then check "https://www.ebi.ac.uk/gwas/rest/api/v2/studies?pubmed_id=$pmid&size=1"; continue; fi
    f="$DL/gwascat/studies_$pmid.tsv"
    if [ -s "$f" ]; then echo "have $f"; else (cd /tmp && "$PY" -I "$ROOT/$A/fetch_gwascat.py" studies "$pmid" "$f"); fi
  done

  # 2. Open Targets Platform 26.12 (bulk parquet). Release 26.12 is fixed: study has 2 parquet files, credible_set 1,
  #    credible_set_variant 20, target 1, colocalisation 200 (about 12 GB). A dataset that already has all its files
  #    is not listed again; otherwise the server directory is listed and every missing file is downloaded.
  for spec in study:2 credible_set:1 credible_set_variant:20 target:1 colocalisation:200; do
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

  # 3. GWAS Catalog bulk release (December 8, 2026): every curated association (p <= 1e-5), used for the RGMA,
  #    RGMB, and hemojuvelin rows of other cohorts at 9p13, and every study (138 MB).
  get "$GC/gwas-catalog-associations_ontology-annotated-full.zip" \
    "$DL/gwascat/gwas-catalog-associations_ontology-annotated-full.zip"
  get "$GC/gwas-catalog-download-studies-v1.0.3.1.tsv" "$DL/gwascat/gwas-catalog-download-studies-v1.0.3.1.tsv"

  # 4. Ensembl REST: pairwise LD (1000 Genomes phase 3) between rs1885372 and the lead variants of other cohorts and
  #    traits, and between rs12740374 and rs646776 (the SORT1 control).
  for pop in GBR YRI; do
    for v in rs10738948 rs10758327 rs13292880 rs2236291 rs2236293 rs2281645 rs2789750; do
      get "$ENS/ld/human/pairwise/rs1885372/$v?population_name=1000GENOMES:phase_3:$pop;content-type=application/json" \
        "$DL/ensembl/ld_rs1885372_${v}_$pop.json"
    done
  done
  get "$ENS/ld/human/pairwise/rs12740374/rs646776?population_name=1000GENOMES:phase_3:GBR;content-type=application/json" \
    "$DL/ensembl/ld_rs12740374_rs646776_GBR.json"
elif [ "$STAGE" = "scan" ]; then
  # 5. Rows at the five positions in each harmonised file listed by 01_scan_list.py (UK Biobank Olink RGMA, RGMB, and
  #    HJV; cerebrospinal fluid SomaScan RGMA, RGMB, and HJV; African-ancestry plasma SomaScan RGMA), by remote tabix
  #    (about 10 s per file).
  if [ "$CHECK_ONLY" = "1" ]; then
    check "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90470001-GCST90471000/GCST90470463/harmonised/GCST90470463.h.tsv.gz.tbi"
  else
    for set in loya csf afr; do
      list="$ROOT/$A/results/scan_set_$set.tsv"
      [ -s "$list" ] || { echo "ERROR: $list missing; run 01_scan_list.py first" >&2; exit 1; }
      (cd /tmp && "$PY" -I "$ROOT/$A/fetch_olink_scan.py" "$list" "$DL/${set}_scan" "$REGIONS" \
        "$(command -v "$TABIX")" 3)
    done
  fi
else
  echo "usage: $0 [static|scan]" >&2; exit 2
fi

if [ "$CHECK_ONLY" = "1" ]; then
  [ "$FAILED" = 0 ] || { echo "$FAILED source(s) did not answer" >&2; exit 1; }
  echo "all sources answer"
fi
echo "fetch_data.sh $STAGE done"
