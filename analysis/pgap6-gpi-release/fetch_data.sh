#!/usr/bin/env bash
# Download every public input used by analysis/pgap6-gpi-release (run from the repository root).
#
# Destination: DL = ${BB_DATA:-data}/pgap6-gpi-release/dl (see shared/paths.py). Files that already exist and are
# non-empty are kept, so a second run downloads nothing. An Open Targets dataset directory or the GWAS Catalog
# association archive may be a symbolic link to an existing complete copy of the same release; links are only checked,
# never written to. The analysis used copies downloaded on December 24-29, 2026. All inputs are open access.
#
#   bash analysis/pgap6-gpi-release/fetch_data.sh static        # study list, UniProt, Lee 2020, Open Targets, catalog, Ensembl
#   bash analysis/pgap6-gpi-release/fetch_data.sh scan          # Olink rows for the proteins of results/scan_set.tsv
#   CHECK_ONLY=1 bash analysis/pgap6-gpi-release/fetch_data.sh static  # only check that every source answers
#
# Inputs
#   GWAS Catalog REST API v2: every study of the UK Biobank Olink reanalysis (Loya et al. 2025, PubMed 39789286) with
#     its summary-statistics folder
#   UK Biobank Olink harmonised summary statistics (Loya et al. 2025, n 47,745), rows at four GRCh38 positions read by
#     remote tabix (fetch_olink_scan.py) from the file of every protein listed by 01_sets.py in results/scan_set.tsv
#     (every GPI-anchored protein of the panel, the proteins graded by Lee et al. 2020, the proteins named near PGAP6,
#     and 200 random proteins): rs2071916 (chr16:376,476, PGAP6 intron, tags I310V),
#     rs3743887 (chr16:374,277, PGAP6 R567W), rs28365941 (chr16:283,138, the neighboring PDIA2 signal), and
#     rs3830160 (chr16:369,092, synonymous in MRPL28)
#   UniProt reviewed human proteome (gene names, lipidation, keywords, subcellular location), REST stream
#   Lee et al. 2020 J Biol Chem (PMC7573272) article page, whose Table 1 grades 56 GPI-anchored proteins by PGAP6
#     sensitivity in HEK293 cells
#   Open Targets Platform release 26.12 parquet outputs (study, credible_set, credible_set_variant, target),
#     http://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output/<dataset>/
#   GWAS Catalog bulk release of December 8, 2026: all associations (ontology-annotated full table)
#   Ensembl REST (GRCh38): pairwise LD in 1000 Genomes phase 3 populations, and VEP for three PGAP6/MRPL28 variants
# Needs curl, the tabix command (htslib; BB_TABIX to override), and Python (BB_PYTHON, default python3).
set -euo pipefail

A=analysis/pgap6-gpi-release
DATA="${BB_DATA:-data}"
ROOT="$(pwd)"
DL="$DATA/pgap6-gpi-release/dl"
case "$DL" in /*) ;; *) DL="$ROOT/$DL" ;; esac   # absolute, so the helpers below can run from /tmp
PY="${BB_PYTHON:-python3}"
TABIX="${BB_TABIX:-tabix}"
CHECK_ONLY="${CHECK_ONLY:-0}"
STAGE="${1:-static}"
FAILED=0
OTURL="http://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output"
GC="http://ftp.ebi.ac.uk/pub/databases/gwas/releases/2026/12/08"
ENS="https://rest.ensembl.org"
REGIONS="16:376476-376476,16:374277-374277,16:283138-283138,16:369092-369092"
mkdir -p "$DL"/{gwascat,loya_scan,uniprot,lee2020,ensembl,opentargets_26.12}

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

# 3. UniProt reviewed human proteome (release 2026_04 on the download date; 20,429 entries).
get "https://rest.uniprot.org/uniprotkb/stream?compressed=true&format=tsv&query=%28reviewed%3Atrue%29%20AND%20%28organism_id%3A9606%29&fields=accession%2Cgene_primary%2Cgene_synonym%2Cft_lipid%2Ckeyword%2Ccc_subcellular_location%2Cft_signal%2Cft_transmem" \
  "$DL/uniprot/human_sp.tsv.gz"

# 4. Lee et al. 2020 (PMC7573272): the article page, parsed for Table 1 by 00_lee_table.py.
if [ "$CHECK_ONLY" = "1" ]; then
  check "https://pmc.ncbi.nlm.nih.gov/articles/PMC7573272/"
elif [ -s "$DL/lee2020/PMC7573272.html" ]; then
  echo "have $DL/lee2020/PMC7573272.html"
else
  curl -fsSL --retry 5 --retry-delay 15 -A "Mozilla/5.0" -o "$DL/lee2020/PMC7573272.html.part" \
    "https://pmc.ncbi.nlm.nih.gov/articles/PMC7573272/"
  mv "$DL/lee2020/PMC7573272.html.part" "$DL/lee2020/PMC7573272.html"
fi

# 5. Open Targets Platform 26.12 (bulk parquet). Release 26.12 is fixed: study has 2 parquet files, credible_set 1,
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

# 6. GWAS Catalog bulk release (December 8, 2026): every curated association (p <= 1e-5), used for the
#    independent-cohort rows near PGAP6.
get "$GC/gwas-catalog-associations_ontology-annotated-full.zip" "$DL/gwascat/gwas-catalog-associations_ontology-annotated-full.zip"

# 7. Ensembl REST: pairwise LD (1000 Genomes phase 3) between rs2071916 and the variants named in the analysis, and
#    VEP consequences of I310V (rs2071915-C), R567W (rs3743887-A), and rs3830160-G.
for pop in GBR YRI; do
  for v in rs2071915 rs3743887 rs3830160 rs1573733 rs3743888 rs28461437 rs3848368 rs11640313 rs763146 \
           rs61261356 rs11641693 rs11248930 rs11248931 rs12933709; do
    get "$ENS/ld/human/pairwise/rs2071916/$v?population_name=1000GENOMES:phase_3:$pop;content-type=application/json" \
      "$DL/ensembl/ld_rs2071916_${v}_$pop.json"
  done
done
for pop in GBR YRI; do   # the MRPL28 variant against the lead of the African American cohort (Katz et al.)
  get "$ENS/ld/human/pairwise/rs3830160/rs11641693?population_name=1000GENOMES:phase_3:$pop;content-type=application/json" \
    "$DL/ensembl/ld_rs3830160_rs11641693_$pop.json"
done
get "$ENS/vep/human/region/16:376432-376432:1/C?content-type=application/json" "$DL/ensembl/vep_16_376432_C.json"
get "$ENS/vep/human/region/16:374277-374277:1/A?content-type=application/json" "$DL/ensembl/vep_16_374277_A.json"
get "$ENS/vep/human/region/16:369092-369092:1/G?content-type=application/json" "$DL/ensembl/vep_16_369092_G.json"

elif [ "$STAGE" = "scan" ]; then
# 8. UK Biobank Olink (Loya et al. 2025): rows at the four positions in the harmonised file of every protein in
#    results/scan_set.tsv (01_sets.py), by remote tabix (about 10 s per file when the server answers).
if [ "$CHECK_ONLY" = "1" ]; then
  check "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90468001-GCST90469000/GCST90468803/harmonised/GCST90468803.h.tsv.gz.tbi"
else
  list="$ROOT/$A/results/scan_set.tsv"
  [ -s "$list" ] || { echo "ERROR: $list missing; run 00_lee_table.py and 01_sets.py first" >&2; exit 1; }
  (cd /tmp && "$PY" -I "$ROOT/$A/fetch_olink_scan.py" "$list" "$DL/loya_scan" "$REGIONS" "$(command -v "$TABIX")" 6)
fi
else
  echo "usage: $0 [static|scan]" >&2; exit 2
fi

if [ "$CHECK_ONLY" = "1" ]; then
  [ "$FAILED" = 0 ] || { echo "$FAILED source(s) did not answer" >&2; exit 1; }
  echo "all sources answer"
fi
echo "fetch_data.sh $STAGE done"
