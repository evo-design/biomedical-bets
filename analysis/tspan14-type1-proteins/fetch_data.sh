#!/usr/bin/env bash
# Download every public input used by analysis/tspan14-type1-proteins (run from the repository root).
#
# Destination: DL = ${BB_DATA:-data}/tspan14-type1-proteins/dl (see shared/paths.py). Files that already exist and
# are non-empty are kept, so a second run downloads nothing. A file or Open Targets dataset directory may be a symbolic
# link to an existing complete copy of the same release; links are only checked, never written to. The analysis used
# copies downloaded on December 22-29, 2026. All inputs are open access; none needs a login.
#
#   bash analysis/tspan14-type1-proteins/fetch_data.sh
#
# Inputs
#   NHGRI-EBI GWAS Catalog bulk release of December 8, 2026: all associations (ontology-annotated zip) and the study
#     table v1.0.3.1 (curated Loya et al. 2025 protein hits; study accessions of the replication cohorts)
#   MANE Select v1.5 summary (NCBI) and the HGNC complete set: gene coordinates and symbol aliases
#   UniProtKB/Swiss-Prot human entries, release 2026_04, from the UniProt REST stream (topology annotations)
#   eQTLGen phase I cis-eQTLs (FDR < 0.05; Vosa et al. 2021), whole blood
#   Open Targets Platform release 26.12 parquet outputs (study, credible_set, credible_set_variant, colocalisation,
#     target), http://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output/<dataset>/
#   then 00_fetch.py: GWAS Catalog harmonised summary statistics in chr10:80.40-80.60 Mb (remote tabix; streamed for
#     AGES) and Ensembl REST linkage disequilibrium
# Needs curl, tabix (htslib; BB_TABIX to override) and Python (BB_PYTHON, default python3).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/tspan14-type1-proteins/dl"
PY="${BB_PYTHON:-python3}"
A=analysis/tspan14-type1-proteins
GC=http://ftp.ebi.ac.uk/pub/databases/gwas/releases/2026/12/08
OTURL=http://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output
MANEURL=https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5/MANE.GRCh38.v1.5.summary.txt.gz
HGNCURL=https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt
EQTLGEN=https://download.gcc.rug.nl/downloads/eqtlgen/cis-eqtl/2019-12-11-cis-eQTLsFDR0.05-ProbeLevel-CohortInfoRemoved-BonferroniAdded.txt.gz
UPURL='https://rest.uniprot.org/uniprotkb/stream?compressed=true&format=tsv&query=%28organism_id%3A9606%29%20AND%20%28reviewed%3Atrue%29&fields=accession%2Cgene_primary%2Cprotein_name%2Cannotation_score%2Ccc_subcellular_location%2Ckeyword%2Cft_transmem%2Cft_signal%2Cft_topo_dom'
mkdir -p "$DL"/{gwascat,regions,api,ref,opentargets_26.12}

get() {  # get URL DEST (whole file)
  local url="$1" dest="$2"
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  if [ -L "$(dirname "$dest")" ]; then
    echo "ERROR: $dest is missing from a linked copy; remove the link to download afresh" >&2; exit 1
  fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --retry 8 --retry-delay 15 --retry-all-errors -C - -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# ------------------------------------------------ GWAS Catalog bulk release (plain HTTP)
get "$GC/gwas-catalog-associations_ontology-annotated-full.zip" "$DL/gwascat/gwas-catalog-associations_ontology-annotated-full.zip"
get "$GC/gwas-catalog-download-studies-v1.0.3.1.tsv" "$DL/gwascat/gwas-catalog-download-studies-v1.0.3.1.tsv"

# ------------------------------------------------ gene coordinates, UniProt, eQTLGen
get "$MANEURL" "$DL/ref/MANE.GRCh38.v1.5.summary.txt.gz"
if [ ! -s "$DL/ref/hgnc_complete_set.txt.gz" ]; then
  get "$HGNCURL" "$DL/ref/hgnc_complete_set.txt"
  gzip -n "$DL/ref/hgnc_complete_set.txt"
else
  echo "have $DL/ref/hgnc_complete_set.txt.gz"
fi
UP="$DL/ref/uniprot_human_sp_2026_04.tsv.gz"
if [ ! -s "$UP" ]; then
  echo "get  UniProt REST stream -> $UP"
  curl -fsSL --retry 8 --retry-delay 15 --retry-all-errors -D "$UP.headers" -o "$UP.part" "$UPURL"
  rel=$(tr -d '\r' < "$UP.headers" | awk -F': ' 'tolower($1)=="x-uniprot-release"{print $2}' | tail -1)
  if [ "$rel" != "2026_04" ]; then
    echo "ERROR: UniProt REST now serves release '$rel', not 2026_04; topology counts may differ" >&2; exit 1
  fi
  mv "$UP.part" "$UP"
else
  echo "have $UP"
fi
get "$EQTLGEN" "$DL/ref/$(basename "$EQTLGEN")"

# ------------------------------------------------ Open Targets Platform 26.12 (bulk parquet). Release 26.12 is fixed:
# study has 2 parquet files, credible_set 1, credible_set_variant 20, colocalisation 200, target 1.
for spec in study:2 credible_set:1 credible_set_variant:20 colocalisation:200 target:1; do
  ds="${spec%%:*}"; n="${spec##*:}"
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
  [ "$have" -ge "$n" ] || { echo "ERROR: $ds has $have of $n parquet files" >&2; exit 1; }
done

# ------------------------------------------------ region extracts and API records
"$PY" "$A/00_fetch.py"
echo "fetch_data.sh: done"
