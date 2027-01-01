#!/usr/bin/env bash
# Download the public inputs of the ebf3-upstream-donor analysis. Run from the repository root:
#   bash analysis/ebf3-upstream-donor/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/ebf3-upstream-donor/fetch_data.sh    # only check that the file URLs answer
# Files land under ${BB_DATA:-data}/ebf3-upstream-donor/ (this analysis) and ${BB_DATA:-data}/public/hg38/ (shared).
# Existing files are kept, so a second run downloads nothing. Snaptron junction records are fetched by
# 01_fetch_snaptron.py and population and phenotype records by 02_fetch_population.py (both cached; the records used
# here were retrieved on December 26, 2026). All inputs are open access.
set -euo pipefail
A=analysis/ebf3-upstream-donor
DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
OWN="$DATA/ebf3-upstream-donor"
CHECK_ONLY="${CHECK_ONLY:-0}"
mkdir -p "$OWN/snaptron" "$OWN/structure" "$OWN/clinvar" "$OWN/population" "$OWN/annotation" "$PUB/hg38"

get() {  # get <url> <destination>
  if [ "$CHECK_ONLY" = "1" ]; then
    code=$(curl -sL --retry 3 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
    case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; exit 1 ;; esac
    return
  fi
  if [ -s "$2" ]; then echo "have $2"; return; fi
  echo "fetch $1"
  curl -fL --retry 5 --retry-delay 10 -o "$2.part" "$1"
  mv "$2.part" "$2"
}

# Snaptron sample tables (recount3 metadata): GTEx v8 donor (SUBJID) and tissue (SMTSD); the recount3 human SRA
# compilation (1.1 GB) for run accession, study, and sample attributes (HDBR individual, organism part, stage)
get https://snaptron.cs.jhu.edu/data/gtexv2/samples.tsv "$OWN/snaptron/gtexv2_samples.tsv"
get https://snaptron.cs.jhu.edu/data/srav3h/samples.tsv "$OWN/snaptron/srav3h_samples.tsv"

# Structures and sequences: AlphaFold DB model of EBF3 (UniProt Q9H4W6, model version 6), PDB 3MLP (mouse Ebf1
# bound to DNA), and UniProt sequences of EBF3 and of the two mouse Ebf1 isoforms. The AlphaFold DB file server
# answers some command-line clients with HTTP 403; if so, download the file from the entry page
# https://alphafold.ebi.ac.uk/entry/Q9H4W6 into the path below.
if [ "$CHECK_ONLY" = "1" ]; then
  echo "note AlphaFold DB file (may refuse command-line clients): https://alphafold.ebi.ac.uk/files/AF-Q9H4W6-F1-model_v6.cif"
else
  get https://alphafold.ebi.ac.uk/files/AF-Q9H4W6-F1-model_v6.cif "$OWN/structure/AF-Q9H4W6-F1-model_v6.cif"
fi
get https://files.rcsb.org/download/3MLP.cif "$OWN/structure/3MLP.cif"
get https://rest.uniprot.org/uniprotkb/Q9H4W6.fasta "$OWN/structure/Q9H4W6.fasta"
get https://rest.uniprot.org/uniprotkb/Q07802.fasta "$OWN/structure/Q07802.fasta"
get https://rest.uniprot.org/uniprotkb/Q07802-2.fasta "$OWN/structure/Q07802-2.fasta"

# ClinVar record of NM_001375380.1:c.781+1G>A (variation 5007669), read for its classification and criteria text
get "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=clinvar&id=5007669&rettype=vcv&is_variationid" \
    "$OWN/clinvar/VCV005007669.xml"

# UCSC hg38 genome (for the splice models); shared with other analyses
if [ "$CHECK_ONLY" = "1" ]; then
  get https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz "$PUB/hg38/hg38.fa.gz"
elif [ ! -s "$PUB/hg38/hg38.fa" ]; then
  get https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz "$PUB/hg38/hg38.fa.gz"
  gunzip -c "$PUB/hg38/hg38.fa.gz" > "$PUB/hg38/hg38.fa.part" && mv "$PUB/hg38/hg38.fa.part" "$PUB/hg38/hg38.fa"
else
  echo "have $PUB/hg38/hg38.fa"
fi

if [ "$CHECK_ONLY" != "1" ]; then
  ${BB_PYTHON:-python3} $A/01_fetch_snaptron.py
  ${BB_PYTHON:-python3} $A/02_fetch_population.py
fi
echo "done"
