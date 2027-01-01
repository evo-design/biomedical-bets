#!/usr/bin/env bash
# Download every public input used by analysis/wild-mammal-knockouts/alkal1_bats.
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/wild-mammal-knockouts/alkal1_bats/dl
# Run from the repository root. Files that already exist and are non-empty are skipped, so a second run downloads
# nothing. All inputs are public and need no login.
#
#   bash analysis/wild-mammal-knockouts/alkal1_bats/fetch_data.sh               # download what is missing (about 15 GB)
#   CHECK_ONLY=1 bash analysis/wild-mammal-knockouts/alkal1_bats/fetch_data.sh  # only check that the URLs answer
#   TOGA_MIRROR=/path/to/copy bash ...   # link TOGA files from a local copy (server layout, or species under species_tables/)
#
# Inputs
#   1. TOGA gene-loss tables, human (hg38) reference (Kirilenko et al. 2023, Science): overview.table.tsv, and for
#      each of the 681 query assemblies listed in toga_assemblies.tsv, loss_summ_data.tsv.gz (gene, transcript, and
#      projection status calls). For the 64 bat assemblies (Chiroptera), also geneInactivatingMutations.tsv.gz.
#   2. Eighteen genome assemblies from NCBI (genomes.tsv): fifteen bats from twelve families, plus human, dog, and pig
#      as controls that carry an intact ALKAL1, as *_genomic.fna.gz.
#   3. Six human query proteins from UniProt (queries.tsv): ALKAL1, its paralog ALKAL2, the receptors ALK and LTK, and
#      ST18 and RB1CC1, the genes on either side of ALKAL1.
#   4. gnomAD v4.1 constraint metrics (loss-of-function tolerance of human ALKAL1).
#   5. Every gnomAD v4.1 (dataset gnomad_r4) variant in human ALKAL1, from the gnomAD GraphQL API, for the observed
#      loss-of-function alleles (results can change if gnomAD revises the dataset; the file used is kept as fetched).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/wild-mammal-knockouts/alkal1_bats/dl"
A=analysis/wild-mammal-knockouts/alkal1_bats
CHECK_ONLY="${CHECK_ONLY:-0}"
TOGA_MIRROR="${TOGA_MIRROR:-}"
FAILED=0
NCBI=https://ftp.ncbi.nlm.nih.gov/genomes/all
TOGA=https://genome.senckenberg.de/download/TOGA/human_hg38_reference

check() {
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --retry 10 --retry-delay 20 --retry-connrefused --retry-all-errors -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

toga_get() {  # toga_get RELATIVE_PATH (relative to the human_hg38_reference directory)
  local rel="$1" dest="$DL/toga/$1"
  if [ "$CHECK_ONLY" != "1" ] && [ ! -s "$dest" ] && [ -n "$TOGA_MIRROR" ]; then
    for m in "$TOGA_MIRROR/$rel" "$TOGA_MIRROR/species_tables/$rel"; do
      if [ -s "$m" ]; then mkdir -p "$(dirname "$dest")"; ln -s "$m" "$dest"; return 0; fi
    done
  fi
  get "$TOGA/$rel" "$dest"
}

# 1. TOGA tables
toga_get overview.table.tsv
n=0
while IFS=$'\t' read -r order dir; do
  case "$order" in order|"#"*|"") continue ;; esac
  if [ "$CHECK_ONLY" = "1" ] && [ "$n" -ge 3 ]; then n=$((n + 1)); continue; fi   # spot-check a few URLs only
  toga_get "$order/$dir/loss_summ_data.tsv.gz"
  [ "$order" = "Chiroptera" ] && toga_get "$order/$dir/geneInactivatingMutations.tsv.gz"
  n=$((n + 1))
done < "$A/toga_assemblies.tsv"
echo "TOGA assemblies: $n"

# 2. genomes
n=0
while IFS=$'\t' read -r label group family acc dir; do
  case "$label" in "#"*|"") continue ;; esac
  p="${acc:0:3}/${acc:4:3}/${acc:7:3}/${acc:10:3}"
  get "$NCBI/$p/$dir/${dir}_genomic.fna.gz" "$DL/genomes/$label.fna.gz"
  n=$((n + 1))
done < "$A/genomes.tsv"
echo "genomes: $n"

# 3. query proteins (UniProt canonical sequences)
while IFS=$'\t' read -r label acc gene note; do
  case "$label" in "#"*|"") continue ;; esac
  get "https://rest.uniprot.org/uniprotkb/$acc.fasta" "$DL/uniprot/$acc.fasta"
done < "$A/queries.tsv"

# 4. gnomAD constraint
PUB="${BB_PUBLIC:-$DATA/public}"
get https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/constraint/gnomad.v4.1.constraint_metrics.tsv \
    "$PUB/data/gnomad/gnomad.v4.1.constraint_metrics.tsv"

# 5. gnomAD variants in ALKAL1 (GraphQL POST)
GQ='{"query":"{ gene(gene_symbol: \"ALKAL1\", reference_genome: GRCh38) { variants(dataset: gnomad_r4) { variant_id hgvsp consequence lof lof_flags exome { ac an homozygote_count } genome { ac an homozygote_count } } } }"}'
dest="$DL/gnomad/ALKAL1_variants.json"
if [ "$CHECK_ONLY" = "1" ]; then
  check https://gnomad.broadinstitute.org/
elif [ ! -s "$dest" ]; then
  mkdir -p "$(dirname "$dest")"
  echo "post https://gnomad.broadinstitute.org/api (ALKAL1 variants) -> $dest"
  curl -fsS --retry 10 --retry-delay 20 --retry-all-errors -X POST https://gnomad.broadinstitute.org/api \
       -H 'Content-Type: application/json' --data "$GQ" -o "$dest.part"
  grep -q '"variants"' "$dest.part" || { echo "gnomAD API returned no variants" >&2; exit 1; }
  mv "$dest.part" "$dest"
fi

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "fetch_data.sh: done"
