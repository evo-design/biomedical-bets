#!/usr/bin/env bash
# Download every public input of analysis/wild-mammal-knockouts/apoc3_camelids. Run from the repository root:
#   bash analysis/wild-mammal-knockouts/apoc3_camelids/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/wild-mammal-knockouts/apoc3_camelids/fetch_data.sh   # only check that the URLs answer
# Files land under ${BB_DATA:-data}/wild-mammal-knockouts/apoc3_camelids/. Existing files (or links placed there earlier) are kept, so
# a second run downloads nothing. All inputs are open access.
#
# Inputs
#   1. TOGA gene-loss tables, human (hg38) reference (Kirilenko et al. 2023, Science), from
#      https://genome.senckenberg.de/download/TOGA/human_hg38_reference/ : overview.table.tsv; loss_summ_data.tsv.gz
#      (gene, transcript, and projection status calls) for each of the 681 assemblies in toga_assemblies.tsv; and
#      geneInactivatingMutations.tsv.gz for the even-toed ungulates (Tylopoda, Suina, Ruminantia, Whippomorpha).
#      Set TOGA_MIRROR to a local copy of the server's species tables (<order>/<assembly>/...) to link files instead
#      of downloading them (about 1.4 GB).
#   2. Seven genome regions (regions.tsv), five query proteins (queries.tsv), and four NCBI RefSeq protein records
#      (refseq_models.tsv) from NCBI E-utilities and UniProt, by 00_fetch_inputs.py.
#   3. Liver RNA sequencing of two Bactrian camels (rnaseq_runs.tsv): the first 4,000,000 spots of each run, read
#      from NCBI SRA with fastq-dump (SRA Toolkit; set SRA_BIN to its directory if it is not on PATH) and kept as
#      gzipped FASTQ (about 0.8 GB per run). This runs as a SLURM job (rna_fetch.sbatch, submitted with --wait).
set -euo pipefail
A=analysis/wild-mammal-knockouts/apoc3_camelids
DATA="${BB_DATA:-data}"
OWN="$DATA/wild-mammal-knockouts/apoc3_camelids"
PY="${BB_PYTHON:-python3}"
CHECK_ONLY="${CHECK_ONLY:-0}"
TOGA=https://genome.senckenberg.de/download/TOGA/human_hg38_reference
TOGA_MIRROR="${TOGA_MIRROR:-}"
FAILED=0
mkdir -p "$OWN/toga" "$OWN/rnaseq" data/logs

check() {
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

get() {  # get URL DEST [MIRROR_FILE]
  local url="$1" dest="$2" mirror="${3:-}"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then return 0; fi
  mkdir -p "$(dirname "$dest")"
  if [ -n "$mirror" ] && [ -s "$mirror" ]; then ln -s "$mirror" "$dest"; return 0; fi
  echo "get  $url -> $dest"
  curl -fsSL --retry 10 --retry-delay 20 --retry-connrefused -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# 1. TOGA
get "$TOGA/overview.table.tsv" "$OWN/toga/overview.table.tsv" "$TOGA_MIRROR/../overview.table.tsv"
n=0
while IFS=$'\t' read -r order dir; do
  case "$order" in order|"#"*|"") continue ;; esac
  if [ "$CHECK_ONLY" = "1" ] && [ "$n" -ge 3 ]; then n=$((n + 1)); continue; fi   # spot-check a few URLs only
  get "$TOGA/$order/$dir/loss_summ_data.tsv.gz" "$OWN/toga/$order/$dir/loss_summ_data.tsv.gz" "$TOGA_MIRROR/$order/$dir/loss_summ_data.tsv.gz"
  case "$order" in Tylopoda|Suina|Ruminantia|Whippomorpha)
    get "$TOGA/$order/$dir/geneInactivatingMutations.tsv.gz" "$OWN/toga/$order/$dir/geneInactivatingMutations.tsv.gz" \
        "$TOGA_MIRROR/$order/$dir/geneInactivatingMutations.tsv.gz" ;;
  esac
  n=$((n + 1))
done < "$A/toga_assemblies.tsv"
echo "TOGA assemblies: $n"

# 2. genome regions, query proteins, RefSeq models
if [ "$CHECK_ONLY" = "1" ]; then
  check "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/einfo.fcgi"
  check "https://rest.uniprot.org/uniprotkb/P02656.fasta"
else
  $PY $A/00_fetch_inputs.py
fi

# 3. liver RNA sequencing (first 4,000,000 spots of each run, both mates), read on a compute node by rna_fetch.sbatch
missing=0
while IFS=$'\t' read -r run bioproject species tissue spots; do
  case "$run" in run|"#"*|"") continue ;; esac
  if [ "$CHECK_ONLY" = "1" ]; then check "https://www.ncbi.nlm.nih.gov/sra/$run"; continue; fi
  [ -s "$OWN/rnaseq/${run}_first${spots}.fastq.gz" ] || missing=$((missing + 1))
done < "$A/rnaseq_runs.tsv"
if [ "$CHECK_ONLY" != "1" ] && [ "$missing" -gt 0 ]; then
  if [ -n "${SLURM_JOB_ID:-}" ]; then bash $A/rna_fetch.sbatch; else sbatch --wait $A/rna_fetch.sbatch > /dev/null; fi
fi

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "fetch_data.sh: done"
