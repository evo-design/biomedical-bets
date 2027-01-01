#!/usr/bin/env bash
# Download every public input of analysis/wild-mammal-knockouts/abcg8_seals. Run from the repository root:
#   bash analysis/wild-mammal-knockouts/abcg8_seals/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/wild-mammal-knockouts/abcg8_seals/fetch_data.sh   # only check that the URLs answer
# Files land under ${BB_DATA:-data}/wild-mammal-knockouts/abcg8_seals/. Existing files (or links placed there earlier) are kept, so
# a second run downloads nothing. All inputs are open access.
#
# Inputs
#   1. TOGA gene-loss tables, human (hg38) reference (Kirilenko et al. 2023, Science), from
#      https://genome.senckenberg.de/download/TOGA/human_hg38_reference/ : overview.table.tsv, and
#      loss_summ_data.tsv.gz and geneInactivatingMutations.tsv.gz for the 85 carnivore assemblies in
#      toga_assemblies.tsv (about 450 MB). Set TOGA_MIRROR to a local copy of the server's species tables
#      (<order>/<assembly>/...) to link the files instead of downloading them.
#   2. Twenty-four genome regions around ABCG8 exon 4 (assemblies.tsv), the dog and walrus query loci, 16 NCBI RefSeq
#      mRNA records (refseq_models.tsv), and two annotated seal genome regions, from NCBI E-utilities, by
#      00_fetch_inputs.py, which also writes the CDS and the 25-mer pattern list of the four liver genes.
#   3. Read-level data, fetched in one SLURM job (reads_fetch.sbatch, submitted with --wait) when files are missing:
#      five liver RNA sequencing runs from NCBI SRA (liver_runs.tsv; SRA Toolkit, set SRA_BIN to its directory if it
#      is not on PATH), filtered to the reads that carry a 25-mer of the four genes' CDS, and the Logan per-run contig
#      sets (Chikhi et al. 2024; https://s3.amazonaws.com/logan-pub/) of eight genome sequencing runs (logan_runs.tsv),
#      filtered to the contigs that span the ABCG8 codon 163 site.
set -euo pipefail
A=analysis/wild-mammal-knockouts/abcg8_seals
DATA="${BB_DATA:-data}"
OWN="$DATA/wild-mammal-knockouts/abcg8_seals"
PY="${BB_PYTHON:-python3}"
CHECK_ONLY="${CHECK_ONLY:-0}"
TOGA=https://genome.senckenberg.de/download/TOGA/human_hg38_reference
TOGA_MIRROR="${TOGA_MIRROR:-}"
FAILED=0
mkdir -p "$OWN/toga" "$OWN/liver" "$OWN/logan" data/logs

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
get "$TOGA/overview.table.tsv" "$OWN/toga/overview.table.tsv" "${TOGA_MIRROR:+$TOGA_MIRROR/../overview.table.tsv}"
n=0
while IFS=$'\t' read -r order dir; do
  case "$order" in order|"#"*|"") continue ;; esac
  if [ "$CHECK_ONLY" = "1" ] && [ "$n" -ge 3 ]; then n=$((n + 1)); continue; fi   # spot-check a few URLs only
  for f in loss_summ_data.tsv.gz geneInactivatingMutations.tsv.gz; do
    get "$TOGA/$order/$dir/$f" "$OWN/toga/$order/$dir/$f" "${TOGA_MIRROR:+$TOGA_MIRROR/$order/$dir/$f}"
  done
  n=$((n + 1))
done < "$A/toga_assemblies.tsv"
echo "TOGA assemblies: $n"

# 2. genome regions, query loci, RefSeq records, liver k-mers
if [ "$CHECK_ONLY" = "1" ]; then
  check "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/einfo.fcgi"
else
  $PY $A/00_fetch_inputs.py
fi

# 3. read-level data (SLURM)
missing=0
while IFS=$'\t' read -r run rest; do
  case "$run" in run|"#"*|"") continue ;; esac
  if [ "$CHECK_ONLY" = "1" ]; then check "https://www.ncbi.nlm.nih.gov/sra/$run"; continue; fi
  { [ -s "$OWN/liver/$run.reads.txt" ] && [ -s "$OWN/liver/$run.nreads" ]; } || missing=$((missing + 1))
done < "$A/liver_runs.tsv"
while IFS=$'\t' read -r run rest; do
  case "$run" in run|"#"*|"") continue ;; esac
  if [ "$CHECK_ONLY" = "1" ]; then check "https://s3.amazonaws.com/logan-pub/c/$run/$run.contigs.fa.zst"; continue; fi
  grep -qs '^# contigs scanned' "$OWN/logan/$run.flank.tsv" || missing=$((missing + 1))
done < "$A/logan_runs.tsv"
if [ "$CHECK_ONLY" != "1" ] && [ "$missing" -gt 0 ]; then
  if [ -n "${SLURM_JOB_ID:-}" ]; then bash $A/reads_fetch.sbatch; else sbatch --wait $A/reads_fetch.sbatch > /dev/null; fi
fi

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "fetch_data.sh: done"
