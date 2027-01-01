#!/usr/bin/env bash
# Re-quantify sequencing runs from raw reads (run inside run_step.sbatch, from the repository root).
#
# Builds a salmon index of Ensembl release 85 GRCh38 cDNA plus ncRNA (k = 31) once, then for each run in
# results/runs_all.tsv streams the first N spots from NCBI SRA with fastq-dump (N = 5,000,000 for GSE198520 runs,
# 3,000,000 for R4RA runs), quantifies read 1 with salmon (automatic library type, selective alignment) and deletes the
# reads. Outputs are cached per run in $BB_DATA/synovium-visit-swap/salmon/<run>/; a run with a quant.sf is skipped.
# Salmon's estimates with several threads are not bit-for-bit repeatable, so the cache is what the later steps read.
# Tools: SALMON_BIN and SRA_BIN may point to the directories holding salmon (1.10.3 used) and sra-tools (3.4.1 used);
# otherwise they are taken from PATH. Any failed download or quantification stops the job.
set -euo pipefail
A=analysis/synovium-visit-swap
D="${BB_DATA:-data}/synovium-visit-swap"
SALMON="${SALMON_BIN:+$SALMON_BIN/}salmon"
FQD="${SRA_BIN:+$SRA_BIN/}fastq-dump"
IDX="$D/ref/salmon_e85_k31"
OUT="$D/salmon"
SCR="${TMPDIR:-/tmp}/bb_synovium-visit-swap_$$"
NPAR="${BB_QUANT_PAR:-8}"
THREADS=$(( ${SLURM_CPUS_PER_TASK:-16} / NPAR )); [ "$THREADS" -ge 1 ] || THREADS=1
mkdir -p "$OUT"
missing=$(cut -f1 "$A/results/runs_all.tsv" | while read -r r; do [ -s "$OUT/$r/quant.sf" ] || echo "$r"; done | wc -l)
if [ "$missing" -eq 0 ]; then echo "all $(wc -l < "$A/results/runs_all.tsv") runs already quantified (cached)"; exit 0; fi
mkdir -p "$SCR"
trap 'rm -rf "$SCR"' EXIT
"$SALMON" --version

if [ ! -s "$IDX/versionInfo.json" ]; then
  echo "building salmon index $(date +%H:%M:%S)"
  cat "$D/ref/Homo_sapiens.GRCh38.cdna.all.fa.gz" "$D/ref/Homo_sapiens.GRCh38.ncrna.fa.gz" > "$SCR/e85_tx.fa.gz"
  rm -rf "$IDX.part"
  "$SALMON" index -t "$SCR/e85_tx.fa.gz" -i "$IDX.part" -k 31 -p "${SLURM_CPUS_PER_TASK:-16}" > "$D/ref/salmon_index.log" 2>&1
  mv "$IDX.part" "$IDX"
  rm -f "$SCR/e85_tx.fa.gz"
fi

quant_one() {  # run layout spots
  local run=$1 spots=$3 d="$SCR/$1" t ok=0
  if [ -s "$OUT/$run/quant.sf" ]; then echo "have $run"; return 0; fi
  rm -rf "$d"; mkdir -p "$d"
  for t in 1 2 3; do
    if "$FQD" -X "$spots" --split-files --skip-technical -O "$d" "$run" > "$d/fqd.log" 2>&1; then ok=1; break; fi
    echo "fastq-dump retry $t for $run"; cat "$d/fqd.log"; rm -f "$d"/*.fastq; sleep $((30 * t))
  done
  [ "$ok" = 1 ] || { echo "fastq-dump failed for $run" >&2; return 1; }
  local r1="$d/${run}_1.fastq"; [ -s "$r1" ] || r1="$d/${run}.fastq"
  [ -s "$r1" ] || { echo "no read-1 FASTQ for $run" >&2; ls -la "$d" >&2; return 1; }
  local n=$(( $(wc -l < "$r1") / 4 ))
  [ "$n" -eq "$spots" ] || { echo "$run: $n reads streamed, expected $spots" >&2; return 1; }
  rm -rf "$OUT/$run.part"
  "$SALMON" quant -i "$IDX" -l A -r "$r1" -p "$THREADS" --validateMappings -o "$OUT/$run.part" --quiet
  mv "$OUT/$run.part" "$OUT/$run"
  rm -rf "$d"
  echo "done $run ($n reads) $(date +%H:%M:%S)"
}
export -f quant_one
export SCR OUT IDX SALMON FQD THREADS
echo "quantifying $(wc -l < $A/results/runs_all.tsv) runs, $NPAR at a time with $THREADS threads each"
xargs -a "$A/results/runs_all.tsv" -L 1 -P "$NPAR" bash -c 'quant_one "$@"' _
n=$(ls -d "$OUT"/*/ 2>/dev/null | grep -vc '\.part/$' || true)
echo "runs with salmon output: $n"
