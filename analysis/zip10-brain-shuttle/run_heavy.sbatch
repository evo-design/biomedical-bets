#!/bin/bash
# The memory-heavy steps of the zip10-brain-shuttle pipeline, chained in one SLURM job. Submit from the repository
# root (run_all.sh does this):
#   sbatch --wait analysis/zip10-brain-shuttle/run_heavy.sbatch            # every step
#   sbatch --wait analysis/zip10-brain-shuttle/run_heavy.sbatch census gse  # only the named steps
# Steps: census (CELLxGENE Census pull; a cached download, each part skipped when its output exists), hpa, yang,
# garcia, gse (GSE310554), census_pb. Interpreters: BB_PYTHON, CENSUS_PY (cellxgene_census), BB_RSCRIPT (R with
# Matrix). The partition names belong to our cluster; change them for yours.
#SBATCH --job-name=bb_zip10-brain-shuttle_heavy
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
A=analysis/zip10-brain-shuttle
C="${BB_DATA:-data}/zip10-brain-shuttle/census"
PY="${BB_PYTHON:-python3}"
CPY="${CENSUS_PY:-$PY}"
RS="${BB_RSCRIPT:-Rscript}"
steps=("$@")
[ ${#steps[@]} -eq 0 ] && steps=(census hpa yang garcia gse census_pb)
cd "$A"
case "$C" in /*) ;; *) C="$SLURM_SUBMIT_DIR/$C" ;; esac   # BB_DATA may be absolute or relative to the repository
for s in "${steps[@]}"; do
  echo "== step $s $(date)"
  case "$s" in
    census)
      [ -s "$C/groups.tsv" ] || "$CPY" -u 05_census_pull.py obs
      for i in 0 1 2 3; do
        [ -f "$C/shard_${i}_of_4.done" ] || "$CPY" -u 05_census_pull.py x "$i" 4
      done
      [ -f "$C/DONE" ] || "$CPY" -u 05_census_pull.py merge 4
      ;;
    hpa) "$PY" -u 02_hpa.py ;;
    yang) "$PY" -u 03_yang_pb.py ;;
    garcia) "$RS" 04_garcia_pb.R human; "$RS" 04_garcia_pb.R humanHD ;;
    gse) "$PY" -u 03b_gse310554_pb.py ;;
    census_pb) "$PY" -u 06_census_pb.py ;;
    *) echo "unknown step $s" >&2; exit 2 ;;
  esac
done
echo "== done $(date)"
