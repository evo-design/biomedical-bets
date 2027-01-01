#!/usr/bin/env bash
# Run from the repository root. BB_SLURM=1 distributes the genome searches over CPU nodes.
set -euo pipefail
a=analysis/wild-mammal-knockouts/tnni3k_spiny
dst="${BB_DATA:-data}/wild-mammal-knockouts/tnni3k_spiny"
py="${BB_PYTHON:-$(command -v python3)}"
export BB_PYTHON="$py"
export PATH="${BB_TOOLS:+$BB_TOOLS:}$PATH"
case "${1:-all}" in
    all)
        bash "$a/fetch_data.sh"
        if [[ "${BB_REUSE_ALIGNMENTS:-0}" == 1 ]]; then
            # Reuse only the exact search outputs produced for this release.
            checks="$PWD/$a/alignments.sha256"
            (cd "$dst" && sha256sum -c "$checks")
        elif [[ "${BB_SLURM:-0}" == 1 ]]; then
            sbatch --wait --partition="${BB_PARTITION:-cpu}" --cpus-per-task=4 --mem=26G \
                --time=00:15:00 --output="$dst/logs/%A_%a.log" --array=1-16%6 \
                --wrap='bash analysis/wild-mammal-knockouts/tnni3k_spiny/01_search.sh "$SLURM_ARRAY_TASK_ID"'
        else
            bash "$a/01_search.sh"
        fi
        "$py" "$a/02_compare.py"
        "$py" "$a/02_nucleotide.py"
        "$py" "$a/02_toga.py"
        ;;
    figures) ;;
    *) echo "Usage: $0 [all|figures]" >&2; exit 2 ;;
esac
"$py" "$a/03_numbers.py"
"$py" "$a/04_figure.py"
