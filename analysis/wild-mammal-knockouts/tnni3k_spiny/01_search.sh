#!/usr/bin/env bash
# Optional argument is the one-based data row in assemblies.tsv. Otherwise process all genomes.
set -euo pipefail
dst="${BB_DATA:-data}/wild-mammal-knockouts/tnni3k_spiny"
n=0
while IFS=$'\t' read -r label rest; do
    [[ "$label" == "#"* ]] && continue
    n=$((n+1))
    [[ -z "${1:-}" || "$n" == "$1" ]] || continue
    out="$dst/alignments/$label.gff"
    miniprot -t "${SLURM_CPUS_PER_TASK:-4}" -j2 -N 10 -p 0.3 --outs=0.3 --outc=0.2 \
        --gff --aln --trans "$dst/genomes/$label.fna.gz" "$dst/queries.fa" > "$out.tmp"
    mv "$out.tmp" "$out"
    "${BB_PYTHON:-python3}" analysis/wild-mammal-knockouts/tnni3k_spiny/02_nucleotide.py "$label"
done < analysis/wild-mammal-knockouts/tnni3k_spiny/assemblies.tsv
