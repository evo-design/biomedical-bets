#!/usr/bin/env bash
# Reuse the same versioned genomes and TOGA tables as the FAT10 analysis when available.
set -euo pipefail
a=analysis/wild-mammal-knockouts/tnni3k_spiny
data=${BB_DATA:-data}
dst="$data/wild-mammal-knockouts/tnni3k_spiny"
mkdir -p "$dst"/{genomes,proteins,alignments,logs}
fetch() {
    if [[ ! -s "$2" ]]; then
        curl -fSL --retry 5 --retry-all-errors -o "$2.part" "$1"
        mv "$2.part" "$2"
    fi
}
while IFS=$'\t' read -r label species group acc name note; do
    [[ "$label" == "#"* ]] && continue
    ncbi=https://ftp.ncbi.nlm.nih.gov/genomes/all/${acc:0:3}/${acc:4:3}/${acc:7:3}/${acc:10:3}
    file="${acc}_${name}"
    old="$data/wild-mammal-knockouts/ubd_spiny/dl/genomes/$label.fna.gz"
    new="$dst/genomes/$label.fna.gz"
    if [[ -s "$old" && ! -e "$new" ]]; then ln -s "$(realpath "$old")" "$new"; fi
    fetch "$ncbi/$file/${file}_genomic.fna.gz" "$new"
done < "$a/assemblies.tsv"
checks="$PWD/$a/genomes.sha256"
if ! (cd "$dst" && sha256sum -c --quiet "$checks"); then
    echo "A genome file differs from the copy used here. See README.md." >&2
    exit 1
fi
while IFS=$'\t' read -r query acc checksum; do
    [[ "$query" == query ]] && continue
    fetch "https://rest.uniprot.org/uniprotkb/$acc.fasta" "$dst/proteins/$acc.fa"
    sequence=$(grep -v '^>' "$dst/proteins/$acc.fa" | tr -d '[:space:]')
    if [[ $(printf %s "$sequence" | sha256sum | cut -d' ' -f1) != "$checksum" ]]; then
        echo "Query sequence changed for $acc. Check the release in README.md." >&2
        exit 1
    fi
    printf '>%s\n%s\n' "$query" "$sequence"
done < "$a/queries.tsv" > "$dst/queries.fa.tmp"
mv "$dst/queries.fa.tmp" "$dst/queries.fa"
# TOGA loss summaries (human hg38 reference) for every rodent assembly, accessed December 27, 2026.
toga=https://genome.senckenberg.de/download/TOGA/human_hg38_reference/Rodentia
told="$data/wild-mammal-knockouts/ubd_spiny/dl/toga"
mkdir -p "$dst/toga"
if [[ ! -s "$dst/toga/dirs_Rodentia.txt" ]]; then
    if [[ -s "$told/dirs_Rodentia.txt" ]]; then
        cp "$told/dirs_Rodentia.txt" "$dst/toga/dirs_Rodentia.txt"
    else
        curl -fsSL --retry 5 --retry-all-errors "$toga/" | grep -o 'href="[^"?/][^"]*/"' \
            | sed 's/href="//; s/\/"$//' | sort -u > "$dst/toga/dirs_Rodentia.txt.part"
        mv "$dst/toga/dirs_Rodentia.txt.part" "$dst/toga/dirs_Rodentia.txt"
    fi
fi
while read -r dir; do
    [[ -n "$dir" ]] || continue
    mkdir -p "$dst/toga/$dir"
    old="$told/Rodentia/$dir/loss_summ_data.tsv.gz"
    new="$dst/toga/$dir/loss_summ_data.tsv.gz"
    if [[ -s "$old" && ! -e "$new" ]]; then ln -s "$(realpath "$old")" "$new"; fi
    fetch "$toga/$dir/loss_summ_data.tsv.gz" "$new"
done < "$dst/toga/dirs_Rodentia.txt"
checks="$PWD/$a/toga.sha256"
if ! (cd "$dst/toga" && sha256sum -c --quiet "$checks"); then
    echo "TOGA tables differ from the release used here. See README.md." >&2
    exit 1
fi
