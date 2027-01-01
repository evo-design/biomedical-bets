#!/usr/bin/env bash
# Download every public input of analysis/cetartiodactyl-hvem-loss. Run from the repository root:
#   bash analysis/cetartiodactyl-hvem-loss/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/cetartiodactyl-hvem-loss/fetch_data.sh   # only check that the URLs answer
# Files land under ${BB_DATA:-data}/cetartiodactyl-hvem-loss/. Existing files (or links placed there earlier) are kept,
# so a second run downloads nothing. All inputs are open access.
#
# Inputs
#   1. TOGA gene-loss tables, human (hg38) reference (Kirilenko et al. 2023, Science), from
#      https://genome.senckenberg.de/download/TOGA/human_hg38_reference/ : overview.table.tsv, and for each of the 681
#      assemblies in toga_assemblies.tsv loss_summ_data.tsv.gz (gene-level calls) and the inactivating-mutation table
#      (geneInactivatingMutations.tsv.gz; 21 primate assemblies distribute the same table as inact_mut_data.txt.gz).
#      Set TOGA_MIRROR to a local copy of the server's tree (<order>/<assembly>/...) to link files instead of
#      downloading them (about 4 GB).
#   2. Genome sequence and RefSeq annotation (GFF3) of the six assemblies in assemblies.tsv, from NCBI Datasets
#      (whole genomes, about 0.8 GB each zipped; for human, chromosome 1 only). Set DATASETS to the path of the NCBI
#      datasets command-line tool if it is not on PATH.
#   3. Human HVEM protein sequence and features (UniProt Q92956) and coding sequence and exon structure (Ensembl
#      ENST00000355716, the MANE Select transcript).
#   4. Ortholog lists of human TNFRSF14 and of its neighbor PRXL2B from the NCBI Datasets v2 API and Ensembl REST, the
#      Ensembl list of cetartiodactyl genomes, and NCBI Gene records by symbol (TNFRSF14 in human and six
#      cetartiodactyls; BTLA and CD160 in pig and cattle). These records change as the resources are updated.
#   5. Pig spleen RNA-seq run SRR35488144 (BioProject PRJNA1330310; wild-type spleen, 3 months), streamed from the SRA
#      open-data bucket by rna_align.sbatch, which aligns it to the pig locus during the compute step; here only
#      checked (CHECK_ONLY=1).
set -euo pipefail
A=analysis/cetartiodactyl-hvem-loss
DATA="${BB_DATA:-data}"
OWN="$DATA/cetartiodactyl-hvem-loss"
CHECK_ONLY="${CHECK_ONLY:-0}"
TOGA=https://genome.senckenberg.de/download/TOGA/human_hg38_reference
TOGA_MIRROR="${TOGA_MIRROR:-}"
DATASETS="${DATASETS:-datasets}"
FAILED=0
mkdir -p "$OWN/toga" "$OWN/ncbi" "$OWN/ref" "$OWN/rna" data/logs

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
get "$TOGA/overview.table.tsv" "$OWN/toga/overview.table.tsv" "${TOGA_MIRROR:+$TOGA_MIRROR/overview.table.tsv}"
n=0
while IFS=$'\t' read -r order dir; do
  case "$order" in order|"#"*|"") continue ;; esac
  if [ "$CHECK_ONLY" = "1" ] && [ "$n" -ge 3 ]; then n=$((n + 1)); continue; fi   # spot-check a few URLs only
  get "$TOGA/$order/$dir/loss_summ_data.tsv.gz" "$OWN/toga/$order/$dir/loss_summ_data.tsv.gz" \
      "${TOGA_MIRROR:+$TOGA_MIRROR/$order/$dir/loss_summ_data.tsv.gz}"
  case "$dir" in
    *T) get "$TOGA/$order/$dir/inact_mut_data.txt.gz" "$OWN/toga/$order/$dir/inact_mut_data.txt.gz" \
            "${TOGA_MIRROR:+$TOGA_MIRROR/$order/$dir/inact_mut_data.txt.gz}" ;;
    *)  get "$TOGA/$order/$dir/geneInactivatingMutations.tsv.gz" "$OWN/toga/$order/$dir/geneInactivatingMutations.tsv.gz" \
            "${TOGA_MIRROR:+$TOGA_MIRROR/$order/$dir/geneInactivatingMutations.tsv.gz}" ;;
  esac
  n=$((n + 1))
done < "$A/toga_assemblies.tsv"
echo "TOGA assemblies: $n"

# 2. NCBI Datasets genome packages (genome FASTA and RefSeq GFF3)
while IFS=$'\t' read -r label species common group acc name chrom toga whole; do
  [ "$label" = "label" ] && continue
  dest="$OWN/ncbi/$acc"
  if [ "$CHECK_ONLY" = "1" ]; then
    check "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/$acc/dataset_report"; continue
  fi
  if [ -s "$dest/genomic.fna" ] && [ -s "$dest/genomic.gff" ]; then continue; fi
  mkdir -p "$dest"
  tmp=$(mktemp -d "$dest/tmp.XXXXXX")
  opt=()
  [ "$whole" = "no" ] && opt=(--chromosomes "$chrom")
  echo "datasets $acc ${opt[*]:-}"
  "$DATASETS" download genome accession "$acc" --include genome,gff3 "${opt[@]}" --filename "$tmp/pkg.zip" --no-progressbar
  unzip -o -q "$tmp/pkg.zip" -d "$tmp/pkg"
  cat "$tmp"/pkg/ncbi_dataset/data/"$acc"/*.fna > "$tmp/genomic.fna"
  mv "$tmp/pkg/ncbi_dataset/data/$acc/genomic.gff" "$dest/genomic.gff"
  mv "$tmp/genomic.fna" "$dest/genomic.fna"
  rm -rf "$tmp"
done < "$A/assemblies.tsv"

# 3. human HVEM protein and coding sequence
get "https://rest.uniprot.org/uniprotkb/Q92956.fasta" "$OWN/ref/Q92956.faa"
get "https://rest.uniprot.org/uniprotkb/Q92956.json" "$OWN/ref/Q92956.json"
get "https://rest.ensembl.org/sequence/id/ENST00000355716?type=cds;content-type=text/x-fasta" "$OWN/ref/ENST00000355716_cds.fna"
get "https://rest.ensembl.org/lookup/id/ENST00000355716?expand=1;content-type=application/json" "$OWN/ref/ENST00000355716_lookup.json"

# 4. ortholog annotation of human TNFRSF14 and of its neighbor PRXL2B (control) in NCBI Gene and Ensembl Compara
O=https://api.ncbi.nlm.nih.gov/datasets/v2/gene/id
GS=https://api.ncbi.nlm.nih.gov/datasets/v2/gene/symbol
E=https://rest.ensembl.org
mkdir -p "$OWN/annot"
for g in 8764 127281; do      # NCBI Gene ids of TNFRSF14 and PRXL2B; all orthologs, mammals (40674), Cetartiodactyla (91561)
  get "$O/$g/orthologs?page_size=1000" "$OWN/annot/ncbi_orthologs_$g.json"
  for t in 40674 91561; do
    get "$O/$g/orthologs?page_size=1000&taxon_filter=$t" "$OWN/annot/ncbi_orthologs_${g}_taxon$t.json"
  done
done
for g in ENSG00000157873 ENSG00000157870; do
  get "$E/homology/id/human/$g?type=orthologues;format=condensed;content-type=application/json" "$OWN/annot/ensembl_orthologues_$g.json"
done
get "$E/info/genomes/taxonomy/Cetartiodactyla?content-type=application/json" "$OWN/annot/ensembl_cetartiodactyla_genomes.json"
# NCBI Gene records by symbol: TNFRSF14 in six cetartiodactyls (pig 9823, cattle 9913, sheep 9940, goat 9925,
# bottlenose dolphin 9739, dromedary 9838) and human (9606); BTLA and CD160 in pig and cattle
for t in 9606 9823 9913 9940 9925 9739 9838; do
  get "$GS/TNFRSF14/taxon/$t" "$OWN/annot/ncbi_gene_TNFRSF14_$t.json"
done
for g in BTLA CD160; do for t in 9823 9913; do
  get "$GS/$g/taxon/$t" "$OWN/annot/ncbi_gene_${g}_$t.json"
done; done

# 5. pig spleen RNA-seq (aligned in the compute step; here only check that the run is available)
if [ "$CHECK_ONLY" = "1" ]; then
  check "https://sra-pub-run-odp.s3.amazonaws.com/sra/SRR35488144/SRR35488144"
fi

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "fetch_data.sh: done"
