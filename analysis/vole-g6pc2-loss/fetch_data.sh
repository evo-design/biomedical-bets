#!/usr/bin/env bash
# Download every public input of analysis/vole-g6pc2-loss. Run from the repository root:
#   bash analysis/vole-g6pc2-loss/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/vole-g6pc2-loss/fetch_data.sh   # only check that the URLs answer
# Files land under ${BB_DATA:-data}/vole-g6pc2-loss/. Existing files (or links placed there earlier) are kept, so a
# second run downloads nothing. All inputs are open access.
#
# Inputs
#   1. TOGA gene-loss tables, human (hg38) reference (Kirilenko et al. 2023, Science), from
#      https://genome.senckenberg.de/download/TOGA/human_hg38_reference/ : overview.table.tsv; loss_summ_data.tsv.gz
#      (gene, transcript, and projection status calls) for each of the 681 assemblies in toga_assemblies.tsv; and
#      geneInactivatingMutations.tsv.gz for the voles, tenrecs, marmosets and tamarins, rats, and mice listed in
#      MUT_GENERA below (the server has no mutation table for one marmoset assembly, HLcalJacT, which is skipped).
#      Set TOGA_MIRROR to a local copy of the server's species tables (<order>/<assembly>/...) to
#      link files instead of downloading them (about 1.2 GB).
#   2. gnomAD v4.1 gene constraint table (95 MB) and the DepMap 24Q4 list of common essential genes (figshare
#      27993248, file 51064916), used to pick background genes for the assembly-noise check. Set GNOMAD_MIRROR and
#      DEPMAP_MIRROR to local directories holding these files to link them.
#   3. Open Targets Platform 26.12 gene-burden evidence (parquet). Set OT_MIRROR to a local copy of the release's
#      output/ directory to link it.
#   4. Thirteen genome assemblies (genomes.tsv) from the NCBI Datasets API (about 30 GB uncompressed), written as the
#      FASTA in the package (gzipped where mirror_file ends in .gz). Set GENOME_MIRROR to a directory holding the same
#      complete NCBI FASTA files under the names in the mirror_file column to link them instead. Copies that split
#      sequences at runs of N or drop sequence are not equivalent and change the miniprot results.
#   5. Six query proteins (queries.tsv) from UniProt and NCBI, by 00_fetch_inputs.py.
set -euo pipefail
A=analysis/vole-g6pc2-loss
DATA="${BB_DATA:-data}"
OWN="$DATA/vole-g6pc2-loss"
PY="${BB_PYTHON:-python3}"
CHECK_ONLY="${CHECK_ONLY:-0}"
TOGA=https://genome.senckenberg.de/download/TOGA/human_hg38_reference
GNOMAD=https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/constraint/gnomad.v4.1.constraint_metrics.tsv
DEPMAP=https://ndownloader.figshare.com/files/51064916
OT=https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output
DATASETS=https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession
TOGA_MIRROR="${TOGA_MIRROR:-}"
GNOMAD_MIRROR="${GNOMAD_MIRROR:-}"
DEPMAP_MIRROR="${DEPMAP_MIRROR:-}"
OT_MIRROR="${OT_MIRROR:-}"
GENOME_MIRROR="${GENOME_MIRROR:-}"
MUT_GENERA="Arvicola|Ellobius|Microtus|Myodes|Ondatra|Echinops|Tenrec|Leontopithecus|Saguinus|Callithrix|Callimico|Rattus|Mus"
FAILED=0
mkdir -p "$OWN/toga" "$OWN/genomes" data/logs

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
# toga_assemblies.tsv is the server's directory listing of every taxonomic order folder (all top-level folders except
# Matrix, MultipleCodonAlignments, and hg38_chains), taken in December 2026. To rebuild it:
#   for o in Afrotheria Carnivora Chiroptera Dermoptera Eulipotyphla Lagomorpha Metatheria Perissodactyla Pholidota \
#            Primates Prototheria Rodentia Ruminantia Scandentia Suina Tylopoda Whippomorpha Xenarthra; do
#     curl -s "$TOGA/$o/" | grep -o 'href="[^"/?]*/"' | sed 's/^href="//; s/\/"$//' | grep -v '^\.\.' | sed "s/^/$o\t/"
#   done
get "$TOGA/overview.table.tsv" "$OWN/toga/overview.table.tsv" "${TOGA_MIRROR:+$TOGA_MIRROR/../overview.table.tsv}"
n=0
while IFS=$'\t' read -r order dir; do
  case "$order" in order|"#"*|"") continue ;; esac
  if [ "$CHECK_ONLY" = "1" ] && [ "$n" -ge 3 ]; then n=$((n + 1)); continue; fi   # spot-check a few URLs only
  get "$TOGA/$order/$dir/loss_summ_data.tsv.gz" "$OWN/toga/$order/$dir/loss_summ_data.tsv.gz" \
      "${TOGA_MIRROR:+$TOGA_MIRROR/$order/$dir/loss_summ_data.tsv.gz}"
  if [[ "${dir%%_*}" =~ ^($MUT_GENERA)$ ]] && [[ "$dir" != *__HLcalJacT ]]; then
    get "$TOGA/$order/$dir/geneInactivatingMutations.tsv.gz" "$OWN/toga/$order/$dir/geneInactivatingMutations.tsv.gz" \
        "${TOGA_MIRROR:+$TOGA_MIRROR/$order/$dir/geneInactivatingMutations.tsv.gz}"
  fi
  n=$((n + 1))
done < "$A/toga_assemblies.tsv"
echo "TOGA assemblies: $n"

# 2. background-gene inputs
get "$GNOMAD" "$OWN/gnomad.v4.1.constraint_metrics.tsv" \
    "${GNOMAD_MIRROR:+$GNOMAD_MIRROR/gnomad.v4.1.constraint_metrics.tsv}"
get "$DEPMAP" "$OWN/CRISPRInferredCommonEssentials.csv" \
    "${DEPMAP_MIRROR:+$DEPMAP_MIRROR/CRISPRInferredCommonEssentials.csv}"

# 3. Open Targets 26.12 gene burden
get "$OT/evidence_gene_burden/00000000.parquet" "$OWN/evidence_gene_burden.parquet" \
    "${OT_MIRROR:+$OT_MIRROR/evidence_gene_burden/00000000.parquet}"

# 4. genome assemblies
while IFS=$'\t' read -r label species common acc group mfile; do
  case "$label" in label|"#"*|"") continue ;; esac
  url="$DATASETS/$acc/download?include_annotation_type=GENOME_FASTA"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; continue; fi
  dest="$OWN/genomes/$mfile"
  [ -s "$dest" ] && continue
  if [ -n "$GENOME_MIRROR" ] && [ -s "$GENOME_MIRROR/$mfile" ]; then ln -s "$GENOME_MIRROR/$mfile" "$dest"; continue; fi
  echo "get  $url -> $dest"
  curl -fsSL --retry 10 --retry-delay 20 --retry-connrefused -o "$dest.zip.part" "$url"
  case "$mfile" in
    *.gz) unzip -p "$dest.zip.part" "ncbi_dataset/data/$acc/*.fna" | gzip > "$dest.part" ;;
    *) unzip -p "$dest.zip.part" "ncbi_dataset/data/$acc/*.fna" > "$dest.part" ;;
  esac
  rm "$dest.zip.part"
  mv "$dest.part" "$dest"
done < "$A/genomes.tsv"

# 5. query proteins
if [ "$CHECK_ONLY" = "1" ]; then
  check "https://rest.uniprot.org/uniprotkb/Q9NQR9.fasta"
  check "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/einfo.fcgi"
else
  $PY $A/00_fetch_inputs.py
fi

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "fetch_data.sh: done"
