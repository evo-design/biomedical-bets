#!/usr/bin/env bash
# Download every public input used by analysis/polecat-false-losses.
#
# Destination: DL = ${BB_DATA:-data}/polecat-false-losses. Run from the repository root. Files that already exist
# and are non-empty are kept. All inputs are open access.
#
#   bash analysis/polecat-false-losses/fetch_data.sh                # download what is missing (about 1.9 GB)
#   CHECK_ONLY=1 bash analysis/polecat-false-losses/fetch_data.sh   # only check that every URL answers
#
# Local copies are linked instead of downloaded when they have the expected size:
#   TOGA_CACHE           a mirror of the TOGA human_hg38_reference species folders (<clade>/<folder>/<file>)
#   TOGA_OVERVIEW_CACHE  a copy of overview.table.tsv
#   GENOME_CACHE         a directory holding NCBI genome FASTA files under their NCBI names (directly or one level down)
#   MANE_CACHE           a directory holding the MANE v1.5 files under their NCBI names
#   GISMO_CACHE          a copy of the GISMO v1.0.0 Zenodo archive (cliao5/GISMO-GISMO.zip)
#
# Inputs
#   1. TOGA (Kirilenko et al. 2023, Science), human hg38 reference: overview.table.tsv and the gene-level loss summary
#      (loss_summ_data.tsv.gz) of each of the 681 query assemblies in toga_assemblies.tsv (byte sizes as served on
#      December 27, 2026); the inactivating-mutation tables of the European polecat (HLmusPut1), domestic ferret
#      (HLmusFur2), and ermine (HLmusErm1) assemblies; the polecat orthology table (reference gene symbols).
#   2. MANE Select v1.5 (NCBI and EMBL-EBI): summary table and Ensembl protein sequences.
#   3. The domestic ferret long-read assembly GCF_011764305.1 (NCBI; FASTA and RefSeq feature table).
#   4. GISMO v1.0.0 (Liao et al. 2026, Nature Genetics; Zenodo 10.5281/zenodo.20547723): the assembly table of its input.
set -euo pipefail

A=analysis/polecat-false-losses
DATA="${BB_DATA:-data}"
DL="$DATA/polecat-false-losses"
CHECK_ONLY="${CHECK_ONLY:-0}"
TOGA_CACHE="${TOGA_CACHE:-}"
TOGA_OVERVIEW_CACHE="${TOGA_OVERVIEW_CACHE:-}"
GENOME_CACHE="${GENOME_CACHE:-}"
MANE_CACHE="${MANE_CACHE:-}"
GISMO_CACHE="${GISMO_CACHE:-}"
FAILED=0
mkdir -p "$DL"

get() {  # get URL DEST [LOCAL_COPY [EXPECTED_BYTES]]
  local url="$1" dest="$2" local_copy="${3:-}" bytes="${4:-}"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; FAILED=$((FAILED + 1)) ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then return 0; fi
  mkdir -p "$(dirname "$dest")"
  if [ -n "$local_copy" ] && [ -s "$local_copy" ]; then
    if [ -z "$bytes" ] || [ "$(stat -L -c %s "$local_copy")" = "$bytes" ]; then
      ln -s "$(readlink -f "$local_copy")" "$dest"
      return 0
    fi
    echo "local copy $local_copy has an unexpected size; downloading instead" >&2
  fi
  echo "get  $url -> $dest"
  curl -fsSL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  if [ -n "$bytes" ] && [ "$(stat -c %s "$dest.part")" != "$bytes" ]; then
    echo "size mismatch for $url (the file may have been updated since December 27, 2026)" >&2; exit 1
  fi
  mv "$dest.part" "$dest"
}
cache_file() {  # cache_file DIR NAME -> path of NAME directly in DIR or one level down, if any
  local dir="$1" name="$2" f
  [ -n "$dir" ] || return 0
  for f in "$dir/$name" "$dir"/*/"$name"; do
    if [ -s "$f" ]; then echo "$f"; return 0; fi
  done
}

ncbi_dir() {  # GCF_053883595.1_H.glaber_assembly_v1.0 -> GCF/053/883/595/GCF_053883595.1_H.glaber_assembly_v1.0
  local b="$1" p="${1:0:3}" d="${1:4:9}"
  echo "$p/${d:0:3}/${d:3:3}/${d:6:3}/$b"
}

# ---------------------------------------------------------------- 1. TOGA human hg38 reference
TOGA=https://genome.senckenberg.de/download/TOGA/human_hg38_reference
get "$TOGA/overview.table.tsv" "$DL/toga/overview.table.tsv" "$TOGA_OVERVIEW_CACHE" 137506
n=0
while IFS=$'\t' read -r dir assembly bytes; do
  [ "$dir" = "dir" ] && continue
  get "$TOGA/$dir/loss_summ_data.tsv.gz" "$DL/toga/$dir/loss_summ_data.tsv.gz" \
    "${TOGA_CACHE:+$TOGA_CACHE/$dir/loss_summ_data.tsv.gz}" "$bytes"
  n=$((n + 1))
  if [ "$CHECK_ONLY" = "1" ] && [ "$n" -ge 5 ]; then break; fi   # spot-check five of the 681 folders
done < "$A/toga_assemblies.tsv"
echo "TOGA loss tables: $n"
for spec in Carnivora/Mustela_putorius__European_polecat__HLmusPut1:geneInactivatingMutations.tsv.gz:7504048 \
            Carnivora/Mustela_putorius_furo__domestic_ferret__HLmusFur2:geneInactivatingMutations.tsv.gz:6800091 \
            Carnivora/Mustela_erminea__ermine__HLmusErm1:geneInactivatingMutations.tsv.gz:7824260 \
            Carnivora/Mustela_putorius__European_polecat__HLmusPut1:orthologsClassification.tsv.gz:609882; do
  IFS=: read -r d f bytes <<< "$spec"
  get "$TOGA/$d/$f" "$DL/toga/$d/$f" "${TOGA_CACHE:+$TOGA_CACHE/$d/$f}" "$bytes"
done

# ---------------------------------------------------------------- 2. MANE Select v1.5
MANE=https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5
get "$MANE/MANE.GRCh38.v1.5.summary.txt.gz" "$DL/mane/MANE.GRCh38.v1.5.summary.txt.gz" \
  "$(cache_file "$MANE_CACHE" MANE.GRCh38.v1.5.summary.txt.gz)" 1115288
get "$MANE/MANE.GRCh38.v1.5.ensembl_protein.faa.gz" "$DL/mane/MANE.GRCh38.v1.5.ensembl_protein.faa.gz" \
  "$(cache_file "$MANE_CACHE" MANE.GRCh38.v1.5.ensembl_protein.faa.gz)" 7966056

# ---------------------------------------------------------------- 3. domestic ferret assembly (NCBI)
NCBI=https://ftp.ncbi.nlm.nih.gov/genomes/all
b=GCF_011764305.1_ASM1176430v1.1
get "$NCBI/$(ncbi_dir "$b")/${b}_genomic.fna.gz" "$DL/genomes/${b}_genomic.fna.gz" \
  "$(cache_file "$GENOME_CACHE" "${b}_genomic.fna.gz")" 803628114
get "$NCBI/$(ncbi_dir "$b")/${b}_feature_table.txt.gz" "$DL/refseq/${b}_feature_table.txt.gz" "" 3725810

# ---------------------------------------------------------------- 4. GISMO input table (Zenodo archive)
get "https://zenodo.org/api/records/20547723/files/cliao5/GISMO-GISMO.zip/content" "$DL/gismo/GISMO-GISMO.zip" \
  "$GISMO_CACHE" 38773178
if [ "$CHECK_ONLY" != "1" ] && [ ! -s "$DL/gismo/genestat_26-07-2023.txt" ]; then
  unzip -p "$DL/gismo/GISMO-GISMO.zip" "cliao5-GISMO-b109d22/GenerateScore/inputs/genestat_26-07-2023.txt" \
    > "$DL/gismo/genestat_26-07-2023.txt"
fi

if [ "$CHECK_ONLY" = "1" ]; then
  [ "$FAILED" -eq 0 ] || { echo "$FAILED URL(s) failed" >&2; exit 1; }
  echo "all URLs answered"
fi
