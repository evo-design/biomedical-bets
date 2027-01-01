#!/usr/bin/env bash
# Download every public input used by analysis/toga-fragmented-losses.
#
# Destination: DL = ${BB_DATA:-data}/toga-fragmented-losses. Run from the repository root. Files that already exist
# and are non-empty are kept. All inputs are open access.
#
#   bash analysis/toga-fragmented-losses/fetch_data.sh                # download what is missing (about 10 GB)
#   CHECK_ONLY=1 bash analysis/toga-fragmented-losses/fetch_data.sh   # only check that every URL answers
#
# Local copies are linked instead of downloaded when they have the expected size:
#   TOGA_CACHE           a mirror of the TOGA human_hg38_reference species folders (<clade>/<folder>/<file>)
#   TOGA_OVERVIEW_CACHE  a copy of overview.table.tsv
#   GENOME_CACHE         a directory holding NCBI genome FASTA files under their NCBI names (directly or one level down)
#   MANE_CACHE           a directory holding the MANE v1.5 files under their NCBI names
#
# Inputs
#   1. TOGA (Kirilenko et al. 2023, Science), human hg38 reference: overview.table.tsv (assembly names, accessions,
#      contig N50) and the gene-level loss summary (loss_summ_data.tsv.gz) of each of the 681 query assemblies listed
#      in toga_assemblies.tsv (folder names and byte sizes as served on December 27, 2026), and the orthology
#      table of one assembly for reference gene symbols.
#   2. MANE Select v1.5 (NCBI and EMBL-EBI): summary table and Ensembl protein sequences (human query proteins).
#   3. Eleven newer same-species genome assemblies from NCBI (2022-2026), the alignment targets of 03_newer_assemblies.
#   4. NCBI RefSeq feature tables (gene models) of three of those assemblies.
set -euo pipefail

A=analysis/toga-fragmented-losses
DATA="${BB_DATA:-data}"
DL="$DATA/toga-fragmented-losses"
CHECK_ONLY="${CHECK_ONLY:-0}"
TOGA_CACHE="${TOGA_CACHE:-}"
TOGA_OVERVIEW_CACHE="${TOGA_OVERVIEW_CACHE:-}"
GENOME_CACHE="${GENOME_CACHE:-}"
MANE_CACHE="${MANE_CACHE:-}"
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

# ---------------------------------------------------------------- 1. TOGA human hg38 reference
TOGA=https://genome.senckenberg.de/download/TOGA/human_hg38_reference
get "$TOGA/overview.table.tsv" "$DL/toga/overview.table.tsv" "$TOGA_OVERVIEW_CACHE" 137506
n=0
while IFS=$'\t' read -r dir assembly bytes; do
  [ "$dir" = "dir" ] && continue
  local_copy=""
  [ -n "$TOGA_CACHE" ] && local_copy="$TOGA_CACHE/$dir/loss_summ_data.tsv.gz"
  get "$TOGA/$dir/loss_summ_data.tsv.gz" "$DL/toga/$dir/loss_summ_data.tsv.gz" "$local_copy" "$bytes"
  n=$((n + 1))
  if [ "$CHECK_ONLY" = "1" ] && [ "$n" -ge 5 ]; then break; fi   # spot-check five of the 681 folders
done < "$A/toga_assemblies.tsv"
echo "TOGA loss tables: $n"
# reference gene symbols (the t_transcript column) for the RefSeq comparison, from one assembly's orthology table
d=Carnivora/Mustela_putorius__European_polecat__HLmusPut1
get "$TOGA/$d/orthologsClassification.tsv.gz" "$DL/toga/$d/orthologsClassification.tsv.gz" \
  "${TOGA_CACHE:+$TOGA_CACHE/$d/orthologsClassification.tsv.gz}" 609882

# ---------------------------------------------------------------- 2. MANE Select v1.5
MANE=https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5
get "$MANE/MANE.GRCh38.v1.5.summary.txt.gz" "$DL/mane/MANE.GRCh38.v1.5.summary.txt.gz" \
  "$(cache_file "$MANE_CACHE" MANE.GRCh38.v1.5.summary.txt.gz)" 1115288
get "$MANE/MANE.GRCh38.v1.5.ensembl_protein.faa.gz" "$DL/mane/MANE.GRCh38.v1.5.ensembl_protein.faa.gz" \
  "$(cache_file "$MANE_CACHE" MANE.GRCh38.v1.5.ensembl_protein.faa.gz)" 7966056

# ---------------------------------------------------------------- 3. newer assemblies (NCBI genomes FTP)
NCBI=https://ftp.ncbi.nlm.nih.gov/genomes/all
ncbi_dir() {  # GCF_053883595.1_H.glaber_assembly_v1.0 -> GCF/053/883/595/GCF_053883595.1_H.glaber_assembly_v1.0
  local b="$1" p="${1:0:3}" d="${1:4:9}"
  echo "$p/${d:0:3}/${d:3:3}/${d:6:3}/$b"
}
while IFS=$'\t' read -r target base bytes _old _label; do
  [ "$target" = "target" ] && continue
  f="${base}_genomic.fna.gz"
  get "$NCBI/$(ncbi_dir "$base")/$f" "$DL/genomes/$f" "$(cache_file "$GENOME_CACHE" "$f")" "$bytes"
done < "$A/newer_assemblies.tsv"

# ---------------------------------------------------------------- 4. RefSeq feature tables
for base in GCF_048773025.1_ASM4877302v1:4000401 GCF_047511655.1_mCasCan1.hap1v2:4254788 \
            GCF_024166365.1_mEleMax1_primary_haplotype:3433568; do
  b="${base%%:*}"; bytes="${base##*:}"
  get "$NCBI/$(ncbi_dir "$b")/${b}_feature_table.txt.gz" "$DL/refseq/${b}_feature_table.txt.gz" "" "$bytes"
done

if [ "$CHECK_ONLY" = "1" ]; then
  [ "$FAILED" -eq 0 ] || { echo "$FAILED URL(s) failed" >&2; exit 1; }
  echo "all URLs answered"
fi
