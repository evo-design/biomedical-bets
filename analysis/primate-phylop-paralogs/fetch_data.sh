#!/usr/bin/env bash
# Download the public inputs of the primate-phylop-paralogs analysis. Run from the repository root:
#   bash analysis/primate-phylop-paralogs/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/primate-phylop-paralogs/fetch_data.sh    # only check that every URL answers
# Files land under ${BB_DATA:-data}/primate-phylop-paralogs/ (about 45 GB, mostly five genome-wide phyloP bigWigs).
# Existing files, or links to cached copies of the same public files (BB_MIRROR_* below), are kept, so a second run
# downloads nothing. Large files are fetched in parallel HTTP ranges and their size is checked against the server's.
# The multiple alignments themselves (hundreds of GB) are not downloaded: 07_alignment_rows.py reads the alignment
# blocks around each sampled exon by HTTP range requests, using the published taffy indexes (.tai) fetched here.
set -euo pipefail
DATA="${BB_DATA:-data}"
OWN="$DATA/primate-phylop-paralogs"
PUBLIC="${BB_PUBLIC:-$DATA/public}"
CHECK_ONLY="${CHECK_ONLY:-0}"
UA="Mozilla/5.0 (compatible; generic-research-client/1.0)"
mkdir -p "$OWN"/{bw,ref,maf_index}

# Optional local directories holding copies of the same public files (set BB_MIRROR_ZOO, BB_MIRROR_GENCODE, BB_MIRROR_TC;
# used only if the file is present there; the URL is always the source of record).
MIRROR_ZOO="${BB_MIRROR_ZOO:-}"
MIRROR_GENCODE="${BB_MIRROR_GENCODE:-}"
MIRROR_TC="${BB_MIRROR_TC:-}"

check() {
  code=$(curl -sL -A "$UA" --retry 3 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; exit 1 ;; esac
}

get() {  # get <url> <destination> [mirror file]
  if [ "$CHECK_ONLY" = "1" ]; then check "$1"; return; fi
  if [ -s "$2" ]; then echo "have $2"; return; fi
  if [ -n "${3:-}" ] && [ -s "$3" ]; then ln -s "$3" "$2"; echo "link $2 -> $3"; return; fi
  echo "fetch $1"
  curl -fsSL -A "$UA" --retry 5 --retry-delay 10 -o "$2.part" "$1"
  mv "$2.part" "$2"
}

getbig() {  # getbig <url> <destination> [mirror file]: parallel, resumable range download with a size check
  if [ "$CHECK_ONLY" = "1" ]; then check "$1"; return; fi
  if [ -s "$2" ]; then echo "have $2"; return; fi
  if [ -n "${3:-}" ] && [ -s "$3" ]; then ln -s "$3" "$2"; echo "link $2 -> $3"; return; fi
  local url=$1 out=$2 n=8
  local size; size=$(curl -sSIL -A "$UA" --max-time 60 "$url" | grep -i '^content-length' | tail -1 | tr -dc '0-9')
  [ -n "$size" ] || { echo "no content-length for $url" >&2; exit 1; }
  echo "fetch $url ($size bytes)"
  local ch=$(( (size + n - 1) / n )) pids=()
  for i in $(seq 0 $((n - 1))); do
    local s=$((i * ch)) e=$(( (i + 1) * ch - 1 )); [ $e -ge $size ] && e=$((size - 1))
    ( for t in 1 2 3 4 5 6 7 8; do
        have=0; [ -f "$out.part$i" ] && have=$(stat -c %s "$out.part$i")
        [ $have -ge $((e - s + 1)) ] && break
        # --fail: an HTTP error writes nothing, so an error page is never appended to the part
        curl -fsS -A "$UA" -r $((s + have))-$e "$url" >> "$out.part$i" || { echo "retry part $i ($t)"; sleep $((20 * t)); }
      done ) &
    pids+=($!)
  done
  for p in "${pids[@]}"; do wait "$p"; done
  for i in $(seq 0 $((n - 1))); do
    local s=$((i * ch)) e=$(( (i + 1) * ch - 1 )); [ $e -ge $size ] && e=$((size - 1))
    [ "$(stat -c %s "$out.part$i")" -eq $((e - s + 1)) ] || { echo "part $i of $out has the wrong size" >&2; exit 1; }
  done
  cat $(for i in $(seq 0 $((n - 1))); do echo "$out.part$i"; done) > "$out.tmp"
  rm -f "$out".part*
  [ "$(stat -c %s "$out.tmp")" -eq "$size" ] || { echo "size mismatch for $out" >&2; exit 1; }
  mv "$out.tmp" "$out"
  FRESH="$FRESH$out "
}
FRESH=" "

ucsc_md5() {  # ucsc_md5 <md5sum.txt> <file>: compare a file downloaded in this run with UCSC's published md5 sum
  if [ "$CHECK_ONLY" = "1" ]; then return; fi
  case "$FRESH" in *" $2 "*) ;; *) return ;; esac     # existing files and mirror links are not re-read (9 GB each)
  local want got
  want=$(awk -v f="$(basename "$2")" '$2 == f {print $1}' "$1")
  [ -n "$want" ] || { echo "no md5 sum for $(basename "$2") in $1" >&2; exit 1; }
  got=$(md5sum "$2" | cut -d' ' -f1)
  [ "$got" = "$want" ] || { echo "md5 mismatch for $2 ($got, expected $want)" >&2; exit 1; }
  echo "md5 ok $2"
}

# --- phyloP bigWigs ---
# UCSC hg38 447-way (Cactus) tracks, as served since 2023: mammal-wide phyloP, the primate phyloP subtrack
# ("447 phyloP primates", 2023-08-30) and the primate likelihood-ratio subtrack ("447 phyloP primates LRT", 2023-10-04).
UCSC=https://hgdownload.soe.ucsc.edu/goldenPath/hg38
getbig $UCSC/phyloP447way/hg38.phyloP447wayPrimates.bw "$OWN/bw/hg38.phyloP447wayPrimates.bw" "$MIRROR_ZOO/hg38.phyloP447wayPrimates.bw"
getbig $UCSC/phyloP447way/hg38.phyloP447way.bw         "$OWN/bw/hg38.phyloP447way.bw"         "$MIRROR_ZOO/hg38.phyloP447way.bw"
getbig $UCSC/phyloP447way/hg38.phyloP447wayLRT.bw      "$OWN/bw/hg38.phyloP447wayLRT.bw"
get    $UCSC/phyloP447way/md5sum.txt                   "$OWN/bw/phyloP447way_md5sum.txt"
for f in hg38.phyloP447wayPrimates.bw hg38.phyloP447way.bw hg38.phyloP447wayLRT.bw; do
  ucsc_md5 "$OWN/bw/phyloP447way_md5sum.txt" "$OWN/bw/$f"
done
# UCSC hg38 multiz 30-way phyloP (27 primates and 3 other mammals; an independent aligner and species set).
getbig $UCSC/phyloP30way/hg38.phyloP30way.bw           "$OWN/bw/hg38.phyloP30way.bw"
get    $UCSC/phyloP30way/md5sum.txt                    "$OWN/bw/phyloP30way_md5sum.txt"
ucsc_md5 "$OWN/bw/phyloP30way_md5sum.txt" "$OWN/bw/hg38.phyloP30way.bw"
# The alignment authors' primate phyloP recomputed from the corrected 2025 single-copy alignment (posted 2026-11-25),
# with its model file (the primate tree used to list primate genomes).
CGL=https://cgl.gi.ucsc.edu/data/cactus
CGL_BW_FRESH=0
[ -s "$OWN/bw/447-mammalian-2022v1.fix2.single.phyloP.rPrimatesAnc000.bw" ] || CGL_BW_FRESH=1
getbig $CGL/447-mammalian-2022v1.fix2.single.phyloP.rPrimatesAnc000.bw "$OWN/bw/447-mammalian-2022v1.fix2.single.phyloP.rPrimatesAnc000.bw"
get    $CGL/447-mammalian-2022v1.fix2.single.phyloP.rPrimatesAnc000.mod "$OWN/ref/447-mammalian-2022v1.fix2.single.phyloP.rPrimatesAnc000.mod"
get    $CGL/447-mammalian-2022v1.README.md "$OWN/ref/447-mammalian-2022v1.README.md"

# --- taffy indexes of three 447-way alignments (2023 single-copy export; corrected 2025 single-copy export; corrected
# 2025 export with duplications), for random access to alignment blocks by HTTP range ---
for m in 447-mammalian-2022v1-single-copy.maf.gz 447-mammalian-2022v1.fix2.single.maf.gz 447-mammalian-2022v1.fix2.maf.gz; do
  get $CGL/$m.tai "$OWN/maf_index/$m.tai"
done

# --- the CGL files have no published checksums: compare them with the md5 sums recorded in cgl_checksums.md5 (the
# 9 GB bigWig only right after it is downloaded), and check that the remote alignment exports, which 07_alignment_rows.py
# reads by HTTP range, still have the size and date of the versions used here ---
if [ "$CHECK_ONLY" != "1" ]; then
  A_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
  if [ "${CGL_BW_FRESH:-0}" = "1" ]; then
    ( cd "$OWN" && md5sum -c --quiet "$A_DIR/cgl_checksums.md5" )
  else
    ( cd "$OWN" && grep -v '\.bw$' "$A_DIR/cgl_checksums.md5" | md5sum -c --quiet - )
  fi
  for spec in "447-mammalian-2022v1-single-copy.maf.gz 882949584679 Wed, 04 Oct 2023 22:02:16 GMT" \
              "447-mammalian-2022v1.fix2.single.maf.gz 836070483795 Wed, 05 Nov 2025 12:04:46 GMT" \
              "447-mammalian-2022v1.fix2.maf.gz 1191296927478 Wed, 05 Nov 2025 13:14:57 GMT"; do
    read -r m size date <<< "$spec"
    head=$(curl -sSIL -A "$UA" --retry 3 --max-time 60 "$CGL/$m")
    got_size=$(echo "$head" | grep -i '^content-length' | tail -1 | tr -dc '0-9')
    got_date=$(echo "$head" | grep -i '^last-modified' | tail -1 | cut -d' ' -f2- | tr -d '\r')
    if [ "$got_size" != "$size" ] || [ "$got_date" != "$date" ]; then
      echo "ERROR: $CGL/$m changed (size $got_size, last modified $got_date; expected $size, $date)" >&2
      exit 1
    fi
    echo "same $m ($size bytes, $date)"
  done
fi

# --- annotation, genome, expression, and variants ---
get https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_46/gencode.v46.primary_assembly.annotation.gtf.gz \
    "$OWN/ref/gencode.v46.primary_assembly.annotation.gtf.gz" "$MIRROR_GENCODE/gencode.v46.primary_assembly.annotation.gtf.gz"
mkdir -p "$PUBLIC/hg38"
if [ "$CHECK_ONLY" = "1" ]; then check https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz
elif [ ! -s "$PUBLIC/hg38/hg38.fa" ]; then
  curl -fsSL --retry 5 https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz | gunzip -c > "$PUBLIC/hg38/hg38.fa.part"
  mv "$PUBLIC/hg38/hg38.fa.part" "$PUBLIC/hg38/hg38.fa"
else echo "have $PUBLIC/hg38/hg38.fa"; fi
# Human Protein Atlas v26, GTEx tissue RNA (nTPM), for expression matching.
get https://v26.proteinatlas.org/download/tsv/rna_tissue_gtex.tsv.zip "$OWN/ref/hpa_v26_rna_tissue_gtex.tsv.zip" \
    "$MIRROR_TC/hpa_v26/rna_tissue_gtex.tsv.zip"
# ClinVar GRCh38 VCF, release of 2026-12-15.
CV=https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/archive_2.0/2026
get $CV/clinvar_20261215.vcf.gz     "$OWN/ref/clinvar_20261215.vcf.gz"     "$MIRROR_TC/clinvar_20261215/clinvar_GRCh38.vcf.gz"
get $CV/clinvar_20261215.vcf.gz.tbi "$OWN/ref/clinvar_20261215.vcf.gz.tbi" "$MIRROR_TC/clinvar_20261215/clinvar_GRCh38.vcf.gz.tbi"
echo "fetch_data.sh: done"
