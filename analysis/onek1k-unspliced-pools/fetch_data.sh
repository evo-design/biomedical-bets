#!/usr/bin/env bash
# Inputs for analysis/onek1k-unspliced-pools. Run from the repository root; existing files are kept.
#
#   bash analysis/onek1k-unspliced-pools/fetch_data.sh
#
# 1. Velocyto spliced and unspliced counts, DATA/onek1k-unspliced-pools/raw/scbasecount_velocyto_2025-02-25/ (72
#    files, 17.3 GB). OneK1K blood (Yazar et al. 2022): reads of GEO GSE196830 (SRA BioProject PRJNA807049, 75
#    experiments, one per 10x pool) counted with STARsolo in Velocyto mode by the scRecounter pipeline of the Arc
#    Institute scBaseCount repository, release 2025-02-25, one public h5ad per experiment
#    (gs://arc-institute-virtual-cell-atlas/scbasecount/2025-02-25/h5ad/Velocyto/Homo_sapiens/<SRX>.h5ad). The release
#    has 72 of the 75 experiments (none for pools 10, 47, and 52). scbasecount_velocyto_files.tsv lists each file
#    with its pool, byte size, and MD5 (from the bucket listing of December 28, 2026); downloads are checked against
#    the MD5.
# 2. CZ CELLxGENE Discover, OneK1K collection dde06e0f-ab3b-46be-96a2-a8082383c4a1, dataset
#    3faad104-2ab8-4434-816d-474d8d2641db, version 078a26dc-0585-4b94-9252-ee2f2dda5742 (published July 8, 2025;
#    4,436,020,930 bytes), DATA/onek1k-unspliced-pools/raw/cellxgene/. Only the cell table (barcode, pool, donor, age,
#    sex, cell type, published counts per cell) is used; later versions exist.
# 3. ENA read-run report of PRJNA807049 (experiment accession and sample title "PMBCs for N individuals in pool P"),
#    DATA/onek1k-unspliced-pools/raw/ena_PRJNA807049_read_run.tsv.
# 4. GENCODE v44 comprehensive gene annotation (PUBLIC/raw/gencode_v44_annotation.gtf.gz), for intron lengths.
set -euo pipefail
DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
RAW="$DATA/onek1k-unspliced-pools/raw"
mkdir -p "$RAW" "$PUB/raw"

V="$RAW/scbasecount_velocyto_2025-02-25"
U=https://storage.googleapis.com/arc-institute-virtual-cell-atlas/scbasecount/2025-02-25/h5ad/Velocyto/Homo_sapiens
mkdir -p "$V"
tail -n +2 analysis/onek1k-unspliced-pools/scbasecount_velocyto_files.tsv | while IFS=$'\t' read -r srx pool bytes md5; do
  out="$V/$srx.h5ad"
  if [ -s "$out" ] && [ "$(stat -c %s "$out")" = "$bytes" ]; then continue; fi
  echo "get  $U/$srx.h5ad"
  curl -fsSL --retry 5 --retry-delay 10 -o "$out.part" "$U/$srx.h5ad"
  got=$(md5sum "$out.part" | cut -d' ' -f1)
  if [ "$got" != "$md5" ]; then echo "fetch_data.sh: MD5 mismatch for $srx ($got, expected $md5)" >&2; exit 1; fi
  mv "$out.part" "$out"
done
echo "have $V ($(ls "$V" | grep -c '\.h5ad$') files)"

CXG_VER=078a26dc-0585-4b94-9252-ee2f2dda5742
CXG="$RAW/cellxgene/$CXG_VER.h5ad"
mkdir -p "$RAW/cellxgene"
if [ -s "$CXG" ] && [ "$(stat -c %s "$CXG")" = 4436020930 ]; then
  echo "have $CXG"
else
  curl -fL --retry 5 --retry-delay 10 -C - -o "$CXG" "https://datasets.cellxgene.cziscience.com/$CXG_VER.h5ad"
  if [ "$(stat -c %s "$CXG")" != 4436020930 ]; then echo "fetch_data.sh: unexpected size of $CXG" >&2; exit 1; fi
fi

ENA="$RAW/ena_PRJNA807049_read_run.tsv"
if [ -s "$ENA" ]; then
  echo "have $ENA"
else
  curl -fsSL --retry 3 -o "$ENA.part" \
    "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA807049&result=read_run&fields=run_accession,experiment_accession,sample_alias,sample_title&format=tsv"
  mv "$ENA.part" "$ENA"
fi

GTF="$PUB/raw/gencode_v44_annotation.gtf.gz"
if [ -s "$GTF" ]; then
  echo "have $GTF"
else
  curl -fsSL --retry 3 -o "$GTF.part" \
    "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz"
  mv "$GTF.part" "$GTF"
fi
echo "fetch_data.sh: done"
