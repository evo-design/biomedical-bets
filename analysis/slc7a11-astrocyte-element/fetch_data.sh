#!/usr/bin/env bash
# Public inputs for analysis/slc7a11-astrocyte-element. Run from the repository root:
#     bash analysis/slc7a11-astrocyte-element/fetch_data.sh
# Destinations follow shared/paths.py (BB_DATA defaults to ./data, BB_PUBLIC to $BB_DATA/public). Existing files are
# kept, so a second run downloads nothing.
#
# The main input is a large atlas of public single-cell chromatin accessibility (scATAC-seq) data, located by
# shared/paths.py ATLAS (environment variable BB_ATLAS; files under atlas/v2/: matrix.npy, observations.tsv,
# regions.tsv.gz). It cannot be downloaded by this script. Its windows are the ENCODE SCREEN candidate cis-regulatory
# elements (https://screen.encodeproject.org/) plus windows from TCGA tumour ATAC-seq peaks, and its cell populations
# come from public studies; results/atlas_sources.tsv (written by 02_atlas_sources.py) lists every study whose
# populations are used here, with accession links. The two studies the page names are GEO GSE244618 (adult brain,
# Li et al. 2023) and GSE296875 (liver multiome, Alkhawaja et al. 2026).
set -euo pipefail

DATA="${BB_DATA:-data}"
PUBLIC="${BB_PUBLIC:-$DATA/public}"
mkdir -p "$PUBLIC/raw" "$DATA/slc7a11-astrocyte-element"

fetch() {  # url destination
  if [ -s "$2" ]; then echo "exists: $2"; else echo "fetch: $1"; curl -fsSL --retry 5 --retry-all-errors -C - -o "$2.part" "$1" && mv "$2.part" "$2"; fi
}

# GENCODE release 44 (GRCh38) comprehensive annotation: canonical transcript starts (promoter windows), protein-coding
# genes near scan candidates, and the gene track of Figure 1A.
fetch https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz \
      "$PUBLIC/raw/gencode_v44_annotation.gtf.gz"

ATLAS="${BB_ATLAS:-$DATA/atlas}"
for f in matrix.npy observations.tsv regions.tsv.gz; do
  if [ ! -s "$ATLAS/atlas/v2/$f" ]; then echo "missing atlas file: $ATLAS/atlas/v2/$f (set BB_ATLAS)" >&2; exit 1; fi
done
echo "atlas found: $ATLAS/atlas/v2"
