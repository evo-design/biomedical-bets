#!/usr/bin/env bash
# Download the small public inputs of analysis/lupus-neutrophil-series (about 60 MB plus the hg38 genome if missing).
# Sequencing reads are fetched later, inside SLURM jobs (02_reads.sbatch), because they are large.
#
# Destinations follow shared/paths.py:
#   PUBLIC = ${BB_PUBLIC:-${BB_DATA:-data}/public}            hg38 genome (shared)
#   DL     = ${BB_DATA:-data}/lupus-neutrophil-series/dl      inputs specific to this bet
# Run from the repository root. Files that already exist and are non-empty are kept, so a second run downloads
# nothing and the GEO records keep the state they had on the first download (24-25 December 2026, see
# DL/ACCESS_DATE). All inputs are open access.
set -euo pipefail
DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/lupus-neutrophil-series/dl"
mkdir -p "$DL"/{geo,live,ena,sra,reactome,mane} "$PUB/hg38"

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --retry 5 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
  sleep 1   # be gentle with NCBI
}
[ -s "$DL/ACCESS_DATE" ] || date -u +"%Y-%m-%dT%H:%MZ" > "$DL/ACCESS_DATE"

# ---------------------------------------------------------------- GEO series matrices and deposited count tables
G=https://ftp.ncbi.nlm.nih.gov/geo/series
get "$G/GSE293nnn/GSE293224/matrix/GSE293224_series_matrix.txt.gz" "$DL/geo/GSE293224_series_matrix.txt.gz"
get "$G/GSE261nnn/GSE261866/matrix/GSE261866_series_matrix.txt.gz" "$DL/geo/GSE261866_series_matrix.txt.gz"
get "$G/GSE326nnn/GSE326777/matrix/GSE326777_series_matrix.txt.gz" "$DL/geo/GSE326777_series_matrix.txt.gz"
get "$G/GSE293nnn/GSE293224/suppl/GSE293224_Grace_counts_raw.csv.gz" "$DL/geo/GSE293224_Grace_counts_raw.csv.gz"
get "$G/GSE261nnn/GSE261866/suppl/GSE261866_gene_counts.txt.gz" "$DL/geo/GSE261866_gene_counts.txt.gz"
get "$G/GSE326nnn/GSE326777/suppl/GSE326777_gene_counts_matrix.tsv.gz" "$DL/geo/GSE326777_gene_counts_matrix.tsv.gz"
# NCBI-generated counts for GSE261866 (the input of GEO2R)
get "https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc=GSE261866&format=file&file=GSE261866_raw_counts_GRCh38.p13_NCBI.tsv.gz" \
    "$DL/geo/GSE261866_raw_counts_GRCh38.p13_NCBI.tsv.gz"

# ---------------------------------------------------------------- live GEO records (state of the record on first download)
for acc in GSE293224 GSM8878896 GSM8878897 GSM8878898 GSE261866 GSM8153232 GSM8153240 GSE326777 GSE327018; do
  get "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=$acc&targ=self&form=text&view=brief" "$DL/live/$acc.txt"
done

# ---------------------------------------------------------------- ENA run reports (run accessions, read counts, sample aliases)
F=run_accession,sample_alias,sample_title,library_layout,read_count,base_count,fastq_bytes,fastq_md5,fastq_ftp,instrument_model
for p in PRJNA1243381 PRJNA1089226 PRJNA1446898; do
  get "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$p&result=read_run&fields=$F&format=tsv" "$DL/ena/$p.tsv"
done

# ---------------------------------------------------------------- NCBI SRA locations and md5 for the two duplicated runs
for r in SRR28380586 SRR28380578; do
  get "https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve?acc=$r" "$DL/sra/sdl_$r.json"
done
# The SRA files themselves (2.7 GB each) are downloaded and md5-checked by 03_wholerun.py inside SLURM.

# ---------------------------------------------------------------- Reactome gene sets (ContentService)
# The ContentService serves the current release; VERSION records it. Our gene-set files (downloaded 24 December 2026)
# were byte-identical to the service's release 99 output on 28 December 2026.
for s in R-HSA-909733 R-HSA-9612973; do
  get "https://reactome.org/ContentService/data/participants/$s/referenceEntities" "$DL/reactome/$s.json"
done
get "https://reactome.org/ContentService/data/database/version" "$DL/reactome/VERSION"

# ---------------------------------------------------------------- MANE Select v1.5 and hg38
M=https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5
get "$M/MANE.GRCh38.v1.5.ensembl_genomic.gtf.gz" "$DL/mane/MANE.GRCh38.v1.5.ensembl_genomic.gtf.gz"
get "$M/MANE.GRCh38.v1.5.summary.txt.gz" "$DL/mane/MANE.GRCh38.v1.5.summary.txt.gz"
if [ ! -s "$PUB/hg38/hg38.fa" ]; then
  get https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz "$PUB/hg38/hg38.fa.gz"
  gunzip "$PUB/hg38/hg38.fa.gz"
fi
# Its .fai index (read by 02_build_ref.py), built once with pysam; the result matches samtools faidx
if [ ! -s "$PUB/hg38/hg38.fa.fai" ]; then
  echo "index $PUB/hg38/hg38.fa"
  ${BB_PYTHON_DE:-python3} -c "import pysam, sys; pysam.faidx(sys.argv[1])" "$PUB/hg38/hg38.fa"
fi
# ---------------------------------------------------------------- SHA-256 digests of the inputs above (not hg38 or reads)
RES=analysis/lupus-neutrophil-series/results
mkdir -p "$RES"
{ printf 'file\tsha256\n'
  (cd "$DL" && find geo live ena reactome mane -type f ! -name '*.part' | LC_ALL=C sort | while read -r f; do
     printf '%s\t%s\n' "$f" "$(sha256sum -b "$f" | cut -d' ' -f1)"; done); } > "$RES/input_sha256.tsv"
echo "fetch_data.sh done"
