#!/usr/bin/env bash
# Download the public files used by analysis/mammal-carried-missense.
#
# Destinations: DATA = ${BB_DATA:-data}/mammal-carried-missense
#   proteomes/      annotated protein sets of 62 mammal genome assemblies (59 species; species.tsv): NCBI RefSeq or
#                   GenBank protein FASTA plus the matching genomic GFF (gene membership of each protein), and the
#                   bowhead whale protein set from bowhead-whale.org (no GFF)
#   mane/           MANE v1.5 (NCBI and EMBL-EBI): summary table, Ensembl protein FASTA, Ensembl genomic GTF, and the
#                   RefSeq mRNA GenBank file
#   clinvar/        ClinVar variant_summary and submission_summary tables (weekly release dated December 15, 2026)
#   mavedb/         MaveDB score tables of five saturation mutagenesis maps (TP53 x2, MSH2, MLH1, PTEN)
#   alphamissense/  AlphaMissense hg38 scores for every possible missense SNV (Cheng et al. 2023; Zenodo 8208688)
#   hg38/           UCSC hg38 genome FASTA (for SpliceAI), with its .fai index
#   geneset/        sources of the 3,369-gene set (01b_gene_set.py): cancerhotspots.org v2 table, TCGA MC3 public MAF
#                   v0.2.8 (GDC), OncoKB cancer gene list, and HGNC complete set
# Run from the repository root. Files that already exist and are non-empty are skipped.
#   bash analysis/mammal-carried-missense/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/mammal-carried-missense/fetch_data.sh   # only check that each URL answers
#
# OncoKB and HGNC update their lists without version numbers. The gene set was built from the OncoKB list downloaded on
# December 26, 2026 (MD5 862a000556998d142b68ed81ab088f79) and the HGNC release of December 18, 2026 (MD5 of the
# uncompressed file c4e32e3ba2c6a3b8f82c681d1c4a7247); 01b_gene_set.py stops if a later list changes the gene set.
# ClinVar replaces variant_summary and submission_summary every week. The analysis used the release dated
# 2026-12-15; a fresh download gives a later release and slightly different counts. results/input_sha256.tsv records
# the SHA-256 of every input the analysis read.
set -euo pipefail
A=analysis/mammal-carried-missense
DATA="${BB_DATA:-data}/mammal-carried-missense"
CHECK_ONLY="${CHECK_ONLY:-0}"
UA="Mozilla/5.0 (compatible; biomedical-bets-fetch)"

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL -A "$UA" --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2 ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL -A "$UA" --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# 1. Mammal proteomes (NCBI FTP path is built from the assembly file prefix in species.tsv)
tail -n +2 "$A/species.tsv" | while IFS=$'\t' read -r tag species group clade source prefix; do
  if [ "$source" = "NCBI" ]; then
    acc="${prefix%%_*}_$(echo "$prefix" | cut -d_ -f2)"     # GCF_000001635.27
    num="${acc#*_}"; num="${num%.*}"                        # 000001635
    base="https://ftp.ncbi.nlm.nih.gov/genomes/all/${acc%%_*}/${num:0:3}/${num:3:3}/${num:6:3}/$prefix"
    get "$base/${prefix}_protein.faa.gz" "$DATA/proteomes/$tag.protein.faa.gz"
    get "$base/${prefix}_genomic.gff.gz" "$DATA/proteomes/$tag.genomic.gff.gz"
  else
    get "http://www.bowhead-whale.org/static/downloads/bowhead_whale_proteins.zip" "$DATA/proteomes/$tag.proteins.zip"
  fi
done

# 2. MANE v1.5
M=https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5
for f in MANE.GRCh38.v1.5.summary.txt.gz MANE.GRCh38.v1.5.ensembl_protein.faa.gz MANE.GRCh38.v1.5.ensembl_genomic.gtf.gz \
         MANE.GRCh38.v1.5.refseq_rna.gbff.gz; do
  get "$M/$f" "$DATA/mane/$f"
done

# 3. ClinVar tables (the current release; see the note above)
CV=https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited
get "$CV/variant_summary.txt.gz" "$DATA/clinvar/variant_summary.txt.gz"
get "$CV/submission_summary.txt.gz" "$DATA/clinvar/submission_summary.txt.gz"

# 4. MaveDB score tables
for urn in urn:mavedb:00000068-b-1 urn:mavedb:00001234-0-1 urn:mavedb:00000050-a-1 urn:mavedb:00001218-a-1 \
           urn:mavedb:00000054-a-1; do
  get "https://api.mavedb.org/api/v1/score-sets/$urn/scores" "$DATA/mavedb/$urn.csv"
done

# 5. AlphaMissense (hg38 table, 0.6 GB)
get "https://storage.googleapis.com/dm_alphamissense/AlphaMissense_hg38.tsv.gz" "$DATA/alphamissense/AlphaMissense_hg38.tsv.gz"

# 6. hg38 genome FASTA for SpliceAI (3.1 GB uncompressed)
if [ "$CHECK_ONLY" = "1" ]; then
  get "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz" "$DATA/hg38/hg38.fa.gz"
elif [ ! -s "$DATA/hg38/hg38.fa" ]; then
  get "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz" "$DATA/hg38/hg38.fa.gz"
  gunzip -c "$DATA/hg38/hg38.fa.gz" > "$DATA/hg38/hg38.fa.part" && mv "$DATA/hg38/hg38.fa.part" "$DATA/hg38/hg38.fa"
  rm -f "$DATA/hg38/hg38.fa.gz"
else
  echo "have $DATA/hg38/hg38.fa"
fi
# Its .fai index (05_spliceai_prep.py reads the contig names), built once with pyfaidx; the result matches samtools faidx
if [ "$CHECK_ONLY" != "1" ] && [ ! -s "$DATA/hg38/hg38.fa.fai" ]; then
  echo "index $DATA/hg38/hg38.fa"
  ${BB_PYTHON:-python3} -c "import pyfaidx, sys; pyfaidx.Faidx(sys.argv[1])" "$DATA/hg38/hg38.fa"
fi
# 7. Sources of the gene set (01b_gene_set.py)
get "https://www.cancerhotspots.org/files/hotspots_v2.xls" "$DATA/geneset/hotspots_v2.xls"
get "https://api.gdc.cancer.gov/data/1c8cfe5f-e52d-41ba-94da-f15ea1337efc" "$DATA/geneset/mc3.v0.2.8.PUBLIC.maf.gz"   # 0.75 GB, MD5 639ad8f8386e98dacc22e439188aa8fa
get "https://www.oncokb.org/api/v1/utils/cancerGeneList.txt" "$DATA/geneset/cancerGeneList.txt"
get "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt" "$DATA/geneset/hgnc_complete_set.txt"
echo "fetch_data.sh done"
