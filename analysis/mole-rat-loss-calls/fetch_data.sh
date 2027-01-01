#!/usr/bin/env bash
# Download the public files used by analysis/mole-rat-loss-calls.
#
# Destinations follow shared/paths.py: DATA = ${BB_DATA:-data}/mole-rat-loss-calls
#   genomes/  four naked mole-rat (Heterocephalus glaber) genome assemblies from NCBI:
#               GCA_000230445.1 HetGla_1.0       the assembly of the 2011 genome paper (short reads, 2011)
#               GCF_000247695.1 HetGla_female_1.0 a second short-read assembly of another animal (2012; UCSC hetGla2)
#               GCF_053883595.1 H.glaber_assembly_v1.0  long-read assembly (Canu and Pilon, 2025), with the NCBI RefSeq
#                                annotation (GFF) whose gene models carry the RNA-seq support statements
#               GCA_988278965.1 mHetGla1.1.hap1  long-read, chromosome-level haplotype assembly (hifiasm, 2026)
#   ref/      MANE Select v1.5 human proteins and summary (NCBI); reviewed mouse UniProt proteins for the genes tested
#             with a second query species
#             and the NCBI GenBank record of the curated naked mole-rat Azin2 RefSeq (NM_001293743.1)
#   toga/     TOGA gene-loss classes against human hg38 for hetGla2 and HLhetGla3 (Hiller lab TOGA download server)
# Run from the repository root. Files that already exist and are non-empty are skipped.
#   bash analysis/mole-rat-loss-calls/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/mole-rat-loss-calls/fetch_data.sh   # only check that each URL answers
#
# The genome, MANE, and TOGA files used were downloaded on December 26, 2026 (UTC); the UniProt and GenBank records
# were retrieved on December 27, 2026. 01_queries.py records the SHA-256 of every input in results/input_sha256.tsv.
set -euo pipefail
DATA="${BB_DATA:-data}/mole-rat-loss-calls"
CHECK_ONLY="${CHECK_ONLY:-0}"
NCBI=https://ftp.ncbi.nlm.nih.gov/genomes/all
TOGA=https://genome.senckenberg.de/download/TOGA/human_hg38_reference/Rodentia

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2 ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

get "$NCBI/GCA/000/230/445/GCA_000230445.1_HetGla_1.0/GCA_000230445.1_HetGla_1.0_genomic.fna.gz" \
    "$DATA/genomes/GCA_000230445.1_HetGla_1.0_genomic.fna.gz"
get "$NCBI/GCF/000/247/695/GCF_000247695.1_HetGla_female_1.0/GCF_000247695.1_HetGla_female_1.0_genomic.fna.gz" \
    "$DATA/genomes/GCF_000247695.1_HetGla_female_1.0_genomic.fna.gz"
get "$NCBI/GCF/053/883/595/GCF_053883595.1_H.glaber_assembly_v1.0/GCF_053883595.1_H.glaber_assembly_v1.0_genomic.fna.gz" \
    "$DATA/genomes/GCF_053883595.1_H.glaber_assembly_v1.0_genomic.fna.gz"
get "$NCBI/GCF/053/883/595/GCF_053883595.1_H.glaber_assembly_v1.0/GCF_053883595.1_H.glaber_assembly_v1.0_genomic.gff.gz" \
    "$DATA/genomes/GCF_053883595.1_H.glaber_assembly_v1.0_genomic.gff.gz"
get "$NCBI/GCA/988/278/965/GCA_988278965.1_mHetGla1.1.hap1/GCA_988278965.1_mHetGla1.1.hap1_genomic.fna.gz" \
    "$DATA/genomes/GCA_988278965.1_mHetGla1.1.hap1_genomic.fna.gz"

M=https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5
get "$M/MANE.GRCh38.v1.5.summary.txt.gz"         "$DATA/ref/MANE.GRCh38.v1.5.summary.txt.gz"
get "$M/MANE.GRCh38.v1.5.ensembl_protein.faa.gz" "$DATA/ref/MANE.GRCh38.v1.5.ensembl_protein.faa.gz"

for a in hetGla2 HLhetGla3; do
  get "$TOGA/Heterocephalus_glaber__naked_mole-rat__$a/loss_summ_data.tsv.gz" "$DATA/toga/$a/loss_summ_data.tsv.gz"
done

get "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NM_001293743.1&rettype=gb&retmode=text" \
    "$DATA/ref/NM_001293743.1.gb"

# Reviewed mouse proteins (UniProt REST), one FASTA per gene; the first reviewed record of the exact gene name is used.
for pair in GUCY2D:Gucy2e CRYBA4:Cryba4 GNAT2:Gnat2 SLC24A1:Slc24a1 AZIN2:Azin2 DEDD:Dedd CNOT4:Cnot4 RNF5:Rnf5; do
  hs=${pair%%:*}; mm=${pair##*:}
  get "https://rest.uniprot.org/uniprotkb/search?query=gene_exact:${mm}+AND+organism_id:10090+AND+reviewed:true&format=fasta" \
      "$DATA/ref/mouse/${hs}.faa"
done
echo "fetch_data.sh done"
