#!/usr/bin/env bash
# Download the public files used by analysis/guinea-pig-dcr3.
#
# Destinations follow shared/paths.py: DATA = ${BB_DATA:-data}/guinea-pig-dcr3
#   genomes/  17 rodent genome assemblies from NCBI (FASTA as distributed on the NCBI FTP site; see GENOMES below)
#   ref/      MANE Select v1.5 human proteins and summary (NCBI), used as queries and as the human proteome for the
#             reverse search; rat GULO protein (UniProt P10867), the query for the guinea pig GULO control
#   toga/     TOGA gene-loss classes against human hg38 (Hiller lab TOGA server): overview.table.tsv and
#             loss_summ_data.tsv.gz for the 115 rodent assemblies listed in toga_rodent_assemblies.txt
#   refseq/   NCBI GenBank records of the RefSeq models of guinea pig Tnfrsf6b and of thirteen-lined ground squirrel
#             Mchr2, Il26, S100a12, and Il37 (their RNA-seq support statements)
#   sra/      the first 4 million read-1 sequences of two RNA-seq runs of healthy adult guinea pig colon
#             (SRR18919721, SRR18919723), read with fastq-dump (SRA Toolkit; FASTQ_DUMP chooses the binary)
# Run from the repository root. Files that already exist and are non-empty are skipped.
#   bash analysis/guinea-pig-dcr3/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/guinea-pig-dcr3/fetch_data.sh   # only check that each URL answers
#
# The genome, MANE, and TOGA files used were downloaded on December 26 and 27, 2026 (UTC), and the GenBank records and
# SRA reads on December 27, 2026. 01_queries.py records the SHA-256 of every input except the
# 115 per-assembly TOGA loss tables in results/input_sha256.tsv.
set -euo pipefail
A=analysis/guinea-pig-dcr3
DATA="${BB_DATA:-data}/guinea-pig-dcr3"
CHECK_ONLY="${CHECK_ONLY:-0}"
NCBI=https://ftp.ncbi.nlm.nih.gov/genomes/all
TOGA=https://genome.senckenberg.de/download/TOGA/human_hg38_reference
FASTQ_DUMP="${FASTQ_DUMP:-fastq-dump}"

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

# Genome assemblies (accession_assembly-name); the short names are used in common.py.
GENOMES="GCF_034190915.1_mCavPor4.1 GCF_000151735.1_Cavpor3.0 GCF_000276665.1_ChiLan1.0
GCF_000247695.1_HetGla_female_1.0 GCF_000260255.1_OctDeg1.0 GCF_012274545.1_DMR_v1.0_HiC GCF_016881025.1_HiC_Itri_2
GCF_021218885.2_Marmota_monax_Labrador192_F-V1.1 GCF_003676075.3_GSC_YBM_2.1 GCF_902686445.1_mSciCar1.2
GCA_002406435.1_ASM240643v1 GCF_001984765.1_C.can_genome_v1.0 GCF_020740685.1_mJacJac1.mat.Y.cur
GCF_017639785.1_BCM_Maur_2.0 GCF_003704035.1_HU_Pman_2.1.3 GCF_036323735.1_GRCr8 GCF_000001635.27_GRCm39"
for g in $GENOMES; do
  acc=${g%%_*}_$(echo "$g" | cut -d_ -f2); n=${acc#*_}; n=${n%%.*}; p=${acc%%_*}
  get "$NCBI/$p/${n:0:3}/${n:3:3}/${n:6:3}/$g/${g}_genomic.fna.gz" "$DATA/genomes/${g}_genomic.fna.gz"
done

M=https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5
get "$M/MANE.GRCh38.v1.5.summary.txt.gz"         "$DATA/ref/MANE.GRCh38.v1.5.summary.txt.gz"
get "$M/MANE.GRCh38.v1.5.ensembl_protein.faa.gz" "$DATA/ref/MANE.GRCh38.v1.5.ensembl_protein.faa.gz"
get "https://rest.uniprot.org/uniprotkb/P10867.fasta" "$DATA/ref/rat_GULO_P10867.fasta"   # rat GULO (UniProt)

get "$TOGA/overview.table.tsv" "$DATA/toga/overview.table.tsv"
while read -r d; do
  get "$TOGA/Rodentia/$d/loss_summ_data.tsv.gz" "$DATA/toga/$d/loss_summ_data.tsv.gz"
done < $A/toga_rodent_assemblies.txt

E="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&rettype=gb&retmode=text"
for acc in XM_003462829.6 XM_005335882.5 XM_021728691.3 XM_005331250.5 XM_005340256.3; do
  get "$E&id=$acc" "$DATA/refseq/$acc.gb"
  [ "$CHECK_ONLY" = "1" ] || sleep 1
done

for r in SRR18919721 SRR18919723; do
  if [ "$CHECK_ONLY" = "1" ]; then
    get "https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/run_new?acc=$r" /dev/null
    continue
  fi
  if [ -s "$DATA/sra/${r}_1.fastq" ]; then echo "have $DATA/sra/${r}_1.fastq"; continue; fi
  echo "get  $r (first 4,000,000 spots, read 1) -> $DATA/sra/${r}_1.fastq"
  tmp="$DATA/sra/tmp_$r"; mkdir -p "$tmp"
  (cd "$tmp" && "$FASTQ_DUMP" -X 4000000 --split-files --skip-technical "$r")
  mv "$tmp/${r}_1.fastq" "$DATA/sra/${r}_1.fastq"
  rm -rf "$tmp"
done
echo "fetch_data.sh done"
