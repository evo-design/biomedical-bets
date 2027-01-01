#!/usr/bin/env bash
# Download the public inputs of the dmbt1-tail-splice analysis. Run from the repository root:
#   bash analysis/dmbt1-tail-splice/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/dmbt1-tail-splice/fetch_data.sh    # only check that the main URLs answer
# Files land under ${BB_DATA:-data}/dmbt1-tail-splice/. Existing files are kept, so a second run downloads nothing.
# Two further inputs are fetched and cached by the scripts themselves: Snaptron sample metadata (02_fetch_meta.py)
# and Ensembl genomic sequence for 25 mammals (05_frame.py). All inputs are open access.
set -euo pipefail
DATA="${BB_DATA:-data}"
OWN="$DATA/dmbt1-tail-splice"
CHECK_ONLY="${CHECK_ONLY:-0}"
mkdir -p "$OWN/snaptron" "$OWN/encode" "$OWN/encode_slices" "$OWN/mouse_lr" "$OWN/proteomics"

get() {  # get <url> <destination>
  if [ "$CHECK_ONLY" = "1" ]; then
    code=$(curl -sL --retry 3 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
    case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; exit 1 ;; esac
    return
  fi
  if [ -s "$2" ]; then echo "have $2"; return; fi
  echo "fetch $1"
  curl -fL --retry 5 --retry-delay 10 -o "$2.part" "$1"
  mv "$2.part" "$2"
}

# 1. Snaptron junction tables (recount3 STAR alignments: srav3h = all human SRA, gtexv2 = GTEx v8, tcgav2 = TCGA,
#    encode1159 = ENCODE short reads; Rail-RNA alignments: srav2, gtex = GTEx v6, tcga; srav1m = all mouse SRA).
#    Human GRCh38 chr10:122635000-122694000 spans the junction into the DMBT1 terminal coding exon, the exon, the
#    candidate membrane-tail exon and 50 kb downstream; mouse mm10 chr7:131110000-131170000 spans the same region.
for c in srav3h gtexv2 tcgav2 encode1159 srav2 gtex tcga; do
  get "https://snaptron.cs.jhu.edu/$c/snaptron?regions=chr10:122635000-122694000" "$OWN/snaptron/$c.tsv"
done
get "https://snaptron.cs.jhu.edu/srav1m/snaptron?regions=chr7:131110000-131170000" "$OWN/snaptron/srav1m.tsv"

# 2. UniProt proteomics mappings (PeptideAtlas, ProteomicsDB) for human (Q9UGM3) and mouse (Q60997) DMBT1
get "https://www.ebi.ac.uk/proteins/api/proteomics?accession=Q9UGM3" "$OWN/proteomics/proteomics_Q9UGM3.json"
get "https://www.ebi.ac.uk/proteins/api/proteomics?accession=Q60997" "$OWN/proteomics/proteomics_Q60997.json"

# 3. ENCODE long-read RNA-seq: list of released experiments, then the GRCh38 alignments of each human intestinal
#    experiment (adult colon, fetal small and large intestine, Caco-2, HCT116). The list of files is committed as
#    analysis/dmbt1-tail-splice/encode_bam_list.tsv: every released human long-read RNA-seq experiment whose organ
#    slims include "intestine" (26 experiments), and every released file of output type "alignments" on GRCh38 in
#    each (one per biological replicate; 27 files, two for Caco-2). The BAMs have no hosted index, so each is
#    streamed once and only chr10:122540000-122700000 is kept.
get "https://www.encodeproject.org/search/?type=Experiment&assay_title=long+read+RNA-seq&status=released&limit=all&field=accession&field=biosample_summary&field=biosample_ontology.term_name&field=biosample_ontology.organ_slims&field=replicates.library.biosample.organism.scientific_name&field=assay_title&format=json" \
    "$OWN/encode/lr_experiments.json"
BAM_LIST=analysis/dmbt1-tail-splice/encode_bam_list.tsv
if [ "$CHECK_ONLY" != "1" ]; then
  tail -n +2 "$BAM_LIST" | while IFS=$'\t' read -r exp file size url; do
    out="$OWN/encode_slices/${exp}_${file}.bam"
    if [ -s "$out" ]; then echo "have $out"; continue; fi
    echo "stream $url"
    curl -sSf --retry 5 --retry-delay 10 "$url" | samtools view -h - \
      | awk 'BEGIN{OFS="\t"} /^@/ {print; next} $3=="chr10" && $4>=122540000 && $4<=122700000 {print}' \
      | samtools sort -O bam -o "$out.part" -
    mv "$out.part" "$out"      # only a complete slice gets the final name
    samtools index "$out"
  done
fi

# 4. Mouse long-read positive control: Oxford Nanopore cDNA of SPF mouse cecum, run 1 (SRR28289091, BioProject
#    PRJNA1086456, via ENA), aligned with minimap2 -ax splice to GRCm39 chr7:130600000-130760000 (UCSC mm39).
get "https://api.genome.ucsc.edu/getData/sequence?genome=mm39;chrom=chr7;start=130599999;end=130760000" \
    "$OWN/mouse_lr/mm39_chr7_130600000_130760000.json"
if [ ! -s "$OWN/mouse_lr/mm39_dmbt1_region.fa" ] && [ "$CHECK_ONLY" != "1" ]; then
  python3 -c "import json,sys,textwrap; s=json.load(open(sys.argv[1]))['dna'].upper(); print('>chr7_130600000'); print(textwrap.fill(s,80))" \
    "$OWN/mouse_lr/mm39_chr7_130600000_130760000.json" > "$OWN/mouse_lr/mm39_dmbt1_region.fa"
fi
if [ ! -s "$OWN/mouse_lr/CecumSPF1.bam" ] && [ "$CHECK_ONLY" != "1" ]; then
  fq="$OWN/mouse_lr/SRR28289091_1.fastq.gz"
  curl -fL -C - --retry 8 --retry-delay 10 -o "$fq" \
    "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR282/091/SRR28289091/SRR28289091_1.fastq.gz"
  echo "612c2fd1c215725ca2906754157b46ee  $fq" | md5sum -c -
  "${MINIMAP2:-minimap2}" -t 4 -ax splice --secondary=no "$OWN/mouse_lr/mm39_dmbt1_region.fa" "$fq" \
    | samtools view -b -F 4 - | samtools sort -o "$OWN/mouse_lr/CecumSPF1.bam" -
  samtools index "$OWN/mouse_lr/CecumSPF1.bam"
  rm "$fq"
fi
[ "$CHECK_ONLY" = "1" ] && get "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR282/091/SRR28289091/SRR28289091_1.fastq.gz" /dev/null
echo "done"
