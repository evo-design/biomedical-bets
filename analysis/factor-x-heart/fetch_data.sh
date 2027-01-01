#!/usr/bin/env bash
# Download the public inputs of the factor-x-heart analysis. Run from the repository root:
#   bash analysis/factor-x-heart/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/factor-x-heart/fetch_data.sh    # only check that every URL answers
# Files land under ${BB_DATA:-data}/factor-x-heart/. Existing files (or links to cached copies) are kept, so a second
# run downloads nothing. All inputs are open access.
# Local copies: LOCAL_CACHE may name a colon-separated list of directories; a file found anywhere below one of them
# under its public file name is linked instead of downloaded.
set -euo pipefail
DATA="${BB_DATA:-data}"
OWN="$DATA/factor-x-heart"
CHECK_ONLY="${CHECK_ONLY:-0}"
LOCAL_CACHE="${LOCAL_CACHE:-}"
FAILED=0
mkdir -p "$OWN"/{cm,gtex,tms,ratbodymap,brawand,merkin,ucsc,orthologs,cxg,gencode}

cached() {  # cached <file name>: print the first copy found below a LOCAL_CACHE directory
  local d hit
  IFS=: read -ra dirs <<< "$LOCAL_CACHE"
  for d in "${dirs[@]}"; do
    [ -n "$d" ] && [ -d "$d" ] || continue
    hit=$(find -L "$d" -maxdepth 4 -name "$1" -size +0 -print -quit 2>/dev/null)
    if [ -n "$hit" ]; then echo "$hit"; return 0; fi
  done
}

get() {  # get <url> <destination>
  local url="$1" dest="$2" local_copy=""
  if [ "$CHECK_ONLY" = "1" ]; then
    code=$(curl -sL --retry 3 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; FAILED=$((FAILED + 1)) ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then return 0; fi
  [ -n "$LOCAL_CACHE" ] && local_copy=$(cached "$(basename "$dest")")
  if [ -n "$local_copy" ]; then ln -s "$(readlink -f "$local_copy")" "$dest"; return 0; fi
  echo "fetch $url"
  curl -fL --retry 5 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# --- Cardoso-Moreira et al. 2019: developmental organ RNA-seq of seven species, RPKM tables (ArrayExpress) ---
for pair in E-MTAB-6814:Human E-MTAB-6813:Rhesus E-MTAB-6798:Mouse E-MTAB-6811:Rat E-MTAB-6782:Rabbit E-MTAB-6833:Opossum; do
  acc=${pair%%:*}; sp=${pair##*:}
  get "https://www.ebi.ac.uk/biostudies/files/$acc/$sp.RPKM.txt" "$OWN/cm/$sp.RPKM.txt"
done

# --- Ensembl release 75 one-to-one orthologs of human genes (BioMart of the Ensembl archive of February 2014) ---
# Columns: human gene ID, human gene name, other-species gene ID, homology type, % identity. The archive's BioMart is
# often unavailable; this is the query that produced the copy used here.
for sp in mmusculus rnorvegicus mmulatta ocuniculus mdomestica; do
  dest="$OWN/orthologs/hs_$sp.e75.tsv"
  if [ "$CHECK_ONLY" = "1" ]; then echo "skip BioMart check (Ensembl 75 archive query endpoint)"; continue; fi
  if [ -s "$dest" ]; then continue; fi
  local_copy=""; [ -n "$LOCAL_CACHE" ] && local_copy=$(cached "hs_$sp.e75.tsv")
  if [ -n "$local_copy" ]; then ln -s "$(readlink -f "$local_copy")" "$dest"; continue; fi
  q="<?xml version=\"1.0\" encoding=\"UTF-8\"?><!DOCTYPE Query><Query virtualSchemaName=\"default\" formatter=\"TSV\" header=\"1\" uniqueRows=\"0\" count=\"\" datasetConfigVersion=\"0.6\"><Dataset name=\"hsapiens_gene_ensembl\" interface=\"default\"><Attribute name=\"ensembl_gene_id\"/><Attribute name=\"external_gene_name\"/><Attribute name=\"${sp}_homolog_ensembl_gene\"/><Attribute name=\"${sp}_homolog_orthology_type\"/><Attribute name=\"${sp}_homolog_perc_id\"/></Dataset></Query>"
  curl -sfLG --retry 5 --data-urlencode "query=$q" http://feb2014.archive.ensembl.org/biomart/martservice -o "$dest.part"
  head -1 "$dest.part" | grep -q "Ensembl Gene ID" || { echo "BioMart returned no table for $sp" >&2; exit 1; }
  mv "$dest.part" "$dest"
done

# --- GTEx v8 gene TPM (all samples) and sample attributes ---
GT=https://storage.googleapis.com/adult-gtex
get "$GT/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz" \
    "$OWN/gtex/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz"
get "$GT/annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt" \
    "$OWN/gtex/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt"

# --- Tabula Muris Senis bulk RNA-seq (GEO GSE132040) and GENCODE vM19 mouse annotation for gene lengths ---
GEO=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE132nnn/GSE132040/suppl
for f in GSE132040_190214_A00111_0269_AHH3J3DSXX_190214_A00111_0270_BHHMFWDSXX.csv.gz GSE132040_MACA_Bulk_metadata.csv.gz; do
  get "$GEO/$f" "$OWN/tms/$f"
done
get https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M19/gencode.vM19.annotation.gtf.gz \
    "$OWN/gencode/gencode.vM19.annotation.gtf.gz"

# --- Rat BodyMap (GEO GSE53960): per-sample FPKM tables of the 32 heart libraries (GSM1328533 to GSM1328564) ---
for i in $(seq 1328533 1328564); do
  n=$((i - 1328533)); sex=F; [ $n -ge 16 ] && sex=M
  ages=(002 006 021 104); age=${ages[$(( (n % 16) / 4 ))]}; rep=$(( n % 4 + 1 ))
  f="GSM${i}_SEQC_Hrt_${sex}_${age}_${rep}.txt.gz"
  get "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM1328nnn/GSM${i}/suppl/$f" "$OWN/ratbodymap/$f"
done

# --- Brawand et al. 2011 through Expression Atlas (E-GEOD-30352): baseline FPKM summaries and assay groups ---
EA=https://ftp.ebi.ac.uk/pub/databases/microarray/data/atlas/experiments/E-GEOD-30352
get "$EA/E-GEOD-30352.tsv" "$OWN/brawand/E-GEOD-30352.tsv"
get "$EA/E-GEOD-30352-configuration.xml" "$OWN/brawand/E-GEOD-30352-configuration.xml"

# --- Merkin et al. 2012 (GEO GSE41637): Cufflinks transcript tables of the 11 heart libraries (GEO has no heart
# library for mouse b), and the UCSC gene models of the assemblies they were mapped to ---
while read -r gsm name; do
  get "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM1020nnn/$gsm/suppl/${gsm}_${name}.transcripts.gtf.gz" \
      "$OWN/merkin/${gsm}_${name}.transcripts.gtf.gz"
done <<'EOF'
GSM1020642 mouse_a_heart
GSM1020659 mouse_c_heart
GSM1020668 rat_a_heart
GSM1020677 rat_b_heart
GSM1020686 rat_c_heart
GSM1020695 rhesus_a_heart
GSM1020704 rhesus_b_heart
GSM1020713 rhesus_c_heart
GSM1020722 cow_a_heart
GSM1020731 cow_b_heart
GSM1020740 cow_c_heart
EOF
UC=https://hgdownload.soe.ucsc.edu/goldenPath
get "$UC/rheMac2/database/ensGene.txt.gz" "$OWN/ucsc/rheMac2_ensGene.txt.gz"
for asm in mm9 rn4 bosTau4; do
  get "$UC/$asm/database/refGene.txt.gz" "$OWN/ucsc/${asm}_refGene.txt.gz"
done

# --- CELLxGENE Census 2023-12-15 source h5ads: adult human heart (Litvinukova et al. 2020, d4e69e01) and the
# Tabula Muris Senis heart (10x 1fe63353, Smart-seq2 1efd4700) ---
CENSUS=https://cellxgene-census-public-us-west-2.s3.us-west-2.amazonaws.com/cell-census/2023-12-15/h5ads
for ds in d4e69e01-3ba2-4d6b-a15d-e7048f78f22e 1fe63353-9e75-4824-aa30-ed8d84be748c 1efd4700-87dd-4b45-8762-11ba3fea7a65; do
  get "$CENSUS/$ds.h5ad" "$OWN/cxg/$ds.h5ad"
done

if [ "$CHECK_ONLY" = "1" ] && [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "fetch_data.sh: inputs in $OWN"
