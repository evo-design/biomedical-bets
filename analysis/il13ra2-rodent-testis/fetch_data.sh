#!/usr/bin/env bash
# Download the public inputs of the il13ra2-rodent-testis analysis. Run from the repository root:
#   bash analysis/il13ra2-rodent-testis/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/il13ra2-rodent-testis/fetch_data.sh    # only check that every URL answers
# Files land under ${BB_DATA:-data}/il13ra2-rodent-testis/. Existing files (or links to cached copies) are kept, so a
# second run downloads nothing. All inputs are open access.
# Local copies: LOCAL_CACHE may name a colon-separated list of directories; a file found anywhere below one of them
# under its public file name is linked instead of downloaded.
set -euo pipefail
DATA="${BB_DATA:-data}"
OWN="$DATA/il13ra2-rodent-testis"
CHECK_ONLY="${CHECK_ONLY:-0}"
LOCAL_CACHE="${LOCAL_CACHE:-}"
FAILED=0
mkdir -p "$OWN"/{cm,gtex,ratbodymap,brawand,merkin,ucsc,orthologs,hpa}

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

# --- Rat BodyMap (GEO GSE53960): per-sample FPKM tables of the 16 testis libraries (GSM1328757 to GSM1328772) ---
for i in $(seq 1328757 1328772); do
  n=$((i - 1328757))
  ages=(002 006 021 104); age=${ages[$(( n / 4 ))]}; rep=$(( n % 4 + 1 ))
  f="GSM${i}_SEQC_Tst_M_${age}_${rep}.txt.gz"
  get "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM1328nnn/GSM${i}/suppl/$f" "$OWN/ratbodymap/$f"
done

# --- Brawand et al. 2011 through Expression Atlas (E-GEOD-30352): baseline FPKM summaries and assay groups ---
EA=https://ftp.ebi.ac.uk/pub/databases/microarray/data/atlas/experiments/E-GEOD-30352
get "$EA/E-GEOD-30352.tsv" "$OWN/brawand/E-GEOD-30352.tsv"
get "$EA/E-GEOD-30352-configuration.xml" "$OWN/brawand/E-GEOD-30352-configuration.xml"

# --- Merkin et al. 2012 (GEO GSE41637): Cufflinks transcript tables of the 12 testis libraries, and the UCSC gene
# models of the assemblies they were mapped to ---
while read -r gsm name; do
  get "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM1020nnn/$gsm/suppl/${gsm}_${name}.transcripts.gtf.gz" \
      "$OWN/merkin/${gsm}_${name}.transcripts.gtf.gz"
done <<'LIST'
GSM1020648 mouse_a_testes
GSM1020656 mouse_b_testes
GSM1020665 mouse_c_testes
GSM1020674 rat_a_testes
GSM1020683 rat_b_testes
GSM1020692 rat_c_testes
GSM1020701 rhesus_a_testes
GSM1020710 rhesus_b_testes
GSM1020719 rhesus_c_testes
GSM1020728 cow_a_testes
GSM1020737 cow_b_testes
GSM1020746 cow_c_testes
LIST
UC=https://hgdownload.soe.ucsc.edu/goldenPath
get "$UC/rheMac2/database/ensGene.txt.gz" "$OWN/ucsc/rheMac2_ensGene.txt.gz"
for asm in mm9 rn4 bosTau4; do
  get "$UC/$asm/database/refGene.txt.gz" "$OWN/ucsc/${asm}_refGene.txt.gz"
done

# --- Human Protein Atlas release 26: single-cell RNA by cell type (nCPM) ---
get https://v26.proteinatlas.org/download/tsv/rna_single_cell_type.tsv.zip "$OWN/hpa/rna_single_cell_type.tsv.zip"

if [ "$CHECK_ONLY" = "1" ] && [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "fetch_data.sh: inputs in $OWN"
