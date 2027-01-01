#!/usr/bin/env bash
# Download the public inputs of the ramp3-liver-endothelium analysis. Run from the repository root:
#   bash analysis/ramp3-liver-endothelium/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/ramp3-liver-endothelium/fetch_data.sh    # only check that every URL answers
# Files land under ${BB_DATA:-data}/ramp3-liver-endothelium/. Existing files (or links to cached copies) are kept, so a
# second run downloads nothing. All inputs are open access.
set -euo pipefail
DATA="${BB_DATA:-data}"
OWN="$DATA/ramp3-liver-endothelium"
CHECK_ONLY="${CHECK_ONLY:-0}"
mkdir -p "$OWN"/{cm,orthologs_e75,gtex,tms_bulk,ref,ratbodymap,mgi,brawand,bgee,ensembl,cellxgene}

get() {  # get <url> <destination>
  if [ "$CHECK_ONLY" = "1" ]; then
    code=$(curl -sL --retry 3 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
    case "$code" in 200|206|226) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; exit 1 ;; esac
    return
  fi
  if [ -s "$2" ]; then echo "have $2"; return; fi
  echo "fetch $1"
  curl -fL --retry 5 --retry-delay 10 -C - -o "$2.part" "$1"
  mv "$2.part" "$2"
}

# --- Cardoso-Moreira et al. 2019: organ development RNA-seq of seven species (ArrayExpress), RPKM tables ---
AE=https://ftp.ebi.ac.uk/pub/databases/microarray/data/experiment/MTAB
for rec in E-MTAB-6814:1:Human E-MTAB-6798:1:Mouse E-MTAB-6811:1:Rat E-MTAB-6813:2:Rhesus E-MTAB-6782:1:Rabbit \
           E-MTAB-6833:2:Opossum; do
  acc=${rec%%:*}; rest=${rec#*:}; part=${rest%%:*}; sp=${rest#*:}
  dest="$OWN/cm/$sp.RPKM.txt"
  if [ "$CHECK_ONLY" = "1" ]; then get "$AE/$acc/$acc.processed.$part.zip" /dev/null; continue; fi
  if [ -s "$dest" ]; then echo "have $dest"; continue; fi
  get "$AE/$acc/$acc.processed.$part.zip" "$OWN/cm/$acc.processed.$part.zip"
  unzip -p "$OWN/cm/$acc.processed.$part.zip" "$sp.RPKM.txt" > "$dest.part" && mv "$dest.part" "$dest"
done

# --- Ensembl release 75 (the annotation era of those tables): human one-to-one orthologs from the Feb 2014 BioMart ---
MART75=http://feb2014.archive.ensembl.org/biomart/martservice
for sp in mmusculus rnorvegicus mmulatta ocuniculus mdomestica; do
  dest="$OWN/orthologs_e75/hs_$sp.e75.tsv"
  Q='<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query><Query virtualSchemaName="default" formatter="TSV" header="1" uniqueRows="1" count="" datasetConfigVersion="0.6"><Dataset name="hsapiens_gene_ensembl" interface="default"><Attribute name="ensembl_gene_id"/><Attribute name="external_gene_id"/><Attribute name="'$sp'_homolog_ensembl_gene"/><Attribute name="'$sp'_homolog_orthology_type"/><Attribute name="'$sp'_homolog_perc_id"/></Dataset></Query>'
  if [ "$CHECK_ONLY" = "1" ]; then echo "skip BioMart check ($sp)"; continue; fi
  if [ -s "$dest" ]; then echo "have $dest"; continue; fi
  echo "fetch BioMart e75 human-$sp orthologs"
  curl -sfLG --retry 5 --data-urlencode "query=$Q" "$MART75" -o "$dest.part"
  head -1 "$dest.part" | grep -q "^Ensembl Gene ID" || { echo "BioMart e75 returned no table for $sp" >&2; exit 1; }
  mv "$dest.part" "$dest"
done

# --- GTEx v8 gene TPM and sample attributes ---
get https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz \
    "$OWN/gtex/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz"
get https://storage.googleapis.com/adult-gtex/annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt \
    "$OWN/gtex/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt"

# --- Tabula Muris Senis bulk RNA-seq (GEO GSE132040) and the mouse annotation it was counted with (GENCODE vM19) ---
GEO=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE132nnn/GSE132040/suppl
get "$GEO/GSE132040_190214_A00111_0269_AHH3J3DSXX_190214_A00111_0270_BHHMFWDSXX.csv.gz" \
    "$OWN/tms_bulk/GSE132040_190214_A00111_0269_AHH3J3DSXX_190214_A00111_0270_BHHMFWDSXX.csv.gz"
get "$GEO/GSE132040_MACA_Bulk_metadata.csv.gz" "$OWN/tms_bulk/GSE132040_MACA_Bulk_metadata.csv.gz"
get https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M19/gencode.vM19.annotation.gtf.gz \
    "$OWN/ref/gencode.vM19.annotation.gtf.gz"

# --- Rat BodyMap (GEO GSE53960): per-sample FPKM files of heart and liver, from the series archive ---
RB=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE53nnn/GSE53960/suppl/GSE53960_RAW.tar
if [ "$CHECK_ONLY" = "1" ]; then get "$RB" /dev/null
elif [ "$(ls "$OWN/ratbodymap" | grep -c -E '_SEQC_' || true)" -ge 64 ]; then echo "have $OWN/ratbodymap"
else
  get "$RB" "$OWN/ratbodymap/GSE53960_RAW.tar"
  tar -xf "$OWN/ratbodymap/GSE53960_RAW.tar" -C "$OWN/ratbodymap" --wildcards '*_SEQC_Hrt_*' '*_SEQC_Lvr_*'
fi

# --- MGI human-mouse homology report ---
if [ "$CHECK_ONLY" = "1" ]; then get https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt /dev/null
elif [ -s "$OWN/mgi/HOM_MouseHumanSequence.rpt.gz" ]; then echo "have $OWN/mgi/HOM_MouseHumanSequence.rpt.gz"
else
  get https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt "$OWN/mgi/HOM_MouseHumanSequence.rpt"
  gzip "$OWN/mgi/HOM_MouseHumanSequence.rpt"
fi

# --- Brawand et al. 2011 as processed by Expression Atlas (E-GEOD-30352): FPKM quartiles and assay groups ---
EA=https://ftp.ebi.ac.uk/pub/databases/microarray/data/atlas/experiments/E-GEOD-30352
get "$EA/E-GEOD-30352.tsv" "$OWN/brawand/E-GEOD-30352.tsv"
get "$EA/E-GEOD-30352-configuration.xml" "$OWN/brawand/E-GEOD-30352-configuration.xml"

# --- Merkin et al. 2012 (GSE41637) as processed by Bgee 16.0, and Ensembl 116 orthologs to read it ---
BG=https://www.bgee.org/ftp/bgee_v16_0/download/processed_expr_values/rna_seq
for sp in Mus_musculus Rattus_norvegicus Macaca_mulatta Bos_taurus; do
  get "$BG/$sp/${sp}_RNA-Seq_read_counts_TPM_GSE41637.tsv.gz" "$OWN/bgee/${sp}_RNA-Seq_read_counts_TPM_GSE41637.tsv.gz"
done
get https://ftp.ensembl.org/pub/release-116/tsv/ensembl-compara/homologies/homo_sapiens/Compara.116.protein_default.homologies.tsv.gz \
    "$OWN/ensembl/Compara.116.protein_default.homologies.tsv.gz"
MART='<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query><Query virtualSchemaName="default" formatter="TSV" header="1" uniqueRows="0" count="" datasetConfigVersion="0.6"><Dataset name="hsapiens_gene_ensembl" interface="default"><Attribute name="ensembl_gene_id"/><Attribute name="external_gene_name"/><Attribute name="mmusculus_homolog_ensembl_gene"/><Attribute name="mmusculus_homolog_associated_gene_name"/><Attribute name="mmusculus_homolog_orthology_type"/><Attribute name="mmusculus_homolog_perc_id"/></Dataset></Query>'
HM="$OWN/ensembl/human_mouse_orthologs_ens116.tsv"
if [ "$CHECK_ONLY" = "1" ]; then echo "skip BioMart check (Ensembl 116)"
elif [ -s "$HM" ]; then echo "have $HM"
else
  echo "fetch BioMart human-mouse orthologs (Ensembl 116 archive)"
  curl -sfLG --retry 5 --data-urlencode "query=$MART" https://jun2026.archive.ensembl.org/biomart/martservice -o "$HM.part"
  head -1 "$HM.part" | grep -q "^Gene stable ID" || { echo "BioMart returned no table" >&2; exit 1; }
  mv "$HM.part" "$HM"
fi

# --- CELLxGENE Discover h5ad files (Census 2023-12-15 source files): Tabula Sapiens (all cells), human liver atlases of Guilliams et al. and Andrews et al., Tabula Muris Senis liver ---
CXG=https://cellxgene-census-public-us-west-2.s3.us-west-2.amazonaws.com/cell-census/2023-12-15/h5ads
for id in 53d208b0-2cfd-4366-9866-c3c6114081bc e84f2780-51e8-4cfa-8aa0-13bbfef677c7 ddb22b3d-a75c-4dd1-9730-dff7fc8ca530 4546e757-34d0-4d17-be06-538318925fcd 6202a243-b713-4e12-9ced-c387f8483dea; do
  get "$CXG/$id.h5ad" "$OWN/cellxgene/$id.h5ad"
done
echo "done"
