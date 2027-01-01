#!/usr/bin/env bash
# Download the public inputs of the art1-human-heart analysis. Run from the repository root:
#   bash analysis/art1-human-heart/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/art1-human-heart/fetch_data.sh    # only check that every URL answers
# Files land under ${BB_DATA:-data}/art1-human-heart/. Existing files (or links to cached copies) are kept, so a second
# run downloads nothing. All inputs are open access. The Bgee per-experiment expression tables are streamed and filtered
# by 01_fetch_bgee.py, which reads the library annotations downloaded here.
set -euo pipefail
DATA="${BB_DATA:-data}"
OWN="$DATA/art1-human-heart"
CHECK_ONLY="${CHECK_ONLY:-0}"
UA="Mozilla/5.0 (compatible; research-data-client/1.0)"   # used only for Expression Atlas (GEO rejects it)
mkdir -p "$OWN"/{cm2019,gtex,geo,gxa,paxdb,bgee,bgee_rows,ensembl,seq}

get() {  # get <url> <destination> [extra curl options]
  local url="$1" dest="$2"; shift 2
  if [ "$CHECK_ONLY" = "1" ]; then
    code=$(curl -sL "$@" --retry 3 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; exit 1 ;; esac
    return
  fi
  if [ -s "$dest" ]; then echo "have $dest"; return; fi
  echo "fetch $url"
  curl -sSfL "$@" --retry 5 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# --- Cardoso-Moreira et al. 2019 organ development series (ArrayExpress processed RPKM tables; Ensembl 71 gene IDs) ---
for pair in E-MTAB-6798:Mouse E-MTAB-6811:Rat E-MTAB-6782:Rabbit E-MTAB-6813:Rhesus E-MTAB-6814:Human; do
  acc=${pair%%:*}; sp=${pair##*:}
  get "https://www.ebi.ac.uk/biostudies/files/$acc/$sp.RPKM.txt" "$OWN/cm2019/${acc}_$sp.RPKM.txt"
done

# --- GTEx v8: gene TPM for every sample and the sample attributes ---
GT=https://storage.googleapis.com/adult-gtex
get "$GT/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz" \
    "$OWN/gtex/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz"
get "$GT/annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt" \
    "$OWN/gtex/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt"

# --- MAGNet failing and non-failing left ventricles (GEO GSE141910): NCBI-computed TPM and the series matrix ---
get "https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc=GSE141910&format=file&file=GSE141910_norm_counts_TPM_GRCh38.p13_NCBI.tsv.gz" \
    "$OWN/geo/GSE141910_norm_counts_TPM_GRCh38.p13_NCBI.tsv.gz"
get https://ftp.ncbi.nlm.nih.gov/geo/series/GSE141nnn/GSE141910/matrix/GSE141910_series_matrix.txt.gz \
    "$OWN/geo/GSE141910_series_matrix.txt.gz"

# --- Expression Atlas baseline proteomics experiments (heart and muscle of human, mouse, rat, and pig) ---
for acc in E-PROT-1 E-PROT-10 E-PROT-11 E-PROT-13 E-PROT-15 E-PROT-29 E-PROT-43 E-PROT-45 E-PROT-62 E-PROT-79 \
           E-PROT-81 E-PROT-85 E-PROT-91 E-PROT-92 E-PROT-114 E-PROT-115 E-PROT-120 E-PROT-126 E-PROT-131 \
           E-PROT-141 E-PROT-151; do
  get "https://www.ebi.ac.uk/gxa/experiments-content/$acc/resources/ExperimentDownloadSupplier.Proteomics/tsv" \
      "$OWN/gxa/$acc.tsv" -A "$UA"   # Expression Atlas refuses requests without a browser-like user agent
done

# --- PaxDb 6.1 protein abundance datasets (heart and skeletal muscle of human, mouse, and rat) ---
PX=https://pax-db.org/downloads/6.1/datasets
for f in 9606-Adult_Heart_Kim_2014_SEQUEST.txt 9606-Fetal_Heart_Kim_2014_SEQUEST.txt 9606-HEART-integrated.txt \
         9606-Human_Heart_Kline2008_JProteomeRes_peptide.txt 9606-Human_heart_ThinThinAye_MolecularBioSystems2010_APEX.txt \
         9606-Human_heart_ThinThinAye_MolecularBioSystems2010_combine_MethodABC_I.txt 9606-PA_heart_201408.txt \
         9606-PXD006675_Doll_Nat_Comm_2017_heart_atrium.txt 9606-PXD006675_Doll_Nat_Comm_2017_heart_ventricle.txt \
         9606-PXD009196_dda_muscle_exercise.txt 9606-PXD009196_dia_muscle.txt \
         9606-PXD010154_Wang_Mol_Syst_Bio_2019_human_deep_proteome_Heart.txt 9606-PXD011919_tissue.txt \
         9606-PXD018678_dia_heart.txt 9606-PXD020192_heart.txt 9606-PXD020192_skeletal_muscle.txt \
         9606-PXD025906_nontreated.txt 9606-SKELETAL_MUSCLE-integrated.txt \
         10090-HEART-integrated.txt 10090-Heart_geiger_2013.txt 10090-MUSCLE-integrated.txt \
         10090-Mouse_heart_Huttlin_cell2010.csv.txt 10090-Mouse_heart_Kruger2008_cell.txt 10090-Muscle_geiger_2013.txt \
         10090-PXD000288_Deshmukh_Mol_Cell_Proteomics_2015_muscle.txt \
         10090-PXD002870_Lau_Sci_Data_2016_mouse_heart_6strains_combined.txt 10090-PXD007171_ctrl_ventricle.txt \
         10090-PXD030647_heart.txt 10090-PXD035552_muscle.txt 10090-PXD044236_control.txt \
         10090-SKELETAL_MUSCLE-integrated.txt 10090-mouse_heart_kislinger2006_cell.txt \
         10116-CARDIAC_VENTRICLE-integrated.txt 10116-HEART-integrated.txt; do
  get "$PX/${f%%-*}/$f" "$OWN/paxdb/$f"
done

# --- Bgee 16.0 library annotations for 27 mammals (the expression tables are streamed by 01_fetch_bgee.py) ---
BG=https://www.bgee.org/ftp/bgee_v16_0/download/processed_expr_values/rna_seq
for sp in Homo_sapiens Pan_troglodytes Pan_paniscus Gorilla_gorilla Macaca_mulatta Macaca_fascicularis Macaca_nemestrina \
          Papio_anubis Cercocebus_atys Chlorocebus_sabaeus Callithrix_jacchus Microcebus_murinus Mus_musculus \
          Rattus_norvegicus Cavia_porcellus Heterocephalus_glaber Oryctolagus_cuniculus Canis_lupus_familiaris \
          Felis_catus Equus_caballus Sus_scrofa Bos_taurus Ovis_aries Capra_hircus Manis_javanica \
          Monodelphis_domestica Ornithorhynchus_anatinus; do
  get "$BG/$sp/${sp}_RNA-Seq_experiments_libraries.tar.gz" "$OWN/bgee/${sp}_RNA-Seq_experiments_libraries.tar.gz"
done

# --- Ensembl REST: orthologs of human ART1, ART3, and TNNT2 (gene IDs used to find them in Bgee tables) ---
for pair in ART1:ENSG00000129744 ART3:ENSG00000156219 TNNT2:ENSG00000118194; do
  g=${pair%%:*}; id=${pair##*:}
  get "https://rest.ensembl.org/homology/id/human/$id?type=orthologues;format=condensed;content-type=application/json" \
      "$OWN/ensembl/homology_$g.json"
done
# Ensembl 116 BioMart: human-mouse orthologs (for ranking ART1 among genes by the mouse-to-human heart contrast)
MART='<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query><Query virtualSchemaName="default" formatter="TSV" header="1" uniqueRows="0" count="" datasetConfigVersion="0.6"><Dataset name="hsapiens_gene_ensembl" interface="default"><Attribute name="ensembl_gene_id"/><Attribute name="external_gene_name"/><Attribute name="mmusculus_homolog_ensembl_gene"/><Attribute name="mmusculus_homolog_associated_gene_name"/><Attribute name="mmusculus_homolog_orthology_type"/><Attribute name="mmusculus_homolog_perc_id"/></Dataset></Query>'
HM="$OWN/ensembl/human_mouse_orthologs_ens116.tsv"
if [ "$CHECK_ONLY" = "1" ]; then echo "skip BioMart check (query endpoint)"
elif [ -s "$HM" ]; then echo "have $HM"
else
  echo "fetch BioMart human-mouse orthologs (Ensembl 116 archive)"
  curl -sfLG --retry 5 --data-urlencode "query=$MART" https://jun2026.archive.ensembl.org/biomart/martservice -o "$HM.part"
  head -1 "$HM.part" | grep -q "^Gene stable ID" || { echo "BioMart returned no table" >&2; exit 1; }
  mv "$HM.part" "$HM"
fi

# --- Sequences: human ART1 coding sequence and all transcripts of its paralogs (Ensembl REST), ART family proteins of
#     human and mouse (UniProt, reviewed and unreviewed) ---
ens_seq() {  # ens_seq <gene symbol> <type cds|cdna> <destination>
  local dest="$3"
  if [ "$CHECK_ONLY" = "1" ]; then get "https://rest.ensembl.org/lookup/symbol/homo_sapiens/$1?content-type=application/json" /dev/null; return; fi
  if [ -s "$dest" ]; then echo "have $dest"; return; fi
  echo "fetch Ensembl $2 sequences of $1"
  curl -sfL --retry 5 -H 'Content-Type: text/x-fasta' \
    "https://rest.ensembl.org/sequence/id/$(curl -sfL --retry 5 "https://rest.ensembl.org/lookup/symbol/homo_sapiens/$1?content-type=application/json" | python3 -c 'import json,sys; print(json.load(sys.stdin)["id"])')?type=$2;multiple_sequences=1" \
    | sed "s/^>/>$1|/" > "$dest.part"
  mv "$dest.part" "$dest"
}
ens_seq ART1 cds "$OWN/seq/ART1_cds.fa"
for g in ART3 ART4 ART5 ART2P; do ens_seq "$g" cdna "$OWN/seq/${g}_cdna.fa"; done
UQ='(gene:ART1 OR gene:ART2 OR gene:ART2A OR gene:ART2B OR gene:ART3 OR gene:ART4 OR gene:ART5 OR gene:Art1 OR gene:Art2a OR gene:Art2b OR gene:Art3 OR gene:Art4 OR gene:Art5)'
for tax in 9606 10090; do
  get "https://rest.uniprot.org/uniprotkb/stream?format=fasta&query=$(python3 -c 'import sys,urllib.parse; print(urllib.parse.quote(sys.argv[1]))' "$UQ AND organism_id:$tax")" \
      "$OWN/seq/uniprot_art_$tax.fasta"
done
echo "done"
