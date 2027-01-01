#!/usr/bin/env bash
# Download every public input used by analysis/compara-mouse-gaps.
#
# Destination: DL = ${BB_DATA:-data}/compara-mouse-gaps. Run from the repository root. Files that already exist and
# are non-empty are kept. All inputs are open access (about 350 MB).
#
#   bash analysis/compara-mouse-gaps/fetch_data.sh                # download what is missing
#   CHECK_ONLY=1 bash analysis/compara-mouse-gaps/fetch_data.sh   # only check that every URL answers
#
#   biomart/  Ensembl BioMart human-mouse homology tables for releases 113-116 (archive sites), protein-coding genes
#   compara/  Ensembl Compara 116 protein homology dumps for human and mouse (FTP)
#   pep/      Ensembl 116 human and mouse protein FASTA
#   newplat/  new Ensembl platform human homology file (2026_07_13)
#   hgnc/     HGNC complete set (copy of December 18, 2026)
#   mgi/      MGI HOM_MouseHumanSequence (December 21, 2026), MRK_ENSEMBL, MGI_GenePheno, VOC_MammalianPhenotype
#   hcop/     HGNC HCOP human-mouse fifteen-column file (copy of December 26, 2026)
#   ncbi/     NCBI gene_orthologs rows for human-mouse pairs (copy of December 26, 2026)
#   refseq/   seven RefSeq mouse proteins used where Ensembl has no protein for the partner gene
#   gencc/    GenCC submissions; oncokb/ OncoKB cancer gene list
#   rest/     cached JSON answers of the Ensembl REST API (release 116); answers missing here are fetched on demand
#             by the analysis scripts from rest.ensembl.org, which stop with an error if it no longer serves release 116
#
# Local copies: if TC_DATA (and REST_CACHE, a folder of cached REST answers) point at folders that hold the same
# public files, files are linked or copied instead of downloaded. HGNC, MGI, HCOP, GenCC, and OncoKB publish only their
# current versions; the analysis used copies from December 18-26, 2026.
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/compara-mouse-gaps"
CHECK_ONLY="${CHECK_ONLY:-0}"
TC_DATA="${TC_DATA:-/nonexistent}"
EXAMINED="${EXAMINED_DATA:-/nonexistent}"   # folder with BioMart, HCOP, NCBI, and new-platform downloads
REST_CACHE="${REST_CACHE:-/nonexistent}"
mkdir -p "$DL"

get() {  # get URL DEST [LOCAL_COPY]
  local url="$1" dest="$2" local_copy="${3:-}"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2 ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then return 0; fi
  mkdir -p "$(dirname "$dest")"
  if [ -n "$local_copy" ] && [ -s "$local_copy" ]; then
    ln -s "$(readlink -f "$local_copy")" "$dest"; return 0
  fi
  echo "get  $url -> $dest"
  curl -fsSL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}
getgz() {  # getgz URL DEST.gz [LOCAL_COPY]: gzip an uncompressed download
  local url="$1" dest="$2" local_copy="${3:-}"
  if [ "$CHECK_ONLY" = "1" ]; then get "$url" "$dest"; return 0; fi
  if [ -s "$dest" ]; then return 0; fi
  mkdir -p "$(dirname "$dest")"
  if [ -n "$local_copy" ] && [ -s "$local_copy" ]; then ln -s "$(readlink -f "$local_copy")" "$dest"; return 0; fi
  curl -fsSL --retry 3 "$url" | gzip -n > "$dest.part"; mv "$dest.part" "$dest"
}

# ---------------------------------------------------------------- Ensembl BioMart archives, releases 113-116
Q='<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query><Query virtualSchemaName="default" formatter="TSV" header="1" uniqueRows="1" completionStamp="1" datasetConfigVersion="0.6"><Dataset name="hsapiens_gene_ensembl" interface="default"><Filter name="biotype" value="protein_coding"/><Attribute name="ensembl_gene_id"/><Attribute name="external_gene_name"/><Attribute name="mmusculus_homolog_ensembl_gene"/><Attribute name="mmusculus_homolog_associated_gene_name"/><Attribute name="mmusculus_homolog_orthology_type"/><Attribute name="mmusculus_homolog_perc_id"/></Dataset></Query>'
for pair in 116:jun2026 115:sep2025 114:may2025 113:oct2024; do
  rel=${pair%%:*}; host=https://${pair##*:}.archive.ensembl.org
  dest="$DL/biomart/bm_human_mouse_ens$rel.tsv"
  if [ "$CHECK_ONLY" = "1" ]; then get "$host/biomart/martservice?type=version" "$dest"; continue; fi
  [ -s "$dest" ] && continue
  mkdir -p "$DL/biomart"
  if [ -s "$EXAMINED/bm_human_mouse_ens$rel.tsv" ]; then ln -s "$(readlink -f "$EXAMINED/bm_human_mouse_ens$rel.tsv")" "$dest"; continue; fi
  curl -s -m 1500 -L "$host/biomart/martservice" --data-urlencode "query=$Q" -o "$dest.part"
  tail -1 "$dest.part" | grep -q '\[success\]' || { echo "BioMart $rel incomplete" >&2; exit 1; }
  grep -v '\[success\]' "$dest.part" > "$dest"; rm "$dest.part"
done

# ---------------------------------------------------------------- Ensembl 116 Compara dumps and proteins
E=https://ftp.ensembl.org/pub/release-116
CP="Compara.116.protein_default.homologies.tsv.gz"
get "$E/tsv/ensembl-compara/homologies/homo_sapiens/$CP" "$DL/compara/human_$CP" "$TC_DATA/ensembl_compara_116_human/raw/$CP"
get "$E/tsv/ensembl-compara/homologies/mus_musculus/$CP" "$DL/compara/mouse_$CP" "$TC_DATA/ensembl_compara_116_mouse/raw/$CP"
PEP="$TC_DATA/ensembl_116_pep_core_models"
get "$E/fasta/homo_sapiens/pep/Homo_sapiens.GRCh38.pep.all.fa.gz" "$DL/pep/Homo_sapiens.GRCh38.pep.all.fa.gz" "$PEP/Homo_sapiens.GRCh38.pep.all.fa.gz"
get "$E/fasta/mus_musculus/pep/Mus_musculus.GRCm39.pep.all.fa.gz" "$DL/pep/Mus_musculus.GRCm39.pep.all.fa.gz" "$PEP/Mus_musculus.GRCm39.pep.all.fa.gz"

# ---------------------------------------------------------------- new Ensembl platform (human homology, 2026_07_13)
get https://ftp.ebi.ac.uk/pub/ensemblorganisms/GCA/000/001/405/29/ensembl/2026_04/homology/2026_07_13/homology.tsv.gz \
    "$DL/newplat/homology.tsv.gz" "$EXAMINED/newens/homology.tsv.gz"

# ---------------------------------------------------------------- HGNC, MGI, HCOP, NCBI
getgz https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt "$DL/hgnc/hgnc_complete_set.txt.gz" "$TC_DATA/hgnc_20261218/hgnc_complete_set.txt.gz"
MG=https://www.informatics.jax.org/downloads/reports
getgz $MG/HOM_MouseHumanSequence.rpt "$DL/mgi/HOM_MouseHumanSequence.rpt.gz" "$TC_DATA/mgi_hom_20261221/HOM_MouseHumanSequence.rpt.gz"
getgz $MG/MRK_ENSEMBL.rpt "$DL/mgi/MRK_ENSEMBL.rpt.gz"
getgz $MG/MGI_GenePheno.rpt "$DL/mgi/MGI_GenePheno.rpt.gz" "$TC_DATA/mgi_pheno_20261224/raw/MGI_GenePheno.rpt.gz"
getgz $MG/VOC_MammalianPhenotype.rpt "$DL/mgi/VOC_MammalianPhenotype.rpt.gz" "$TC_DATA/mgi_pheno_20261224/raw/VOC_MammalianPhenotype.rpt.gz"
get https://storage.googleapis.com/public-download-files/hcop/human_mouse_hcop_fifteen_column.txt.gz "$DL/hcop/human_mouse_hcop_fifteen_column.txt.gz" "$EXAMINED/hcop_human_mouse_15col.txt.gz"
if [ "$CHECK_ONLY" = "1" ]; then
  get https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene_orthologs.gz "$DL/ncbi/gene_orthologs.gz"
elif [ ! -s "$DL/ncbi/ncbi_orthologs_9606_10090.tsv" ]; then
  mkdir -p "$DL/ncbi"
  if [ -s "$EXAMINED/ncbi_orthologs_9606_10090.tsv" ]; then
    ln -s "$(readlink -f "$EXAMINED/ncbi_orthologs_9606_10090.tsv")" "$DL/ncbi/ncbi_orthologs_9606_10090.tsv"
  else
    curl -fsSL --retry 3 https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene_orthologs.gz | zcat \
      | awk -F'\t' 'NR==1 || ($1==9606 && $4==10090) || ($1==10090 && $4==9606)' > "$DL/ncbi/ncbi_orthologs_9606_10090.tsv"
  fi
fi

# ---------------------------------------------------------------- RefSeq proteins for partners without an Ensembl protein
if [ "$CHECK_ONLY" != "1" ] && [ ! -s "$DL/refseq/refseq_fallback.faa" ]; then
  mkdir -p "$DL/refseq"
  curl -fsSL --retry 3 "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&rettype=fasta&retmode=text&id=NP_035645.1,NP_001025464.1,XP_006498577.1,NP_620097.1,NP_001357862.1,NP_766114.1,XP_036017632.1" > "$DL/refseq/refseq_fallback.faa.part"
  mv "$DL/refseq/refseq_fallback.faa.part" "$DL/refseq/refseq_fallback.faa"
fi

# ---------------------------------------------------------------- GenCC and OncoKB gene lists
get https://search.thegencc.org/download/action/submissions-export-tsv "$DL/gencc/gencc_submissions.tsv" "$TC_DATA/gencc_20261220/gencc_submissions.tsv"
get https://www.oncokb.org/api/v1/utils/cancerGeneList.txt "$DL/oncokb/cancerGeneList.tsv" "$TC_DATA/oncokb_cancer_genes_20261226/cancerGeneList.tsv"

# ---------------------------------------------------------------- cached Ensembl REST answers (release 116)
if [ "$CHECK_ONLY" = "1" ]; then
  get "https://rest.ensembl.org/info/data/?content-type=application/json" "$DL/rest/info.json"
elif [ ! -d "$DL/rest" ] || [ -z "$(ls -A "$DL/rest" 2>/dev/null)" ]; then
  mkdir -p "$DL/rest"
  if [ -d "$REST_CACHE" ]; then cp "$REST_CACHE"/*.json "$DL/rest/"; fi
fi
echo "fetch_data.sh: inputs present in $DL"
