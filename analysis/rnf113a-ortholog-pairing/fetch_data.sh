#!/usr/bin/env bash
# Download every public input used by analysis/rnf113a-ortholog-pairing.
#
# Destination: DL = ${BB_DATA:-data}/rnf113a-ortholog-pairing, plus the shared PUBLIC folder for GENCODE. Run from the
# repository root. Files that already exist and are non-empty are kept. All inputs are open access.
#
#   bash analysis/rnf113a-ortholog-pairing/fetch_data.sh                # download what is missing (about 1.4 GB)
#   CHECK_ONLY=1 bash analysis/rnf113a-ortholog-pairing/fetch_data.sh   # only check that every URL answers
#
#   depmap/    DepMap Public 24Q4 (figshare 27993248): CRISPR gene effect and dependency, inferred common essentials,
#              common essential and nonessential control genes
#   sanger/    Sanger Project Score essentiality matrices (Behan et al. 2019)
#   orcs/      BioGRID ORCS 2.0.19 mouse screens (tarball; the screens used are read by 03_screens.py)
#   mgi/       MGI HOM_MouseHumanSequence.rpt (mouse-human homology classes, with GRCh38 and GRCm39 coordinates)
#   ensembl/   human-mouse orthologues from BioMart for Ensembl releases 113 (October 2024), 114 (May 2025),
#              115 (September 2025), and 116 (June 2026); the Ensembl Compara 116 mouse-centred homology dump, which
#              carries gene-order and whole-genome-alignment scores; the new Ensembl platform's human homology file
#              (release 2026_04, homology dump of July 13, 2026)
#   alliance/  Alliance of Genome Resources combined orthology, human-to-mouse rows
#   hcop/      HGNC HCOP human-mouse 15-column file
#   ncbi/      NCBI Gene gene_orthologs, human-mouse rows
#   seq/       Ensembl CDS of mouse Rnf113a1 (ENSMUST00000046433) and Rnf113a2 (ENSMUST00000183146)
#   PUBLIC/raw/gencode_v44_annotation.gtf.gz   GENCODE v44 gene annotation (shared public folder)
#
# The Alliance, HCOP, NCBI, MGI, and Ensembl REST files are replaced at each release of those resources; the analysis
# used the copies of December 21 (MGI) and December 26, 2026 (the others).
#
# Local copies: if TC_DATA points at a folder holding the DepMap, Sanger, ORCS, MGI, and Compara files in the layout
# below, or ORTHO_CACHE at a folder holding the BioMart, Alliance, HCOP, NCBI, and new-platform files under the names
# below, or SEQ_CACHE at a folder holding the two CDS files, those are linked instead of downloaded.
set -euo pipefail

DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/rnf113a-ortholog-pairing"
CHECK_ONLY="${CHECK_ONLY:-0}"
TC_DATA="${TC_DATA:-/nonexistent}"
OC="${ORTHO_CACHE:-/nonexistent}"
SC="${SEQ_CACHE:-/nonexistent}"
mkdir -p "$DL"

get() {  # get URL DEST [LOCAL_COPY [EXPECTED_BYTES]]
  local url="$1" dest="$2" local_copy="${3:-}" bytes="${4:-}"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2 ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then return 0; fi
  mkdir -p "$(dirname "$dest")"
  if [ -n "$local_copy" ] && [ -s "$local_copy" ]; then
    if [ -z "$bytes" ] || [ "$(stat -L -c %s "$local_copy")" = "$bytes" ]; then
      ln -s "$(readlink -f "$local_copy")" "$dest"
      return 0
    fi
    echo "local copy $local_copy has an unexpected size; downloading instead" >&2
  fi
  echo "get  $url -> $dest"
  curl -fsSL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  if [ -n "$bytes" ] && [ "$(stat -c %s "$dest.part")" != "$bytes" ]; then
    echo "size mismatch for $url" >&2; exit 1
  fi
  mv "$dest.part" "$dest"
}

link_or() {  # link_or DEST LOCAL_COPY : link a local copy if present; returns 1 if the caller must build DEST
  local dest="$1" local_copy="$2"
  if [ -s "$dest" ]; then return 0; fi
  mkdir -p "$(dirname "$dest")"
  if [ -s "$local_copy" ]; then ln -s "$(readlink -f "$local_copy")" "$dest"; return 0; fi
  return 1
}

# ---------------------------------------------------------------- DepMap Public 24Q4 (figshare 27993248)
FS=https://ndownloader.figshare.com/files
DM="$TC_DATA/depmap_24Q4/raw"
get $FS/51063560 "$DL/depmap/AchillesCommonEssentialControls.csv" "$DM/AchillesCommonEssentialControls.csv" 17015
get $FS/51063566 "$DL/depmap/AchillesNonessentialControls.csv"    "$DM/AchillesNonessentialControls.csv" 11490
get $FS/51064631 "$DL/depmap/CRISPRGeneDependency.csv"            "$DM/CRISPRGeneDependency.csv" 421115594
get $FS/51064667 "$DL/depmap/CRISPRGeneEffect.csv"                "$DM/CRISPRGeneEffect.csv" 428678699
get $FS/51064916 "$DL/depmap/CRISPRInferredCommonEssentials.csv"  "$DM/CRISPRInferredCommonEssentials.csv" 20795

# ---------------------------------------------------------------- Sanger Project Score (Behan et al. 2019)
SP="$TC_DATA/sanger_projectscore_2019/raw/EssentialityMatrices"
if [ "$CHECK_ONLY" = "1" ]; then
  get https://cog.sanger.ac.uk/cmp/download/essentiality_matrices.zip "$DL/sanger/essentiality_matrices.zip"
elif [ ! -s "$DL/sanger/04_binaryDepScores.tsv" ] || [ ! -s "$DL/sanger/02a_BayesianFactors.tsv" ]; then
  mkdir -p "$DL/sanger"
  if [ -s "$SP/04_binaryDepScores.tsv" ] && [ -s "$SP/02a_BayesianFactors.tsv" ]; then
    ln -sf "$(readlink -f "$SP/04_binaryDepScores.tsv")" "$DL/sanger/04_binaryDepScores.tsv"
    ln -sf "$(readlink -f "$SP/02a_BayesianFactors.tsv")" "$DL/sanger/02a_BayesianFactors.tsv"
  else
    get https://cog.sanger.ac.uk/cmp/download/essentiality_matrices.zip "$DL/sanger/essentiality_matrices.zip"
    (cd "$DL/sanger" && unzip -o -j essentiality_matrices.zip '*04_binaryDepScores.tsv' '*02a_BayesianFactors.tsv')
  fi
fi

# ---------------------------------------------------------------- BioGRID ORCS 2.0.19 (mouse) and MGI homology
get https://downloads.thebiogrid.org/Download/BioGRID-ORCS/Release-Archive/BIOGRID-ORCS-2.0.19/BIOGRID-ORCS-ALL-mus_musculus-2.0.19.screens.tar.gz \
    "$DL/orcs/BIOGRID-ORCS-ALL-mus_musculus-2.0.19.screens.tar.gz" "$TC_DATA/biogrid_orcs_2.0.19/BIOGRID-ORCS-ALL-mus_musculus-2.0.19.screens.tar.gz" 66905546
MGI_URL=https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt
if [ "$CHECK_ONLY" = "1" ]; then
  get $MGI_URL "$DL/mgi/HOM_MouseHumanSequence.rpt.gz"
elif ! link_or "$DL/mgi/HOM_MouseHumanSequence.rpt.gz" "$TC_DATA/mgi_hom_20261221/HOM_MouseHumanSequence.rpt.gz"; then
  curl -fsSL --retry 3 $MGI_URL | gzip -n > "$DL/mgi/HOM_MouseHumanSequence.rpt.gz"
fi

# ---------------------------------------------------------------- Ensembl
# BioMart: human protein-coding genes with their mouse homologues, orthology type, and percent identity.
Q='<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query><Query virtualSchemaName="default" formatter="TSV" header="1" uniqueRows="1" completionStamp="1" datasetConfigVersion="0.6"><Dataset name="hsapiens_gene_ensembl" interface="default"><Filter name="biotype" value="protein_coding"/><Attribute name="ensembl_gene_id"/><Attribute name="external_gene_name"/><Attribute name="mmusculus_homolog_ensembl_gene"/><Attribute name="mmusculus_homolog_associated_gene_name"/><Attribute name="mmusculus_homolog_orthology_type"/><Attribute name="mmusculus_homolog_perc_id"/></Dataset></Query>'
for pair in 113:oct2024 114:may2025 115:sep2025 116:jun2026; do
  rel=${pair%%:*}; host=https://${pair##*:}.archive.ensembl.org
  dest="$DL/ensembl/biomart_human_mouse_ens$rel.tsv"
  if [ "$CHECK_ONLY" = "1" ]; then get "$host/biomart/martservice" "$dest"; continue; fi
  if link_or "$dest" "$OC/bm_human_mouse_ens$rel.tsv"; then continue; fi
  curl -fsSL -m 1500 --retry 3 "$host/biomart/martservice" --data-urlencode "query=$Q" -o "$dest.part"
  if ! tail -1 "$dest.part" | grep -q '\[success\]'; then echo "BioMart $rel incomplete" >&2; exit 1; fi
  grep -v '\[success\]' "$dest.part" > "$dest"; rm "$dest.part"
done
get https://ftp.ensembl.org/pub/release-116/tsv/ensembl-compara/homologies/mus_musculus/Compara.116.protein_default.homologies.tsv.gz \
    "$DL/ensembl/Compara.116.mus_musculus.protein_default.homologies.tsv.gz" \
    "$TC_DATA/ensembl_compara_116_mouse/raw/Compara.116.protein_default.homologies.tsv.gz" 111917367
get https://ftp.ebi.ac.uk/pub/ensemblorganisms/GCA/000/001/405/29/ensembl/2026_04/homology/2026_07_13/homology.tsv.gz \
    "$DL/ensembl/new_platform_human_homology.tsv.gz" "$OC/newens/homology.tsv.gz" 7179667

# ---------------------------------------------------------------- Alliance, HCOP, NCBI
AL_URL=https://fms.alliancegenome.org/download/ORTHOLOGY-ALLIANCE_COMBINED.tsv.gz
if [ "$CHECK_ONLY" = "1" ]; then
  get $AL_URL "$DL/alliance/alliance_human_mouse.tsv"
elif ! link_or "$DL/alliance/alliance_human_mouse.tsv" "$OC/alliance_human_mouse.tsv"; then
  curl -fsSL --retry 3 $AL_URL | gunzip | awk -F'\t' '/^#/ {next} !h {print; h=1; next}
      $3 == "NCBITaxon:9606" && $7 == "NCBITaxon:10090"' > "$DL/alliance/alliance_human_mouse.tsv"
fi
get https://storage.googleapis.com/public-download-files/hcop/human_mouse_hcop_fifteen_column.txt.gz \
    "$DL/hcop/human_mouse_hcop_fifteen_column.txt.gz" "$OC/hcop_human_mouse_15col.txt.gz" 3454647
NCBI_URL=https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene_orthologs.gz
if [ "$CHECK_ONLY" = "1" ]; then
  get $NCBI_URL "$DL/ncbi/gene_orthologs_9606_10090.tsv"
elif ! link_or "$DL/ncbi/gene_orthologs_9606_10090.tsv" "$OC/ncbi_orthologs_9606_10090.tsv"; then
  curl -fsSL --retry 3 $NCBI_URL | gunzip | awk -F'\t' 'NR == 1 || ($1 == 9606 && $4 == 10090) || ($1 == 10090 && $4 == 9606)' \
    > "$DL/ncbi/gene_orthologs_9606_10090.tsv"
fi

# ---------------------------------------------------------------- CDS of the two mouse copies (Ensembl REST)
REST=https://rest.ensembl.org/sequence/id
get "$REST/ENSMUST00000046433?type=cds;content-type=text/x-fasta" "$DL/seq/Rnf113a1_cds.fa" "$SC/ENSMUSG00000036537_cds.fa"
get "$REST/ENSMUST00000183146?type=cds;content-type=text/x-fasta" "$DL/seq/Rnf113a2_cds.fa" "$SC/ENSMUSG00000098134_cds.fa"
# ---------------------------------------------------------------- GENCODE v44
get https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz \
    "$PUB/raw/gencode_v44_annotation.gtf.gz"
echo "fetch_data.sh: inputs present in $DL"
