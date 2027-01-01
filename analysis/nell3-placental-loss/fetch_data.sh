#!/usr/bin/env bash
# Download every public input used by analysis/nell3-placental-loss.
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/nell3-placental-loss/dl
# Run from the repository root. Files that already exist and are non-empty are skipped, so a second run downloads
# nothing. All inputs are public and need no login.
#
#   bash analysis/nell3-placental-loss/fetch_data.sh               # download what is missing (about 24 GB)
#   CHECK_ONLY=1 bash analysis/nell3-placental-loss/fetch_data.sh  # only check that the URLs answer
#
# Inputs
#   1. Twenty-two mammal genome assemblies (genomes.tsv): sixteen placental mammals from all four superorders, four
#      marsupials, and two monotremes. Human is the UCSC hg38 FASTA; the others are NCBI *_genomic.fna.gz files.
#   2. Seventy-six vertebrate proteomes (proteomes.tsv), *_protein.faa.gz from NCBI (RefSeq, except the humpback
#      whale, GCA_041834305.1, from GenBank).
#   3. Query proteins from NCBI Protein (queries.tsv): the opossum protein XP_007504908.2 (gene LOC103093635), its
#      Xenopus tropicalis ortholog XP_031760004.1 (annotated nell3), and human GAD2, APBB1IP, NELL1, and NELL2.
#   4. Pfam-A 38.0 profile HMMs (EBI), for the domain architecture of the query proteins.
#   5. Ensembl REST records (release current on the access date) for the human remnant ENSG00000284951 and its
#      flanking genes GAD2 and APBB1IP, and the Ensembl Compara human orthologue of zebrafish nell3
#      (ENSDARG00000096932) with a lookup of the gene it names (ENSG00000165973).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/nell3-placental-loss/dl"
A=analysis/nell3-placental-loss
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0
NCBI=https://ftp.ncbi.nlm.nih.gov/genomes/all

check() {
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --retry 10 --retry-delay 20 --retry-connrefused --retry-all-errors -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

ncbi_dir() {  # accession, assembly name -> FTP directory URL
  local acc="$1" name="$2"
  echo "$NCBI/${acc:0:3}/${acc:4:3}/${acc:7:3}/${acc:10:3}/${acc}_${name}"
}

# 1. genomes
while IFS=$'\t' read -r label species group acc name; do
  case "$label" in "#"*|"") continue ;; esac
  if [ "$acc" = "UCSC_hg38" ]; then
    get "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz" "$DL/genomes/$label.fna.gz"
  else
    get "$(ncbi_dir "$acc" "$name")/${acc}_${name}_genomic.fna.gz" "$DL/genomes/$label.fna.gz"
  fi
done < "$A/genomes.tsv"

# 2. proteomes
while IFS=$'\t' read -r label acc name clade; do
  case "$label" in "#"*|"") continue ;; esac
  get "$(ncbi_dir "$acc" "$name")/${acc}_${name}_protein.faa.gz" "$DL/proteomes/$label.faa.gz"
done < "$A/proteomes.tsv"

# 3. query proteins
while IFS=$'\t' read -r qname acc note; do
  case "$qname" in "#"*|"") continue ;; esac
  get "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&id=$acc&rettype=fasta&retmode=text" \
      "$DL/queries/$acc.fasta"
  [ "$CHECK_ONLY" = "1" ] || sleep 0.4
done < "$A/queries.tsv"

# 4. Pfam-A profile HMMs (kept uncompressed; hmmpress runs in step 01)
if [ "$CHECK_ONLY" = "1" ] || [ ! -s "$DL/pfam/Pfam-A.hmm" ]; then
  get "https://ftp.ebi.ac.uk/pub/databases/Pfam/releases/Pfam38.0/Pfam-A.hmm.gz" "$DL/pfam/Pfam-A.hmm.gz"
  [ "$CHECK_ONLY" = "1" ] || gunzip "$DL/pfam/Pfam-A.hmm.gz"
fi

# 5. Ensembl records
for id in ENSG00000284951 ENSG00000136750 ENSG00000077420 ENSG00000165973; do
  get "https://rest.ensembl.org/lookup/id/$id?content-type=application/json" "$DL/ensembl/$id.json"
done
get "https://rest.ensembl.org/homology/id/danio_rerio/ENSDARG00000096932?target_species=homo_sapiens;type=orthologues;format=condensed;content-type=application/json" \
    "$DL/ensembl/compara_zebrafish_nell3.json"

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "fetch_data.sh: done"
