#!/usr/bin/env bash
# Download every public input used by analysis/wild-mammal-knockouts/ubd_spiny.
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/wild-mammal-knockouts/ubd_spiny/dl
# Run from the repository root. Files that already exist and are non-empty are skipped, so a second run downloads
# nothing. All inputs are public and need no login.
#
#   bash analysis/wild-mammal-knockouts/ubd_spiny/fetch_data.sh               # download what is missing (about 12 GB)
#   CHECK_ONLY=1 bash analysis/wild-mammal-knockouts/ubd_spiny/fetch_data.sh  # only check that the URLs answer
#
# Inputs
#   1. Fifteen rodent genome assemblies from NCBI (assemblies.tsv): six spiny-mouse species (Acomys), five gerbils,
#      and four murines (mouse GRCm39, rat GRCr8, Mastomys coucha, Arvicanthis niloticus), as *_genomic.fna.gz.
#   2. RefSeq annotations (GFF3) of the two annotated spiny-mouse assemblies, A. russatus GCF_903995435.1 and
#      A. minous GCF_964271855.1, to read how NCBI models their Ubd loci.
#   3. Query proteins from UniProt (queries.tsv): mouse FAT10 (Ubd, P63072), human FAT10 (UBD, O15205), and mouse
#      GABA-B receptor 1 (Gabbr1, Q9WV18), the gene beside Ubd in mouse.
#      RefSeq proteins XP_051004342.1 (A. russatus Ubd model) and XP_084610070.1 (A. minous UBD model) from NCBI
#      E-utilities, and human ubiquitin-S27a (RPS27A, UniProt P62979) for comparison.
#   4. Mouse Ubd gene structure (Ensembl REST lookup, GRCm39) and the mouse Ubd region chr17:37,503,500-37,508,000
#      (Ensembl REST sequence, GRCm39, soft-masked).
#   5. TOGA gene-loss tables, human (hg38) reference (Kirilenko et al. 2023, Science): overview.table.tsv and, for
#      every assembly of every order, loss_summ_data.tsv.gz and the inactivating-mutation table
#      (geneInactivatingMutations.tsv.gz, or inact_mut_data.txt.gz for the assemblies that carry the newer name).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/wild-mammal-knockouts/ubd_spiny/dl"
A=analysis/wild-mammal-knockouts/ubd_spiny
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0
NCBI=https://ftp.ncbi.nlm.nih.gov/genomes/all
TOGA=https://genome.senckenberg.de/download/TOGA/human_hg38_reference
ENS=https://rest.ensembl.org
ORDERS="Afrotheria Carnivora Chiroptera Dermoptera Eulipotyphla Lagomorpha Metatheria Perissodactyla Pholidota Primates Prototheria Rodentia Ruminantia Scandentia Suina Tylopoda Whippomorpha Xenarthra"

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
  if ! curl -fsSL --retry 10 --retry-delay 20 --retry-connrefused --retry-all-errors -o "$dest.part" "$url"; then
    rm -f "$dest.part"; echo "fail $url" >&2; return 1
  fi
  mv "$dest.part" "$dest"
}

get_quiet() {  # like get, but a missing file (HTTP 404) is not retried, for the optional TOGA file name
  local url="$1" dest="$2"
  if [ -s "$dest" ]; then return 0; fi
  mkdir -p "$(dirname "$dest")"
  if ! curl -fsSL --retry 3 --retry-delay 5 -o "$dest.part" "$url" 2>/dev/null; then rm -f "$dest.part"; return 1; fi
  echo "get  $url -> $dest"
  mv "$dest.part" "$dest"
}

ncbi_dir() {  # accession, assembly name -> FTP directory URL
  local acc="$1" name="$2"
  echo "$NCBI/${acc:0:3}/${acc:4:3}/${acc:7:3}/${acc:10:3}/${acc}_${name}"
}

# 1. genomes
n=0
while IFS=$'\t' read -r label species group acc name note; do
  case "$label" in "#"*|"") continue ;; esac
  get "$(ncbi_dir "$acc" "$name")/${acc}_${name}_genomic.fna.gz" "$DL/genomes/$label.fna.gz"
  n=$((n + 1))
done < "$A/assemblies.tsv"
echo "genomes: $n"

# 2. RefSeq annotations of the two annotated spiny-mouse assemblies
get "$(ncbi_dir GCF_903995435.1 mAcoRus1.1)/GCF_903995435.1_mAcoRus1.1_genomic.gff.gz" "$DL/refseq/Aco_russatus.gff.gz"
get "$(ncbi_dir GCF_964271855.1 mAcoMin1.4)/GCF_964271855.1_mAcoMin1.4_genomic.gff.gz" "$DL/refseq/Aco_minous.gff.gz"

# 3. query proteins (UniProt canonical sequences)
while IFS=$'\t' read -r qname acc gene species; do
  case "$qname" in "#"*|"") continue ;; esac
  get "https://rest.uniprot.org/uniprotkb/$acc.fasta" "$DL/uniprot/$acc.fasta"
done < "$A/queries.tsv"

# 3b. RefSeq proteins of the two spiny-mouse models named Ubd/UBD (NCBI E-utilities), and human ubiquitin-S27a
#     (RPS27A, UniProt P62979) to compare them with
EU=https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi
for p in XP_051004342.1 XP_084610070.1; do
  get "$EU?db=protein&id=$p&rettype=fasta&retmode=text" "$DL/refseq_protein/$p.fasta"
done
get "https://rest.uniprot.org/uniprotkb/P62979.fasta" "$DL/uniprot/P62979.fasta"

# 4. mouse Ubd gene structure and region (Ensembl GRCm39)
get "$ENS/lookup/id/ENSMUSG00000035186?expand=1;content-type=application/json" "$DL/ensembl/Ubd_lookup.json"
get "$ENS/sequence/region/mouse/17:37503500..37508000:1?mask=soft;content-type=text/x-fasta" "$DL/ensembl/mm39_chr17_37503500_37508000.fa"

# 5. TOGA tables for every assembly
get "$TOGA/overview.table.tsv" "$DL/toga/overview.table.tsv"
if [ "$CHECK_ONLY" = "1" ]; then
  check "$TOGA/Rodentia/Acomys_russatus__golden_spiny_mouse__HLacoRus1/loss_summ_data.tsv.gz"
  check "$TOGA/Rodentia/Acomys_russatus__golden_spiny_mouse__HLacoRus1/geneInactivatingMutations.tsv.gz"
  check "$TOGA/Primates/Pan_troglodytes__chimpanzee__HLpanTroT/inact_mut_data.txt.gz"
else
  na=0
  for o in $ORDERS; do
    [ -s "$DL/toga/dirs_$o.txt" ] || curl -fsSL --retry 10 --retry-delay 20 "$TOGA/$o/" \
      | grep -o 'href="[^"?/][^"]*/"' | sed 's/href="//; s/\/"$//' | sort -u > "$DL/toga/dirs_$o.txt"
    while read -r dir; do
      [ -n "$dir" ] || continue
      d="$DL/toga/$o/$dir"
      get "$TOGA/$o/$dir/loss_summ_data.tsv.gz" "$d/loss_summ_data.tsv.gz"
      if [ ! -s "$d/geneInactivatingMutations.tsv.gz" ] && [ ! -s "$d/inact_mut_data.txt.gz" ]; then
        get_quiet "$TOGA/$o/$dir/geneInactivatingMutations.tsv.gz" "$d/geneInactivatingMutations.tsv.gz" \
          || get "$TOGA/$o/$dir/inact_mut_data.txt.gz" "$d/inact_mut_data.txt.gz"
      fi
      na=$((na + 1))
    done < "$DL/toga/dirs_$o.txt"
  done
  echo "TOGA assemblies: $na"
fi

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "fetch_data.sh: done"
