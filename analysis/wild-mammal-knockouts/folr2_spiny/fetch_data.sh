#!/usr/bin/env bash
# Download every public input used by analysis/wild-mammal-knockouts/folr2_spiny.
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/wild-mammal-knockouts/folr2_spiny/dl
# Run from the repository root. Files that already exist and are non-empty are skipped, so a second run downloads
# nothing. All inputs are public and need no login.
#
#   bash analysis/wild-mammal-knockouts/folr2_spiny/fetch_data.sh               # download what is missing (about 11 GB)
#   CHECK_ONLY=1 bash analysis/wild-mammal-knockouts/folr2_spiny/fetch_data.sh  # only check that the URLs answer
#
# Inputs
#   1. Fifteen rodent genome assemblies from NCBI (assemblies.tsv): six spiny-mouse species (Acomys), five gerbils,
#      and four murines (mouse GRCm39, rat GRCr8, Mastomys coucha, Arvicanthis niloticus), as *_genomic.fna.gz.
#   2. RefSeq annotations (GFF3) of the two annotated spiny-mouse assemblies, A. russatus GCF_903995435.1 and
#      A. minous GCF_964271855.1, to read how NCBI annotated the FOLR2, ITGAX, and SELP loci.
#   3. Query proteins from UniProt (queries.tsv): mouse folate receptors (Folr1, Folr2, Izumo1r), the four leukocyte
#      integrin alpha chains (Itgax, Itgam, Itgad, Itgal), and the three selectins, plus human FOLR2, FOLR1, ITGAX,
#      and SELP.
#   4. TOGA gene-loss tables, human (hg38) reference (Kirilenko et al. 2023, Science): overview.table.tsv and, for
#      every Muroidea assembly in it, loss_summ_data.tsv.gz and orthologsClassification.tsv.gz.
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/wild-mammal-knockouts/folr2_spiny/dl"
A=analysis/wild-mammal-knockouts/folr2_spiny
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0
NCBI=https://ftp.ncbi.nlm.nih.gov/genomes/all
TOGA=https://genome.senckenberg.de/download/TOGA/human_hg38_reference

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
n=0
while IFS=$'\t' read -r label species group acc name note; do
  case "$label" in "#"*|"") continue ;; esac
  d=$(ncbi_dir "$acc" "$name")
  get "$d/${acc}_${name}_genomic.fna.gz" "$DL/genomes/$label.fna.gz"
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

# 4. TOGA tables (Muroidea assemblies listed in the overview table)
get "$TOGA/overview.table.tsv" "$DL/toga/overview.table.tsv"
if [ "$CHECK_ONLY" = "1" ]; then
  check "$TOGA/Rodentia/Acomys_russatus__golden_spiny_mouse__HLacoRus1/loss_summ_data.tsv.gz"
else
  [ -s "$DL/toga/rodentia_dirs.txt" ] || curl -fsSL --retry 10 --retry-delay 20 "$TOGA/Rodentia/" \
    | grep -o 'href="[^"?/][^"]*/"' | sed 's/href="//; s/\/"$//' | sort -u > "$DL/toga/rodentia_dirs.txt"
  "${BB_PYTHON:-python3}" - "$DL/toga" <<'EOF' > "$DL/toga/muroidea_dirs.txt"
import csv, sys
d = sys.argv[1]
asm = set()
with open(f"{d}/overview.table.tsv") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        if "Muroidea" in (r["Taxonomic Lineage"] or ""):
            asm.add(r["Assembly name"])
dirs = [x.strip() for x in open(f"{d}/rodentia_dirs.txt") if x.strip().split("__")[-1] in asm]
if len(dirs) != len(asm):
    sys.exit(f"Muroidea assemblies in overview: {len(asm)}, directories found: {len(dirs)}")
print("\n".join(sorted(dirs)))
EOF
  while read -r dir; do
    for f in loss_summ_data.tsv.gz orthologsClassification.tsv.gz; do
      get "$TOGA/Rodentia/$dir/$f" "$DL/toga/Rodentia/$dir/$f"
    done
  done < "$DL/toga/muroidea_dirs.txt"
  echo "TOGA Muroidea assemblies: $(wc -l < "$DL/toga/muroidea_dirs.txt")"
fi

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "fetch_data.sh: done"
