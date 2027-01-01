#!/usr/bin/env bash
# Download every public input of analysis/wild-mammal-knockouts/map3k15_camelids. Run from the repository root:
#   bash analysis/wild-mammal-knockouts/map3k15_camelids/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/wild-mammal-knockouts/map3k15_camelids/fetch_data.sh   # only check that the URLs answer
# Files land under ${BB_DATA:-data}/wild-mammal-knockouts/map3k15_camelids/. Existing files (or links placed there earlier) are kept,
# so a second run downloads nothing. All inputs are open access.
#
# Inputs
#   1. TOGA gene-loss tables, human (hg38) reference (Kirilenko et al. 2023, Science), from
#      https://genome.senckenberg.de/download/TOGA/human_hg38_reference/ : overview.table.tsv; loss_summ_data.tsv.gz
#      (gene, transcript, and projection status calls) for each of the 681 assemblies in toga_assemblies.tsv; and
#      geneInactivatingMutations.tsv.gz for the 11 camelid (Tylopoda) assemblies. Set TOGA_MIRROR to a local copy of
#      the server's tree (<order>/<assembly>/...) to link files instead of downloading them (about 1.1 GB).
#   2. Open Targets Platform 26.12 gene-burden evidence and disease table (parquet), from
#      https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output/ . Set OT_MIRROR to a local copy.
#   3. Fourteen genome regions (regions.tsv) and three query proteins (queries.tsv) from NCBI E-utilities and UniProt,
#      by 00_fetch_inputs.py.
#   checksums.md5 lists the MD5 of every file above as used for the page; the script checks them at the end.
set -euo pipefail
A=analysis/wild-mammal-knockouts/map3k15_camelids
DATA="${BB_DATA:-data}"
OWN="$DATA/wild-mammal-knockouts/map3k15_camelids"
PY="${BB_PYTHON:-python3}"
CHECK_ONLY="${CHECK_ONLY:-0}"
TOGA=https://genome.senckenberg.de/download/TOGA/human_hg38_reference
OT=https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output
TOGA_MIRROR="${TOGA_MIRROR:-}"
OT_MIRROR="${OT_MIRROR:-}"
FAILED=0
mkdir -p "$OWN/toga" "$OWN/ot" data/logs

check() {
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

get() {  # get URL DEST [MIRROR_FILE]
  local url="$1" dest="$2" mirror="${3:-}"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then return 0; fi
  mkdir -p "$(dirname "$dest")"
  if [ -n "$mirror" ] && [ -s "$mirror" ]; then ln -s "$mirror" "$dest"; return 0; fi
  echo "get  $url -> $dest"
  curl -fsSL --retry 10 --retry-delay 20 --retry-connrefused -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# 1. TOGA
get "$TOGA/overview.table.tsv" "$OWN/toga/overview.table.tsv" "${TOGA_MIRROR:+$TOGA_MIRROR/overview.table.tsv}"
n=0
while IFS=$'\t' read -r order dir; do
  case "$order" in order|"#"*|"") continue ;; esac
  if [ "$CHECK_ONLY" = "1" ] && [ "$n" -ge 3 ]; then n=$((n + 1)); continue; fi   # spot-check a few URLs only
  get "$TOGA/$order/$dir/loss_summ_data.tsv.gz" "$OWN/toga/$order/$dir/loss_summ_data.tsv.gz" "${TOGA_MIRROR:+$TOGA_MIRROR/$order/$dir/loss_summ_data.tsv.gz}"
  case "$order" in Tylopoda)
    get "$TOGA/$order/$dir/geneInactivatingMutations.tsv.gz" "$OWN/toga/$order/$dir/geneInactivatingMutations.tsv.gz" \
        "${TOGA_MIRROR:+$TOGA_MIRROR/$order/$dir/geneInactivatingMutations.tsv.gz}" ;;
  esac
  n=$((n + 1))
done < "$A/toga_assemblies.tsv"
echo "TOGA assemblies: $n"

# 2. Open Targets 26.12
for t in evidence_gene_burden disease; do
  get "$OT/$t/00000000.parquet" "$OWN/ot/$t.parquet" "${OT_MIRROR:+$OT_MIRROR/$t/00000000.parquet}"
done

# 3. genome regions and query proteins
if [ "$CHECK_ONLY" = "1" ]; then
  check "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/einfo.fcgi"
  check "https://rest.uniprot.org/uniprotkb/Q6ZN16.fasta"
else
  $PY $A/00_fetch_inputs.py
fi

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi

# 4. the files used for the page, by MD5 (the TOGA server copy is unversioned)
if [ "$CHECK_ONLY" != "1" ]; then
  SUMS="$(pwd)/$A/checksums.md5"
  if ! (cd "$OWN" && md5sum --quiet -c "$SUMS"); then
    echo "checksum mismatch: an input under $OWN differs from the copy used for the page" >&2
    exit 1
  fi
fi
echo "fetch_data.sh: done"
