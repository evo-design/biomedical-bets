#!/usr/bin/env bash
# Download every public input used by analysis/tp53-h214q.
#
# Destination: DL = ${BB_DATA:-data}/tp53-h214q. Run from the repository root. Files that already exist and are
# non-empty are kept. All inputs are open access.
#
#   bash analysis/tp53-h214q/fetch_data.sh                # download what is missing (about 10 MB)
#   CHECK_ONLY=1 bash analysis/tp53-h214q/fetch_data.sh   # only check that every URL answers
#
# Local copies are linked instead of downloaded when they have the expected size:
#   MAVEDB_CACHE    a directory with scores_<urn>.csv files as served by api.mavedb.org
#   ORTH_ZIP_CACHE  the NCBI Datasets gene package (protein FASTA) of the 669 TP53 orthologs in ortholog_genes.tsv
#   SEQ_CACHE       a directory with the five genomic segments (human, ferret, badger, lutra, seaotter .fna) and extra.faa
#   CLINVAR_CACHE   the ClinVar VCV XML of variation 140943 (version 75)
#   HOTSPOTS_CACHE  cancerhotspots.org hotspots_v2.xls
#
# Inputs
#   1. MaveDB score sets (api.mavedb.org, as served on December 26, 2026):
#        urn:mavedb:00000068-b-1  Giacomelli et al. 2018, p53-null cells with nutlin-3 (loss of function)
#        urn:mavedb:00000068-a-1  Giacomelli et al. 2018, p53 wild-type cells with nutlin-3 (dominant negative)
#        urn:mavedb:00000068-c-1  Giacomelli et al. 2018, p53-null cells with etoposide
#        urn:mavedb:00001235-a-1  Boettcher et al. 2019, K562 reporter cells with nutlin-3a
#        urn:mavedb:00001234-0-1  median yeast transactivation (Kato et al. 2003), as deposited with Fortuno et al. 2021
#        urn:mavedb:00001213-a-1  Funk et al. 2025, deep CRISPR mutagenesis of exons 5-8 at the endogenous locus (HCT116)
#        urn:mavedb:00001277-a-1  Funk et al. 2025, the same screen as deposited with the paper
#   2. NCBI Datasets gene package (protein FASTA and gene report) for the 669 NCBI TP53 orthologs listed in
#      ortholog_genes.tsv (the NCBI ortholog set of human GeneID 7157 on December 26, 2026), and the NCBI Datasets
#      taxonomy reports of their species.
#      ortholog_genes.tsv holds reports[].gene.gene_id and reports[].gene.tax_id, in the order returned, from the NCBI
#      Datasets v2 ortholog query, which returned the same 669 gene and tax IDs on December 26 and 28, 2026:
#        curl -s 'https://api.ncbi.nlm.nih.gov/datasets/v2/gene/id/7157/orthologs?page_size=1000'
#   3. NCBI nucleotide segments spanning TP53 in GRCh38 (NC_000017.11:7668421-7687490), ferret (NW_025421447.1:
#      7067473-7081670), European badger (NC_060083.1:9380705-9394871), Eurasian otter (NC_062293.1:58847605-58860693),
#      and sea otter (NW_019154166.1:2350326-2363410); proteins CAD10682.1 (opossum p53 cDNA), NP_003713.3 (human p63),
#      and NP_005418.1 (human p73).
#   4. ClinVar VCV000140943.75 (NM_000546.6(TP53):c.642T>G, p.His214Gln), XML.
#   5. cancerhotspots.org v2 (Chang et al. 2018), hotspots_v2.xls.
set -euo pipefail

A=analysis/tp53-h214q
DATA="${BB_DATA:-data}"
DL="$DATA/tp53-h214q"
CHECK_ONLY="${CHECK_ONLY:-0}"
MAVEDB_CACHE="${MAVEDB_CACHE:-}"
ORTH_ZIP_CACHE="${ORTH_ZIP_CACHE:-}"
SEQ_CACHE="${SEQ_CACHE:-}"
CLINVAR_CACHE="${CLINVAR_CACHE:-}"
HOTSPOTS_CACHE="${HOTSPOTS_CACHE:-}"
FAILED=0
mkdir -p "$DL"

link_or_check() {  # link_or_check DEST LOCAL_COPY BYTES -> 0 if linked
  local dest="$1" local_copy="$2" bytes="$3"
  if [ -n "$local_copy" ] && [ -s "$local_copy" ]; then
    if [ -z "$bytes" ] || [ "$(stat -L -c %s "$local_copy")" = "$bytes" ]; then
      ln -s "$(readlink -f "$local_copy")" "$dest"
      return 0
    fi
    echo "local copy $local_copy has an unexpected size; downloading instead" >&2
  fi
  return 1
}

check_size() {  # check_size FILE BYTES URL
  if [ -n "$2" ] && [ "$(stat -c %s "$1")" != "$2" ]; then
    echo "size mismatch for $3 (the record may have been updated since December 26, 2026)" >&2; exit 1
  fi
}

get() {  # get URL DEST [LOCAL_COPY [EXPECTED_BYTES]]
  local url="$1" dest="$2" local_copy="${3:-}" bytes="${4:-}"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; FAILED=$((FAILED + 1)) ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then return 0; fi
  mkdir -p "$(dirname "$dest")"
  if link_or_check "$dest" "$local_copy" "$bytes"; then return 0; fi
  echo "get  $url -> $dest"
  curl -fsSL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  check_size "$dest.part" "$bytes" "$url"
  mv "$dest.part" "$dest"
  sleep 0.4  # NCBI E-utilities allow three requests per second without a key
}

post() {  # post URL JSON_BODY DEST [LOCAL_COPY [EXPECTED_BYTES]]
  local url="$1" body="$2" dest="$3" local_copy="${4:-}" bytes="${5:-}"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -o /dev/null -w '%{http_code}' --max-time 120 -X POST \
           -H 'Content-Type: application/json' -d "$body" "$url" || true)
    case "$code" in 200|206) echo "ok   $code  POST $url" ;; *) echo "FAIL $code  POST $url" >&2; FAILED=$((FAILED + 1)) ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then return 0; fi
  mkdir -p "$(dirname "$dest")"
  if link_or_check "$dest" "$local_copy" "$bytes"; then return 0; fi
  echo "post $url -> $dest"
  curl -fsSL --retry 3 --retry-delay 10 -X POST -H 'Content-Type: application/json' -d "$body" -o "$dest.part" "$url"
  check_size "$dest.part" "$bytes" "$url"
  mv "$dest.part" "$dest"
}

# 1. MaveDB
declare -A MAVE=( [00000068-b-1]=554972 [00000068-a-1]=555390 [00000068-c-1]=553289 [00001235-a-1]=529198
                  [00001234-0-1]=124517 [00001213-a-1]=1441069 [00001277-a-1]=1071081 )
for u in $(printf '%s\n' "${!MAVE[@]}" | sort); do
  get "https://api.mavedb.org/api/v1/score-sets/urn:mavedb:$u/scores" "$DL/mavedb/scores_$u.csv" \
      "${MAVEDB_CACHE:+$MAVEDB_CACHE/scores_$u.csv}" "${MAVE[$u]}"
done

# 2. NCBI Datasets: ortholog protein package and taxonomy reports
IDS=$(tail -n +2 $A/ortholog_genes.tsv | cut -f1 | paste -sd, -)
post "https://api.ncbi.nlm.nih.gov/datasets/v2/gene/download" \
     "{\"gene_ids\": [$IDS], \"include_annotation_type\": [\"FASTA_PROTEIN\"]}" \
     "$DL/orth/tp53_orth.zip" "$ORTH_ZIP_CACHE" 274256
if [ "$CHECK_ONLY" != "1" ] && [ ! -s "$DL/orth/ncbi_dataset/data/protein.faa" ]; then
  (cd "$DL/orth" && unzip -o -q tp53_orth.zip 'ncbi_dataset/data/protein.faa' 'ncbi_dataset/data/data_report.jsonl')
fi
i=0
mkdir -p "$DL/orth"
tail -n +2 $A/ortholog_genes.tsv | cut -f2 | sort -n | uniq | split -l 100 - "$DL/orth/.taxids_"
for f in "$DL"/orth/.taxids_*; do
  T=$(sed 's/.*/"&"/' "$f" | paste -sd, -)
  post "https://api.ncbi.nlm.nih.gov/datasets/v2/taxonomy/dataset_report" "{\"taxons\": [$T], \"page_size\": 1000}" \
       "$DL/orth/taxonomy_$(printf '%02d' $i).json"
  i=$((i + 1))
done
rm -f "$DL"/orth/.taxids_*

# 3. NCBI nucleotide segments and proteins (E-utilities)
EF="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
while read -r name acc start stop bytes; do
  get "$EF?db=nuccore&id=$acc&seq_start=$start&seq_stop=$stop&rettype=fasta&retmode=text" "$DL/seq/$name.fna" \
      "${SEQ_CACHE:+$SEQ_CACHE/$name.fna}" "$bytes"
done <<'EOF'
human NC_000017.11 7668421 7687490 19430
ferret NW_025421447.1 7067473 7081670 14568
badger NC_060083.1 9380705 9394871 14480
lutra NC_062293.1 58847605 58860693 13369
seaotter NW_019154166.1 2350326 2363410 13430
EOF
get "$EF?db=protein&id=CAD10682.1,NP_003713.3,NP_005418.1&rettype=fasta&retmode=text" "$DL/seq/extra.faa" \
    "${SEQ_CACHE:+$SEQ_CACHE/extra.faa}" 1769

# 4. ClinVar
get "$EF?db=clinvar&id=140943&rettype=vcv&is_variationid" "$DL/clinvar/vcv_140943.xml" "$CLINVAR_CACHE" 72243

# 5. cancerhotspots v2
get "https://www.cancerhotspots.org/files/hotspots_v2.xls" "$DL/hotspots/hotspots_v2.xls" "$HOTSPOTS_CACHE" 2777600

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "inputs ready in $DL"
