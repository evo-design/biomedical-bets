#!/usr/bin/env bash
# Download every public input used by analysis/jaml-splice-neutrophils.
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/jaml-splice-neutrophils/dl
# Run from the repository root. Files that already exist and are non-empty are skipped, so a second run downloads
# nothing (the analysis used copies downloaded on 25-26 December 2026). All inputs are open access; none needs a
# login or a data access agreement.
#
#   bash analysis/jaml-splice-neutrophils/fetch_data.sh               # download what is missing (about 10 MB)
#   CHECK_ONLY=1 bash analysis/jaml-splice-neutrophils/fetch_data.sh  # only check that every URL answers
#
# Needs curl, the tabix command (htslib; BB_TABIX to override) and Python (BB_PYTHON, default python3).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/jaml-splice-neutrophils/dl"
TABIX="${BB_TABIX:-tabix}"
PY="${BB_PYTHON:-python3}"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0

check() {  # check URL: ask for the first byte
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --compressed --retry 10 --retry-delay 20 --retry-connrefused --retry-all-errors -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
  sleep 0.5   # be polite to the API servers
}

region() {  # region URL DEST REGION MODE   remote tabix query. MODE "hash": header lines start with # (tabix -h);
            # MODE "first": the header is the file's first line, read from the first compressed block and put on top.
  local url="$1" dest="$2" reg="$3" mode="$4"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; check "$url.tbi"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "tabix $url $reg -> $dest"
  local tmp; tmp=$(mktemp -d)
  if [ "$mode" = "first" ]; then
    curl -fsSL --retry 10 --retry-delay 20 --retry-connrefused --retry-all-errors -r 0-65535 -o "$tmp/head.gz" "$url"
    "$PY" -I -c "import sys,zlib; d=zlib.decompressobj(31).decompress(open(sys.argv[1],'rb').read()); print(d.split(b'\\n')[0].decode())" \
      "$tmp/head.gz" > "$tmp/header.tsv"
  fi
  local ok=0
  for attempt in 1 2 3 4 5 6; do
    if [ "$mode" = "hash" ]; then
      if ( cd "$tmp" && "$TABIX" -h "$url" "$reg" > rows.tsv ); then ok=1; break; fi
    else
      if ( cd "$tmp" && "$TABIX" "$url" "$reg" > rows.tsv ); then ok=1; break; fi
    fi
    echo "  tabix attempt $attempt failed; retrying" >&2; sleep $((attempt * 15))
  done
  [ "$ok" = 1 ] || { echo "remote tabix failed for $url" >&2; exit 1; }
  [ "$(wc -l < "$tmp/rows.tsv")" -gt 1 ] || { echo "remote tabix returned no rows for $url $reg" >&2; exit 1; }
  if [ "$mode" = "first" ]; then cat "$tmp/header.tsv" "$tmp/rows.tsv" > "$tmp/out.tsv"; else mv "$tmp/rows.tsv" "$tmp/out.tsv"; fi
  mv "$tmp/out.tsv" "$dest"
  rm -rf "$tmp"
}

ENSG=ENSG00000160593   # JAML (AMICA1)

# ------------------------------------------------ Genebass (UK Biobank 394,841 exomes; Karczewski et al. 2022)
# Gene-level PheWAS for the pLoF and missense|LC burden sets, variant QC (LOFTEE calls) and single-variant
# associations for neutrophil (30140) and white-cell (30000) counts, inverse-normal transformed, both sexes.
GB=https://main.genebass.org/api
get "$GB/phewas/$ENSG?burdenSet=pLoF"          "$DL/genebass/phewas_JAML_pLoF.json"
get "$GB/phewas/$ENSG?burdenSet=missense%7CLC" "$DL/genebass/phewas_JAML_missenseLC.json"
get "$GB/gene/$ENSG/variant-qc"                "$DL/genebass/variant-qc_JAML.json"
for t in 30140 30000; do
  an="continuous-$t-both_sexes--irnt"
  get "$GB/gene/$ENSG/variant-associations/$an" "$DL/genebass/variant-associations_JAML_$an.json"
done

# ------------------------------------------------ Million Veteran Program (Verma et al. 2024), European ancestry,
# neutrophil count (minimum and mean, inverse-normal transformed), GWAS Catalog harmonised summary statistics;
# JAML region on GRCh38. The column names are in the file header.
GC=https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90475001-GCST90476000
for g in GCST90475532 GCST90475529; do
  region "$GC/$g/harmonised/$g.h.tsv.gz" "$DL/mvp/${g}_JAML.tsv" 11:118180000-118240000 first
done

# ------------------------------------------------ FinnGen release R12 public lab-value GWAS (Kurki et al. 2023):
# 3013650 neutrophils, 3010813 leukocytes (white-cell count); JAML region on GRCh38.
FG=https://storage.googleapis.com/finngen-public-data-r12/lab_values/summary_stats
for ph in 3013650 3010813; do
  region "$FG/finngen_R12_$ph.gz" "$DL/finngen/finngen_R12_${ph}_JAML.tsv" 11:118180000-118240000 hash
done

# ------------------------------------------------ Ensembl REST (GRCh38): JAML transcripts with exons, and VEP with
# LOFTEE and gnomAD frequencies for the splice-acceptor allele (rs141143931), the FinnGen frameshift (rs776782688)
# and the missense Arg119His (rs143034248).
EN=https://rest.ensembl.org
get "$EN/lookup/id/$ENSG?expand=1;content-type=application/json" "$DL/ensembl/lookup_JAML.json"
get "$EN/vep/human/region/11:118196822-118196822:1/G?LoF=1;mane=1;canonical=1;hgvs=1;content-type=application/json" \
    "$DL/ensembl/vep_rs141143931.json"
get "$EN/vep/human/region/11:118194373-118194373:1/-?LoF=1;mane=1;canonical=1;hgvs=1;content-type=application/json" \
    "$DL/ensembl/vep_rs776782688.json"
get "$EN/vep/human/region/11:118210555-118210555:1/T?LoF=1;mane=1;canonical=1;hgvs=1;content-type=application/json" \
    "$DL/ensembl/vep_rs143034248.json"

# ------------------------------------------------ UniProt Q86YT9 (JAML): signal peptide, topology and Ig-like domains
get "https://rest.uniprot.org/uniprotkb/Q86YT9.tsv?fields=accession,length,ft_signal,ft_topo_dom,ft_transmem,ft_domain" \
    "$DL/uniprot/Q86YT9.tsv"

# ------------------------------------------------ Human Protein Atlas gene record (blood lineage RNA expression)
get "https://www.proteinatlas.org/$ENSG.json" "$DL/hpa/$ENSG.json"

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "fetch_data.sh: done"
