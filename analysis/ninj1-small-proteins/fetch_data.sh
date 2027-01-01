#!/usr/bin/env bash
# Download every public input used by analysis/ninj1-small-proteins.
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/ninj1-small-proteins/dl
# Run from the repository root. Files that already exist and are non-empty are kept, so a second run downloads nothing.
# A file or dataset directory may be a symbolic link to an earlier download of the same file; links are only read.
# All inputs are open access; none needs a login or a data access agreement.
#
#   bash analysis/ninj1-small-proteins/fetch_data.sh               # download what is missing (about 400 MB)
#   CHECK_ONLY=1 bash analysis/ninj1-small-proteins/fetch_data.sh  # only check that every URL answers
#
# Inputs
#   Pietzner et al. 2026, Nature Genetics (doi 10.1038/s41588-026-02697-6), Supplementary Tables 1-19 (one workbook,
#     PMC13447103). Tables 1 (protein groups and their quality measures), 9 (pQTLs) and 11 (Olink and SomaLogic
#     look-ups in the same donors) are read. sha256 8bd52a3c4bedc317f154247c3d19931ad8c1e1f2bbae8f3f13ff023860e299d2
#   UniProt human reviewed (Swiss-Prot) entries: accession, primary gene name, canonical length, mass, subcellular
#     location, transmembrane and signal-peptide features. The analysis used release 2026_04, downloaded on 2026-12-25
#     (20,429 entries, 8,390,412 bytes); a later UniProt release may change a few lengths. The sha256 of the
#     uncompressed file used is checked below, with a warning (not an error) when a fresh download differs.
#   Korff et al. 2025, EMBO Molecular Medicine (doi 10.1038/s44321-025-00309-0), Dataset EV3: the top 30 platelet,
#     erythrocyte and PBMC contamination markers (PMC12603263). md5 53964d3114dafc0769f5f9623e1bc6d1
#   Open Targets Platform release 26.12 parquet outputs, datasets study and credible_set (UK Biobank Pharma Proteomics
#     Project pQTL credible sets), from the EBI FTP server over HTTP (the HTTPS address was unreachable from our
#     cluster in December 2026; HTTP serves identical files).
#   Ensembl REST API (release current at download): pairwise linkage disequilibrium in 1000 Genomes phase 3.
#   HGNC complete set: symbols, Ensembl gene IDs and UniProt accessions. The results come from the release of
#     2026-12-18, which is not in HGNC's archive; a fresh download takes the monthly archive file of 2026-12-04. The
#     two differ in 34 Ensembl gene IDs for these fields, none of them a UK Biobank Pharma Proteomics or other Open
#     Targets pQTL target or a mass-spectrometry target here, so both give the same results. The sha256 of the
#     uncompressed file is checked below.
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/ninj1-small-proteins/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
OTURL="http://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output"
UNIPROT_URL='https://rest.uniprot.org/uniprotkb/stream?compressed=true&format=tsv&query=%28organism_id%3A9606%29%20AND%20%28reviewed%3Atrue%29&fields=accession%2Cgene_primary%2Clength%2Cmass%2Ccc_subcellular_location%2Cft_transmem%2Cft_signal%2Csequence'
FAILED=0

check() {  # check URL: ask for the first byte
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

get() {  # get URL DEST [EXPECTED_BYTES]
  local url="$1" dest="$2" bytes="${3:-}"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  if [ -L "$(dirname "$dest")" ]; then
    echo "ERROR: $dest is missing from a linked mirror; remove the link to download afresh" >&2
    exit 1
  fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --retry 10 --retry-delay 20 --retry-connrefused --retry-all-errors -o "$dest.part" "$url"
  [ -s "$dest.part" ] || { echo "empty download: $url" >&2; exit 1; }
  if [ -n "$bytes" ] && [ "$(stat -c %s "$dest.part")" != "$bytes" ]; then echo "size mismatch for $url" >&2; exit 1; fi
  mv "$dest.part" "$dest"
  sleep 0.5   # be polite to the servers
}

# ---------------------------------------------- Pietzner et al. 2026, Nature Genetics: Supplementary Tables 1-19
get "https://pmc-oa-opendata.s3.amazonaws.com/PMC13447103.1/41588_2026_2697_MOESM4_ESM.xlsx" \
    "$DL/pietzner/41588_2026_2697_MOESM4_ESM.xlsx" 19424730

# ---------------------------------------------- UniProt human Swiss-Prot (gzipped TSV)
get "$UNIPROT_URL" "$DL/uniprot/uniprot_human_sp.tsv.gz"
UNIPROT_SHA=2cb4a211004a4ab1520f707bb87936d0acdc0105c841f8f099fcabb59ac94d14   # uncompressed, release 2026_04 (used)
if [ "$CHECK_ONLY" != "1" ]; then
  got=$(gzip -dc "$DL/uniprot/uniprot_human_sp.tsv.gz" | sha256sum | cut -d' ' -f1)
  if [ "$got" != "$UNIPROT_SHA" ]; then
    echo "WARNING: the UniProt file has sha256 $got (uncompressed), not that of the release 2026_04 file used for" \
         "the results; some lengths and numbers may differ" >&2
  fi
fi

# ---------------------------------------------- Korff et al. 2025, Dataset EV3 (contamination marker panels)
get "https://pmc-oa-opendata.s3.amazonaws.com/PMC12603263.1/44321_2025_309_MOESM6_ESM.xlsx" \
    "$DL/korff2025/44321_2025_309_MOESM6_ESM.xlsx" 19178

# ---------------------------------------------- HGNC complete set (stored gzipped; see Inputs above)
HGNC_URL="https://storage.googleapis.com/public-download-files/hgnc/archive/archive/monthly/tsv/hgnc_complete_set_2026-12-04.txt"
HGNC_SHA_DEC18=fc4222387a3a348f28f535ceb61155ac4924812ce980af51b7a36c9db09a2165   # release used for the results
HGNC_SHA_DEC04=e6f1e245ac6bf195bb71f5b7f0f19f0eff29aebb566efa93a75caae8d0d90526   # monthly archive, 2026-12-04
if [ "$CHECK_ONLY" = "1" ]; then
  check "$HGNC_URL"
else
  if [ -s "$DL/hgnc/hgnc_complete_set.txt.gz" ]; then
    echo "have $DL/hgnc/hgnc_complete_set.txt.gz"
  else
    mkdir -p "$DL/hgnc"
    echo "get  $HGNC_URL -> $DL/hgnc/hgnc_complete_set.txt.gz"
    curl -fsSL --retry 10 --retry-delay 20 --retry-connrefused --retry-all-errors -o "$DL/hgnc/hgnc_complete_set.txt.part" \
      "$HGNC_URL"
    gzip -n -c "$DL/hgnc/hgnc_complete_set.txt.part" > "$DL/hgnc/hgnc_complete_set.txt.gz.part"
    mv "$DL/hgnc/hgnc_complete_set.txt.gz.part" "$DL/hgnc/hgnc_complete_set.txt.gz"
    rm -f "$DL/hgnc/hgnc_complete_set.txt.part"
  fi
  got=$(gzip -dc "$DL/hgnc/hgnc_complete_set.txt.gz" | sha256sum | cut -d' ' -f1)
  if [ "$got" != "$HGNC_SHA_DEC18" ] && [ "$got" != "$HGNC_SHA_DEC04" ]; then
    echo "ERROR: the HGNC file has sha256 $got (uncompressed), neither release named in this script" >&2; exit 1
  fi
fi

# ---------------------------------------------- Open Targets Platform 26.12: study and credible_set
for ds in study credible_set; do
  if [ "$CHECK_ONLY" = "1" ]; then check "$OTURL/$ds/"; continue; fi
  have=0   # a dataset folder that does not exist yet holds no files
  if [ -d "$DL/opentargets_26.12/$ds" ]; then
    have=$(find -L "$DL/opentargets_26.12/$ds" -maxdepth 1 -name '*.parquet' -size +0 | wc -l)
  fi
  if [ -L "$DL/opentargets_26.12/$ds" ] && [ "$have" -gt 0 ]; then
    echo "have $DL/opentargets_26.12/$ds (linked, $have parquet files)"; continue
  fi
  listing=$(curl -fsSL --retry 5 --retry-delay 20 --max-time 300 "$OTURL/$ds/")
  files=$(printf '%s\n' "$listing" | { grep -o 'href="[^"/?]*\.parquet"' || true; } | sed 's/^href="//; s/"$//' | sort -u)
  n=$(printf '%s\n' "$files" | grep -c . || true)
  if [ "$n" -eq 0 ]; then echo "ERROR: no parquet files listed at $OTURL/$ds/" >&2; exit 1; fi
  for f in $files; do get "$OTURL/$ds/$f" "$DL/opentargets_26.12/$ds/$f"; done
  have=$(find -L "$DL/opentargets_26.12/$ds" -maxdepth 1 -name '*.parquet' -size +0 | wc -l)
  echo "have $DL/opentargets_26.12/$ds ($have of $n parquet files)"
  [ "$have" -ge "$n" ] || { echo "ERROR: $ds incomplete" >&2; exit 1; }
done

# ---------------------------------------------- Ensembl REST: linkage disequilibrium in 1000 Genomes phase 3
# r2 between rs12342201 (the NINJ1 intron variant reported to lower serum LDH, chr9:93,132,682) and the three
# main mass-spectrometry lead variants, which carry 59 of the 60 targets (rs4744177, chr9:93,119,944; rs3750555,
# chr9:93,122,219; rs7875586, chr9:93,129,716; the fourth lead, the indel 9_93118241_G_GT with one target, is not
# tested), in European and South Asian samples; rs3750555-rs4744177 is a positive control. The endpoint
# returns an empty list when r2 is below 0.05.
ENS="https://rest.ensembl.org/ld/human/pairwise"
for pair in rs12342201/rs4744177 rs12342201/rs3750555 rs12342201/rs7875586 rs3750555/rs4744177; do
  for pop in EUR SAS; do
    url="$ENS/$pair?population_name=1000GENOMES:phase_3:$pop;content-type=application/json"
    get "$url" "$DL/ensembl/ld_${pair/\//_}_$pop.json"
  done
done

# all partners of rs12342201 within a 500 kb window (shows the 0.05 reporting floor and that no lead is among them)
for pop in EUR SAS; do
  get "https://rest.ensembl.org/ld/human/rs12342201/1000GENOMES:phase_3:$pop?window_size=500;content-type=application/json" \
      "$DL/ensembl/window_rs12342201_$pop.json"
done

if [ "$CHECK_ONLY" = "1" ]; then
  [ "$FAILED" -eq 0 ] || { echo "$FAILED URL(s) failed" >&2; exit 1; }
  echo "all URLs answer"
fi
