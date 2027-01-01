#!/usr/bin/env bash
# Download every public input used by analysis/lyplal1-ethylmalonate.
#
# Destinations follow shared/paths.py:
#   PUBLIC = ${BB_PUBLIC:-${BB_DATA:-data}/public}      shared public resources (GENCODE)
#   DL     = ${BB_DATA:-data}/lyplal1-ethylmalonate/dl  inputs specific to this bet
# Run from the repository root. Files that already exist and are non-empty are skipped, so a second run only checks.
# All inputs are open access; none needs a login or a data access agreement.
#
#   bash analysis/lyplal1-ethylmalonate/fetch_data.sh                # download what is missing
#   sbatch analysis/lyplal1-ethylmalonate/00_fetch.sbatch            # the same, as a cluster job (first run)
#   CHECK_ONLY=1 bash analysis/lyplal1-ethylmalonate/fetch_data.sh   # only check that every source answers
#
# Most summary statistics are read by remote tabix (htslib) over plain HTTP, so only the window around rs12080335
# (GRCh38 chr1:219,286,645, +-300 kb) is transferred. Two protein QTL files have no tabix index; only their first 40 MB
# are downloaded (they are sorted with chromosome 1 first), filtered to the same window, and deleted. Needs curl, gzip,
# awk, the tabix command (htslib; BB_TABIX to override) and python3.
set -euo pipefail

DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/lyplal1-ethylmalonate/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
TABIX="${BB_TABIX:-tabix}"
FAILED=0
REGION="1:218986645-219586645"     # rs12080335 +-300 kb (GRCh38)
ACADS="12:120700000-120760000"     # ACADS window, positive control
ECHDC1="6:127188712-127443609"     # ECHDC1 +-100 kb (GENCODE v44 gene span), second comparison locus
GWAS=http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics
mkdir -p "$DL"/{gwas,eqtlcat,gtex,ensembl,gwascat}

check() {  # check URL: a 1-byte range request must answer 200 or 206
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

get() {  # get URL DEST (whole file)
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --retry 5 --retry-delay 10 --retry-all-errors -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

gwas_url() {  # GWAS Catalog harmonised file for an accession (optional second argument: the file name, if not <acc>)
  local acc="$1" name="${2:-$1}" n lo
  n=$((10#${acc#GCST})); lo=$(( (n - 1) / 1000 * 1000 + 1 ))
  printf '%s/GCST%08d-GCST%08d/%s/harmonised/%s.h.tsv.gz' "$GWAS" "$lo" $((lo + 999)) "$acc" "$name"
}

tabix_region() {  # tabix_region URL REGION DEST: header line plus the rows in REGION, by remote tabix
  local url="$1" reg="$2" dest="$3" tmp t
  if [ "$CHECK_ONLY" = "1" ]; then check "$url.tbi"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  echo "tabix $url $reg -> $dest"
  tmp=$(mktemp -d)
  for t in 1 2 3 4 5; do
    # the header is the first line of the bgzip stream (it is not '#'-prefixed, so tabix -H does not return it)
    if (cd "$tmp" && curl -fsS --max-time 120 -r 0-262143 -o head.gz "$url" \
        && { (gzip -dc head.gz 2>/dev/null || true) | head -1 > hdr.tsv; } && [ -s hdr.tsv ] \
        && "$TABIX" "$url" "$reg" > rows.tsv); then
      break
    fi
    echo "retry $t for $url" >&2; sleep $((10 * t))
    [ "$t" = 5 ] && { echo "FAILED $url" >&2; rm -rf "$tmp"; exit 1; }
  done
  [ -s "$tmp/rows.tsv" ] || { echo "no rows in $reg for $url" >&2; rm -rf "$tmp"; exit 1; }
  cat "$tmp/hdr.tsv" "$tmp/rows.tsv" > "$dest.part"; mv "$dest.part" "$dest"; rm -rf "$tmp"
}

head_region() {  # head_region URL DEST BYTES: for a file sorted by position with chromosome 1 first and no index,
  # download only its first BYTES bytes (resuming if the server drops the transfer) and keep the window
  local url="$1" dest="$2" bytes="$3" part t
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  echo "head $url (first $bytes bytes) -> $dest"
  part="$dest.head.gz"
  for t in $(seq 1 30); do
    [ "$(stat -c %s "$part" 2>/dev/null || echo 0)" -ge "$bytes" ] && break
    # bytes received before a dropped connection are kept, because each request starts where the last one stopped
    curl -fsS -r "$(stat -c %s "$part" 2>/dev/null || echo 0)-$((bytes - 1))" --connect-timeout 60 -o "$part.chunk" "$url" || true
    [ -f "$part.chunk" ] && cat "$part.chunk" >> "$part"; rm -f "$part.chunk"
    [ "$(stat -c %s "$part" 2>/dev/null || echo 0)" -ge "$bytes" ] && break
    echo "resume $t for $url ($(stat -c %s "$part" 2>/dev/null || echo 0) bytes so far)" >&2; sleep 10
    [ "$t" = 30 ] && { echo "FAILED $url" >&2; exit 1; }
  done
  # the stream is cut mid-block, so gzip reports an unexpected end; the last (possibly partial) line is dropped
  # Rows follow the original build's order, so a few lifted-over positions are locally out of order; every chromosome 1
  # row in the chunk is therefore read, and the chunk must reach at least 5 Mb past the window (or chromosome 2).
  (gzip -dc "$part" 2>/dev/null || true) | sed '$d' | awk -F'\t' -v lo=218986645 -v hi=219586645 '
      NR == 1 {for (i = 1; i <= NF; i++) {if ($i == "hm_chrom") c = i; if ($i == "hm_pos") p = i}
        if (!c || !p) {print "no hm_chrom/hm_pos column" > "/dev/stderr"; bad = 1}; print; next}
      bad || done {next}
      $c == "NA" {next}
      $c != "1" {done = 1; next}
      {pos = $p + 0; if (pos > maxpos) maxpos = pos}
      pos >= lo && pos <= hi {print}
      END {if (bad) exit 1
        if (!done && maxpos < hi + 5000000) {print "chunk ends at chr1:" maxpos "; raise BYTES" > "/dev/stderr"; exit 1}}' > "$dest.part"
  mv "$dest.part" "$dest"; rm -f "$part"
}

# ------------------------------------------------ GWAS Catalog harmonised summary statistics (metabolites)
# CLSA plasma metabolites (Chen et al. 2023, Nature Genetics): ethylmalonate and four control metabolites.
tabix_region "$(gwas_url GCST90200705)" "$REGION" "$DL/gwas/clsa_ethylmalonate.tsv"
tabix_region "$(gwas_url GCST90200673)" "$REGION" "$DL/gwas/clsa_butyrylcarnitine.tsv"
tabix_region "$(gwas_url GCST90199706)" "$REGION" "$DL/gwas/clsa_butyrylglycine.tsv"
tabix_region "$(gwas_url GCST90200352)" "$REGION" "$DL/gwas/clsa_methylsuccinate.tsv"
tabix_region "$(gwas_url GCST90199698)" "$REGION" "$DL/gwas/clsa_isobutyrylcarnitine.tsv"
# GCKD urine and plasma ethylmalonate (Schlosser et al. 2023, Nature Genetics).
tabix_region "$(gwas_url GCST90265098)" "$REGION" "$DL/gwas/gckd_urine_ethylmalonate.tsv"
tabix_region "$(gwas_url GCST90265097)" "$REGION" "$DL/gwas/gckd_plasma_ethylmalonate.tsv"
# Knight ADRC plasma ethylmalonate (Yang et al. 2025) and CSF ethylmalonate, Knight ADRC and six other cohorts (Wang et al. 2024).
tabix_region "$(gwas_url GCST90616431)" "$REGION" "$DL/gwas/knight_plasma_ethylmalonate.tsv"
tabix_region "$(gwas_url GCST90318214)" "$REGION" "$DL/gwas/knight_csf_ethylmalonate.tsv"
# Positive control: the ACADS locus (ethylmalonate in two plasma files, and the four CLSA control metabolites), and the
# ECHDC1 locus in the five CLSA files.
tabix_region "$(gwas_url GCST90200705)" "$ACADS" "$DL/gwas/clsa_ethylmalonate_acads.tsv"
tabix_region "$(gwas_url GCST90616431)" "$ACADS" "$DL/gwas/knight_plasma_ethylmalonate_acads.tsv"
for t in ethylmalonate:GCST90200705 butyrylcarnitine:GCST90200673 butyrylglycine:GCST90199706 \
         methylsuccinate:GCST90200352 isobutyrylcarnitine:GCST90199698; do
  [ "${t%%:*}" = ethylmalonate ] || tabix_region "$(gwas_url "${t#*:}")" "$ACADS" "$DL/gwas/clsa_${t%%:*}_acads.tsv"
  tabix_region "$(gwas_url "${t#*:}")" "$ECHDC1" "$DL/gwas/clsa_${t%%:*}_echdc1.tsv"
done

# ------------------------------------------------ GWAS Catalog harmonised summary statistics (LYPLAL1 protein, SomaScan)
tabix_region "$(gwas_url GCST90421707)" "$REGION" "$DL/gwas/pqtl_knight_csf.tsv"      # CSF, Knight ADRC and other cohorts (Western et al. 2024)
tabix_region "$(gwas_url GCST90617552)" "$REGION" "$DL/gwas/pqtl_knight_plasma.tsv"   # Knight ADRC plasma (Yang et al. 2025)
tabix_region "$(gwas_url GCST90233452)" "$REGION" "$DL/gwas/pqtl_aask.tsv"            # AASK serum (Surapaneni et al. 2022)
# Neither file has a tabix index. Both are sorted by position with chromosome 1 first, so only the first 40 MB are
# read (the window ends about 24 MB in). Checked once: the AGES window matched, row for row, the window filtered from
# the complete file, and the INTERVAL window matched the window filtered from the first 56 MB of a separate download.
head_region "$(gwas_url GCST90086976 35078996-GCST90086976-EFO_0007937)" "$DL/gwas/pqtl_ages.tsv" 40000000   # AGES serum (Gudjonsson et al. 2022)
head_region "$(gwas_url GCST90241842)" "$DL/gwas/pqtl_interval.tsv" 40000000         # INTERVAL plasma (Sun et al. 2018); sorted, chr1 first

# ------------------------------------------------ eQTL Catalogue (uniformly processed GTEx v8), for colocalisation
# The path table comes from the eQTL Catalogue resources repository; the eleven GTEx gene-expression datasets below
# are read by remote tabix and filtered to LYPLAL1 (ENSG00000143353), LYPLAL1-DT (ENSG00000228063) and
# LYPLAL1-AS1 (ENSG00000228536).
# Pinned to commit 9b99109 (June 3, 2024, "Update tabix paths for release 7"), the version the analysis used.
get "https://raw.githubusercontent.com/eQTL-Catalogue/eQTL-Catalogue-resources/9b9910978334e1f18500f5d458d7ed1b22f3dea7/tabix/tabix_ftp_paths.tsv" \
    "$DL/eqtlcat/tabix_ftp_paths.tsv"
for q in QTD000116 QTD000121 QTD000141 QTD000216 QTD000241 QTD000261 QTD000266 QTD000271 QTD000281 QTD000341 QTD000356; do
  u="http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/$q/$q.all.tsv.gz"
  if [ "$CHECK_ONLY" = "1" ]; then check "$u.tbi"; continue; fi
  if [ -s "$DL/eqtlcat/$q.tsv" ]; then echo "have $DL/eqtlcat/$q.tsv"; continue; fi
  grep -q "/$q/$q.all.tsv.gz" "$DL/eqtlcat/tabix_ftp_paths.tsv" || { echo "$q not in the path table" >&2; exit 1; }
  tabix_region "$u" "$REGION" "$DL/eqtlcat/$q.all_genes.tsv"
  awk -F'\t' 'NR == 1 || $17 == "ENSG00000143353" || $17 == "ENSG00000228063" || $17 == "ENSG00000228536"' \
      "$DL/eqtlcat/$q.all_genes.tsv" > "$DL/eqtlcat/$q.tsv.part"
  mv "$DL/eqtlcat/$q.tsv.part" "$DL/eqtlcat/$q.tsv"; rm -f "$DL/eqtlcat/$q.all_genes.tsv"
done

# ------------------------------------------------ GTEx v8 portal single-tissue eQTLs for rs12080335 (GTEx API v2)
get "https://gtexportal.org/api/v2/association/singleTissueEqtl?variantId=chr1_219286645_T_C_b38&datasetId=gtex_v8" \
    "$DL/gtex/singleTissueEqtl_chr1_219286645_T_C_b38.json"

# ------------------------------------------------ Ensembl REST (release current at download; 116 in December 2026)
E=https://rest.ensembl.org
for g in ENSG00000143353 ENSG00000228063 ENSG00000228536; do
  get "$E/lookup/id/$g?content-type=application/json;expand=1" "$DL/ensembl/lookup_$g.json"
done
get "$E/info/data?content-type=application/json" "$DL/ensembl/info_data.json"
# Variants in linkage disequilibrium with rs12080335 (r2 >= 0.8, 1000 Genomes phase 3 Europeans, 500 kb window),
# then the most severe predicted consequence of each (Ensembl VEP).
get "$E/ld/human/rs12080335/1000GENOMES:phase_3:EUR?r2=0.8;window_size=500;content-type=application/json" \
    "$DL/ensembl/ld_rs12080335_EUR_r2_0.8.json"
if [ "$CHECK_ONLY" = "1" ]; then
  check "$E/info/ping?content-type=application/json"
elif [ ! -s "$DL/ensembl/vep_ld_partners.json" ]; then
  ids=$(python3 -c "import json,sys; d=json.load(open(sys.argv[1])); print(json.dumps({'ids': sorted({'rs12080335'} | {r['variation2'] for r in d})}))" \
        "$DL/ensembl/ld_rs12080335_EUR_r2_0.8.json")
  curl -fsS --retry 5 --retry-delay 10 --retry-all-errors -H 'Content-Type: application/json' -H 'Accept: application/json' \
       -X POST -d "$ids" "$E/vep/human/id" -o "$DL/ensembl/vep_ld_partners.json.part"
  mv "$DL/ensembl/vep_ld_partners.json.part" "$DL/ensembl/vep_ld_partners.json"
  echo "get  $E/vep/human/id -> $DL/ensembl/vep_ld_partners.json"
else
  echo "have $DL/ensembl/vep_ld_partners.json"
fi

# ------------------------------------------------ GWAS Catalog curated associations (release of 2026-12-08)
# Used to list curated ethylmalonate and waist-to-hip ratio associations near rs12080335. The analysis used the release
# of 2026-12-08, read from its dated release folder (zip of 73,553,699 bytes, md5 317066459bfa72543b574cc314ec9710,
# checked below; the table inside is dated 2026-12-07).
GWASCAT="$DL/gwascat/gwas-catalog-associations_ontology-annotated-full.zip"
get "http://ftp.ebi.ac.uk/pub/databases/gwas/releases/2026/12/08/gwas-catalog-associations_ontology-annotated-full.zip" \
    "$GWASCAT"
if [ "$CHECK_ONLY" != "1" ]; then
  md5=$(md5sum < "$GWASCAT" | cut -d' ' -f1)
  [ "$md5" = 317066459bfa72543b574cc314ec9710 ] \
    || { echo "ERROR: $GWASCAT has md5 $md5, not the 317066459bfa72543b574cc314ec9710 used here" >&2; exit 1; }
fi

# ------------------------------------------------ GENCODE v44 gene annotation (gene coordinates)
get "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz" \
    "$PUB/raw/gencode_v44_annotation.gtf.gz"

if [ "$CHECK_ONLY" = "1" ]; then
  if [ "$FAILED" -gt 0 ]; then echo "$FAILED source(s) failed" >&2; exit 1; fi
  echo "all sources answered"
fi
