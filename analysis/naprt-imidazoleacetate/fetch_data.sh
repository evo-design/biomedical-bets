#!/usr/bin/env bash
# Download every public input used by analysis/naprt-imidazoleacetate.
#
# Destinations follow shared/paths.py:
#   DL     = ${BB_DATA:-data}/naprt-imidazoleacetate/dl   inputs specific to this bet
#   PUBLIC = ${BB_PUBLIC:-${BB_DATA:-data}/public}       shared public resources (GENCODE v44)
# Run from the repository root. Files that already exist and are non-empty are skipped, so a second run only checks.
# All inputs are open access; none needs a login or a data access agreement.
#
#   bash analysis/naprt-imidazoleacetate/fetch_data.sh                # download what is missing
#   CHECK_ONLY=1 bash analysis/naprt-imidazoleacetate/fetch_data.sh   # only check that every source answers
#
# Inputs
#   GWAS Catalog harmonized summary statistics (GRCh38), read by remote tabix over plain HTTP for the window
#     chr8:143,350,000-143,850,000 around rs10094377 (chr8:143,601,980); accessions in the STUDIES list below; and
#     each study's metadata (sample size, ancestry) from the GWAS Catalog REST API v2.
#   eQTLGen phase I cis-eQTLs (Vosa et al. 2021), all SNP-gene pairs at FDR < 0.05 (323 MB). If EQTLGEN_MIRROR names
#     a directory that holds the same file, it is linked instead of downloaded.
#   1000 Genomes high-coverage (30x) phased panel, chr8:143,350,000-143,850,000 by remote tabix, and the pedigree.
#   GTEx v8 single-tissue eQTLs at rs10094377 (GTEx portal API v2).
#   Open Targets Platform release 26.12 parquet outputs: study, credible_set, credible_set_variant (about 4.4 GB in
#     all). If OT_MIRROR names a directory holding a complete mirror of the same release (same file names), each
#     dataset directory is linked to it instead of downloaded; links are checked against the server's file list.
#   GENCODE v44 annotation (gene track), shared in PUBLIC/raw.
# Needs curl, gzip and the tabix command (htslib; BB_TABIX to override).
set -euo pipefail

DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/naprt-imidazoleacetate/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
TABIX="${BB_TABIX:-tabix}"
OTURL="http://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output"
OT_MIRROR="${OT_MIRROR:-}"
EQTLGEN_MIRROR="${EQTLGEN_MIRROR:-}"
GWAS=http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics
REGION="8:143350000-143850000"
FAILED=0
mkdir -p "$DL"/{gwas,gwas_meta,eqtlgen,kg30x,gtex,opentargets_26.12} "$PUB/raw"

check() {  # check URL: a 1-byte range request must answer 200 or 206
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

get() {  # get URL DEST (whole file)
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  if [ -L "$(dirname "$dest")" ]; then
    echo "ERROR: $dest is missing from a linked mirror; remove the link to download the dataset afresh" >&2; exit 1
  fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --retry 5 --retry-delay 20 --retry-all-errors -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

tabix_region() {  # tabix_region URL REGION DEST: header line plus the rows in REGION, by remote tabix
  local url="$1" reg="$2" dest="$3" tmp t
  if [ "$CHECK_ONLY" = "1" ]; then check "$url.tbi"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  echo "tabix $url $reg -> $dest"
  tmp=$(mktemp -d)
  for t in 1 2 3 4 5; do
    # the header is the first line of the bgzip stream (it is not '#'-prefixed, so tabix -H does not return it)
    if (cd "$tmp" && rm -f hdr.tsv rows.tsv && curl -fsS --max-time 120 -r 0-262143 -o head.gz "$url" \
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

gwas_url() {  # GWAS Catalog harmonized file for an accession
  local acc="$1" n lo
  n=$((10#${acc#GCST})); lo=$(( (n - 1) / 1000 * 1000 + 1 ))
  printf '%s/GCST%08d-GCST%08d/%s/harmonised/%s.h.tsv.gz' "$GWAS" "$lo" $((lo + 999)) "$acc" "$acc"
}

# ---------------------------------------------------------------- GWAS Catalog harmonized summary statistics
# stem:accession. Spinal fluid and brain (Wang et al. 2024, Knight ADRC and partner cohorts); CLSA plasma (Chen et
# al. 2023); GCKD plasma and urine (Schlosser et al. 2023); Knight ADRC plasma by ancestry (Yang et al. 2025);
# a Singapore cohort of East, South, and Southeast Asian ancestry (Wang et al. 2025); blood imidazoleacetate (Faquih et
# al. 2026), a GWAS of whether it was missing; NAPRT protein in UK Biobank (Olink; Loya et al. 2025).
# iaar = 1-ribosyl-imidazoleacetate, iaa = 4-imidazoleacetate, m4iaa and m5iaa = 1-methyl-4- and
# 1-methyl-5-imidazoleacetate, p5c = S-1-pyrroline-5-carboxylate.
STUDIES="csf_iaar:GCST90318022 brain_iaar:GCST90318522 clsa_iaar:GCST90199815 gckdp_iaar:GCST90264280
         gckdu_iaar:GCST90264281 sing_iaar:GCST90557837 knighteur_iaar:GCST90615636 knightafr_iaar:GCST90607312
         faquih_iaa:GCST90840445 gckdp_iaa:GCST90264645 gckdu_iaa:GCST90264646 brain_iaa:GCST90319135
         csf_m4iaa:GCST90317966 csf_m5iaa:GCST90318062 brain_m4iaa:GCST90318430 brain_m5iaa:GCST90318584
         clsa_m4iaa:GCST90199717 clsa_m5iaa:GCST90199901 gckdp_m4iaa:GCST90264223 gckdp_m5iaa:GCST90264225
         gckdu_m4iaa:GCST90264224 gckdu_m5iaa:GCST90264226 knighteur_m4iaa:GCST90615512 knighteur_m5iaa:GCST90615772
         clsa_p5c:GCST90200381 csf_p5c:GCST90318235 ukb_naprt_protein:GCST90469999"
for s in $STUDIES; do
  tabix_region "$(gwas_url "${s#*:}")" "$REGION" "$DL/gwas/${s%%:*}.tsv"
done
# Study metadata (sample sizes, ancestry) from the GWAS Catalog REST API v2
mkdir -p "$DL/gwas_meta"
for s in $STUDIES; do
  get "https://www.ebi.ac.uk/gwas/rest/api/v2/studies/${s#*:}" "$DL/gwas_meta/${s#*:}.json"
done

# ---------------------------------------------------------------- eQTLGen cis-eQTLs (whole blood, GRCh37 positions)
EQF=2019-12-11-cis-eQTLsFDR0.05-ProbeLevel-CohortInfoRemoved-BonferroniAdded.txt.gz
if [ "$CHECK_ONLY" != "1" ] && [ ! -e "$DL/eqtlgen/$EQF" ] && [ -n "$EQTLGEN_MIRROR" ] && [ -s "$EQTLGEN_MIRROR/$EQF" ]; then
  ln -s "$EQTLGEN_MIRROR/$EQF" "$DL/eqtlgen/$EQF"; echo "link $DL/eqtlgen/$EQF -> $EQTLGEN_MIRROR/$EQF"
fi
get "https://download.gcc.rug.nl/downloads/eqtlgen/cis-eqtl/$EQF" "$DL/eqtlgen/$EQF"

# ---------------------------------------------------------------- 1000 Genomes 30x (NYGC), GRCh38 phased panel
KG=http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage
KGVCF=$KG/working/20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.chr8.filtered.SNV_INDEL_SV_phased_panel.vcf.gz
get "$KG/20130606_g1k_3202_samples_ped_population.txt" "$DL/kg30x/20130606_g1k_3202_samples_ped_population.txt"
if [ "$CHECK_ONLY" = "1" ]; then
  check "$KGVCF.tbi"
elif [ ! -s "$DL/kg30x/kg_chr8_143.35_143.85.vcf.gz" ]; then
  tmp=$(mktemp -d)
  echo "tabix $KGVCF chr8:143350000-143850000"
  (cd "$tmp" && "$TABIX" -h "$KGVCF" chr8:143350000-143850000 | gzip -n > region.vcf.gz)
  mv "$tmp/region.vcf.gz" "$DL/kg30x/kg_chr8_143.35_143.85.vcf.gz"; rm -rf "$tmp"
else
  echo "have $DL/kg30x/kg_chr8_143.35_143.85.vcf.gz"
fi

# ---------------------------------------------------------------- GTEx v8 single-tissue eQTLs at rs10094377
get "https://gtexportal.org/api/v2/association/singleTissueEqtl?variantId=chr8_143601980_T_C_b38&datasetId=gtex_v8&itemsPerPage=500" \
    "$DL/gtex/singleTissueEqtl_rs10094377_gtex_v8.json"

# ---------------------------------------------------------------- GENCODE v44 (shared)
get "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz" \
    "$PUB/raw/gencode_v44_annotation.gtf.gz"

# ---------------------------------------------------------------- Open Targets Platform 26.12
for ds in study credible_set credible_set_variant; do
  if [ "$CHECK_ONLY" = "1" ]; then check "$OTURL/$ds/"; continue; fi
  listing=$(curl -fsSL --retry 8 --retry-delay 20 --retry-all-errors --max-time 300 "$OTURL/$ds/")
  files=$(printf '%s\n' "$listing" | grep -o 'href="[^"/?]*\.parquet"' | sed 's/^href="//; s/"$//' | sort -u)
  n=$(printf '%s\n' "$files" | grep -c . || true)
  [ "$n" -gt 0 ] || { echo "ERROR: no parquet files listed at $OTURL/$ds/" >&2; exit 1; }
  dest="$DL/opentargets_26.12/$ds"
  if [ ! -e "$dest" ] && [ -n "$OT_MIRROR" ] && [ -d "$OT_MIRROR/$ds" ]; then
    ln -s "$OT_MIRROR/$ds" "$dest"; echo "link $dest -> $OT_MIRROR/$ds"
  fi
  for f in $files; do get "$OTURL/$ds/$f" "$dest/$f"; done
  have=$(find -L "$dest" -maxdepth 1 -name '*.parquet' -size +0 | wc -l)
  echo "have $dest ($have of $n parquet files)"
  [ "$have" -ge "$n" ] || { echo "ERROR: $ds incomplete" >&2; exit 1; }
done

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) did not answer" >&2; exit 1; fi
echo "fetch_data.sh: done"
