#!/usr/bin/env bash
# Download every public input used by analysis/nt5c-orotidine.
#
# Destinations follow shared/paths.py:
#   DL     = ${BB_DATA:-data}/nt5c-orotidine/dl   inputs specific to this bet
#   PUBLIC = ${BB_PUBLIC:-${BB_DATA:-data}/public}   shared public resources (GENCODE v44)
# Run from the repository root. Files that already exist and are non-empty are skipped, so a second run only checks.
# All inputs are open access; none needs a login or a data access agreement.
#
#   bash analysis/nt5c-orotidine/fetch_data.sh                # download what is missing
#   CHECK_ONLY=1 bash analysis/nt5c-orotidine/fetch_data.sh   # only check that every source answers
#
# Inputs
#   GWAS Catalog harmonized summary statistics (GRCh38), read by remote tabix over plain HTTP for the window
#     chr17:74,850,000-75,550,000 around NT5C P68L (rs11541956, chr17:75,131,253 G>A), and for a short window around
#     the NT5C3A variant rs4316067 (chr7:33,041,902) in the orotidine and orotate files; accessions in the lists below;
#     and each study's metadata (sample size, ancestry) from the GWAS Catalog REST API v2.
#   eQTLGen phase I cis-eQTLs (Vosa et al. 2021), all SNP-gene pairs at FDR < 0.05 (323 MB). If EQTLGEN_MIRROR names
#     a directory that holds the same file, it is linked instead of downloaded.
#   1000 Genomes high-coverage (30x) phased panel, chr17:74,850,000-75,550,000 by remote tabix, and the pedigree.
#   Open Targets Platform release 26.12 parquet outputs: study, credible_set, credible_set_variant (about 4.4 GB in
#     all). If OT_MIRROR names a directory holding a complete mirror of the same release (same file names), each
#     dataset directory is linked to it instead of downloaded; links are checked against the server's file list.
#   GENCODE v44 annotation (gene track), shared in PUBLIC/raw.
# Needs curl, gzip and the tabix command (htslib; BB_TABIX to override).
set -euo pipefail

DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/nt5c-orotidine/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
TABIX="${BB_TABIX:-tabix}"
OTURL="http://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output"
OT_MIRROR="${OT_MIRROR:-}"
EQTLGEN_MIRROR="${EQTLGEN_MIRROR:-}"
GWAS=http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics
REGION="17:74850000-75550000"
REGION7="7:33036902-33046902"
FAILED=0
mkdir -p "$DL"/{gwas,gwas_nt5c3a,gwas_meta,eqtlgen,kg30x,opentargets_26.12} "$PUB/raw"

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
# stem:accession. CLSA plasma (Chen et al. 2023); Knight ADRC plasma, European ancestry (Yang et al. 2025); spinal
# fluid and brain (Wang et al. 2024); GCKD plasma and urine (Schlosser et al. 2023); NT5C protein on Olink in UK Biobank (summary statistics of Loya et
# al. 2025) and on SomaScan (Yang et al. 2025; Western et al. 2024). The SomaScan study of Sun et al. 2018 has no
# tabix index in the GWAS Catalog; its NT5C value is read from the Open Targets credible sets instead.
# otd = orotidine, ota = orotate, dho = dihydroorotate, urd = uridine, dur = 2'-deoxyuridine, m5u = 5-methyluridine.
OROT="clsa_otd:GCST90200681 knighteur_otd:GCST90615574 csf_otd:GCST90317996 brain_otd:GCST90318471
      gckdp_otd:GCST90265761 gckdu_otd:GCST90265762
      clsa_ota:GCST90200392 knighteur_ota:GCST90616479 csf_ota:GCST90318248 brain_ota:GCST90318976
      gckdp_ota:GCST90265759 gckdu_ota:GCST90265760"
OTHER="clsa_dho:GCST90200444 knighteur_dho:GCST90616528 gckdp_dho:GCST90265038 gckdu_dho:GCST90265039
       clsa_urd:GCST90200407 clsa_dur:GCST90200413 clsa_m5u:GCST90199783 gckdp_dur:GCST90264435
       gckdp_urd:GCST90266122 gckdu_urd:GCST90266123
       olink_nt5c:GCST90470092 yang_nt5c:GCST90617641 western_nt5c:GCST90421796"
STUDIES="$OROT $OTHER"
for s in $STUDIES; do
  tabix_region "$(gwas_url "${s#*:}")" "$REGION" "$DL/gwas/${s%%:*}.tsv"
done
# NT5C3A comparison locus (rs4316067) in the orotidine and orotate files
for s in $OROT; do
  tabix_region "$(gwas_url "${s#*:}")" "$REGION7" "$DL/gwas_nt5c3a/${s%%:*}.tsv"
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
KGVCF=$KG/working/20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.chr17.filtered.SNV_INDEL_SV_phased_panel.vcf.gz
get "$KG/20130606_g1k_3202_samples_ped_population.txt" "$DL/kg30x/20130606_g1k_3202_samples_ped_population.txt"
if [ "$CHECK_ONLY" = "1" ]; then
  check "$KGVCF.tbi"
elif [ ! -s "$DL/kg30x/kg_chr17_74.85_75.55.vcf.gz" ]; then
  tmp=$(mktemp -d)
  echo "tabix $KGVCF chr17:74850000-75550000"
  (cd "$tmp" && "$TABIX" -h "$KGVCF" chr17:74850000-75550000 | gzip -n > region.vcf.gz)
  mv "$tmp/region.vcf.gz" "$DL/kg30x/kg_chr17_74.85_75.55.vcf.gz"; rm -rf "$tmp"
else
  echo "have $DL/kg30x/kg_chr17_74.85_75.55.vcf.gz"
fi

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
