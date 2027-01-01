#!/usr/bin/env bash
# Download every public input used by analysis/anti-il1a-olink (about 230 MB once filtered).
#
# Destination: DL = ${BB_DATA:-data}/anti-il1a-olink. Run from the repository root. Files that already exist and are
# non-empty are kept, so a second run downloads nothing. LOCAL_CACHE may name a colon-separated list of directories
# laid out like DL; a file found there under the same relative path is copied instead of downloaded.
#
#   bash analysis/anti-il1a-olink/fetch_data.sh
#
# Needs curl, tabix and bgzip (htslib; remote tabix reads only the needed blocks of the indexed GWAS Catalog files),
# gzip and awk. DBDS_DIR may point to a directory holding the seven whole-cohort members *_caab_GWAS.tsv.gz of the
# DBDS archive; otherwise the 12.5 GB archive is downloaded from Zenodo and unpacked with 7z.
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/anti-il1a-olink"
LOCAL_CACHE="${LOCAL_CACHE:-}"
TABIX="${TABIX:-tabix}"
BGZIP="${BGZIP:-bgzip}"
GWAS=http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics
KG=http://ftp.1000genomes.ebi.ac.uk/vol1/ftp
mkdir -p "$DL"/{kg,chain,krishna,pylib,dbds,gc,full,imgt}

from_cache() {  # from_cache RELPATH : copy DL/RELPATH from the first LOCAL_CACHE directory that has it
  local rel="$1" d
  IFS=':' read -r -a dirs <<< "$LOCAL_CACHE"
  for d in "${dirs[@]}"; do
    if [ -n "$d" ] && [ -s "$d/$rel" ]; then cp "$d/$rel" "$DL/$rel"; echo "copy $d/$rel"; return 0; fi
  done
  return 1
}

get() {  # get URL RELPATH [SHA256]
  local url="$1" rel="$2" sha="${3:-}"
  if [ -s "$DL/$rel" ]; then return 0; fi
  if ! from_cache "$rel"; then
    echo "get  $url"
    curl -fL --retry 4 --retry-delay 10 -o "$DL/$rel.part" "$url"
    mv "$DL/$rel.part" "$DL/$rel"
  fi
  if [ -n "$sha" ] && [ "$(sha256sum "$DL/$rel" | cut -d' ' -f1)" != "$sha" ]; then
    echo "checksum mismatch for $rel" >&2; exit 1
  fi
}

gcst_dir() {  # GWAS Catalog directory of an accession
  local n=${1#GCST}; n=$((10#$n)); local lo=$(( (n - 1) / 1000 * 1000 + 1 ))
  printf "%s/GCST%08d-GCST%08d/%s" "$GWAS" "$lo" $((lo + 999)) "$1"
}

# ---- 1000 Genomes phase 3: sample panel, HLA types (Abi-Rached et al. 2018) and MHC genotypes (GRCh37)
get "$KG/release/20130502/integrated_call_samples_v3.20130502.ALL.panel" kg/panel.txt \
    b4023dc6ee2d62ee89c8d4d347db4d348e65518d66d346574cdae7a4bbd76858
get "$KG/data_collections/HLA_types/20181129_HLA_types_full_1000_Genomes_Project_panel.txt" kg/hla_types.txt \
    570b5cc5523273826a5695452f18b77f8742e568e1e35a34aed5d2a313472e8e
if [ ! -s "$DL/kg/chr6_mhc.vcf.gz" ] && ! from_cache kg/chr6_mhc.vcf.gz; then
  echo "tabix 1000 Genomes chr6 6:28477797-33448354"
  "$TABIX" -h "$KG/release/20130502/ALL.chr6.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz" \
      6:28477797-33448354 | "$BGZIP" -c > "$DL/kg/chr6_mhc.vcf.gz.part"
  mv "$DL/kg/chr6_mhc.vcf.gz.part" "$DL/kg/chr6_mhc.vcf.gz"
fi

# ---- IPD-IMGT/HLA release 3.66.0 DQB1 protein alignment (the residue at DQB1 position 71 of each allele)
get https://raw.githubusercontent.com/ANHIG/IMGTHLA/v3.66.0-alpha/alignments/DQB1_prot.txt imgt/DQB1_prot.txt \
    9a0e481999b3eedd0ac536fc48b285bfb0215253901d24a88878508ac05edadd

# ---- UCSC liftOver chain (hg19 to hg38)
get https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz chain/hg19ToHg38.over.chain.gz \
    3830230bea2d5850e61b088edb25ec667eeb08df555a53ec3ac25c2a3542302d

# ---- Krishna et al. 2024 (Nature Communications, doi 10.1038/s41467-024-50583-8), Supplementary Data 1-21 (zip). The publisher's server may
# refuse scripted downloads; if so, download the file in a browser from the article page and place it in DL/krishna/.
get "https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-024-50583-8/MediaObjects/41467_2024_50583_MOESM4_ESM.zip" \
    krishna/41467_2024_50583_MOESM4_ESM.zip 1b00fe5ff865e600d72e8fadb41021dce55a4f3e756137920907b4b3edf5874c

# ---- xlrd 2.0.1 (pure Python, reads the Excel 97 tables); the pinned wheel is imported directly by 02_assoc.py
get https://files.pythonhosted.org/packages/a6/0c/c2a72d51fe56e08a08acc85d13013558a2d793028ae7385448a6ccdfae64/xlrd-2.0.1-py2.py3-none-any.whl \
    pylib/xlrd-2.0.1-py2.py3-none-any.whl 6a33ee89877bd9abc1158129f6e94be74e2679636b8a205b43b85206c3f0bbdd

# ---- DBDS anti-cytokine autoantibody GWAS (von Stemann et al. 2026; Zenodo 10.5281/zenodo.19483219, CC BY 4.0,
# GRCh38): rows on chr6 28.0-34.5 Mb of the seven whole-cohort files
TRAITS="IL1a IL10 IL6 GMCSF IFNa IFNb IFNg"
need_dbds=0
for t in $TRAITS; do [ -s "$DL/dbds/${t}_mhc.tsv.gz" ] || from_cache "dbds/${t}_mhc.tsv.gz" || need_dbds=1; done
if [ "$need_dbds" = 1 ]; then
  DBDS_DIR="${DBDS_DIR:-$DL/dbds/archive}"
  if [ ! -s "$DBDS_DIR/IL1a_caab_GWAS.tsv.gz" ]; then
    mkdir -p "$DBDS_DIR"
    curl -fL --retry 4 -C - -o "$DBDS_DIR/cytokine_autoantibody_summary_statistics.7z" \
      https://zenodo.org/api/records/19483219/files/cytokine_autoantibody_summary_statistics.7z/content
    (cd "$DBDS_DIR" && 7z e -y cytokine_autoantibody_summary_statistics.7z '*_caab_GWAS.tsv.gz' -r)
  fi
  for t in $TRAITS; do
    [ -s "$DL/dbds/${t}_mhc.tsv.gz" ] && continue
    zcat "$(find "$DBDS_DIR" -name "${t}_caab_GWAS.tsv.gz" | head -1)" \
      | awk -F'\t' 'NR==1 || ($1=="6" && $2>=28000000 && $2<=34500000)' | gzip -n > "$DL/dbds/${t}_mhc.tsv.gz.part"
    mv "$DL/dbds/${t}_mhc.tsv.gz.part" "$DL/dbds/${t}_mhc.tsv.gz"
  done
fi

# ---- GWAS Catalog harmonised files (GRCh38), MHC (6:28.0-34.5 Mb) and IL1A cis (2:112.27-113.28 Mb) windows
#      label                accession      study
LIST="LOYA_IL1A GCST90469569
LOYA_IL1B GCST90469570
LOYA_IL1RN GCST90469576
LOYA_IL18 GCST90469567
LOYA_IL18BP GCST90469564
LOYA_IL18R1 GCST90469565
LOYA_IL18RAP GCST90469566
LOYA_IL1R1 GCST90469571
LOYA_IL1R2 GCST90469572
LOYA_IL1RAP GCST90469573
LOYA_IL1RL1 GCST90469574
LOYA_IL1RL2 GCST90469575
LOYA_IL33 GCST90469592
LOYA_IL36A GCST90469594
LOYA_IL36G GCST90469595
SCALLOP_IL1A GCST90274805
SCALLOP_IL18 GCST90274803
SCALLOP_IL18R1 GCST90274804
SCALLOP_IL33 GCST90274812
SOREMEKUN_IL1A GCST90648194
CAKIR_IL1A_early GCST90809104
CAKIR_IL1A_mid GCST90809151
THAREJA_IL1A GCST90162159"
# LOYA: UK Biobank Olink (Loya et al. 2025); SCALLOP: SCALLOP Olink inflammation panel (Zhao et al. 2023);
# SOREMEKUN: Olink, continental Africans (Soremekun et al. 2026); CAKIR: bead immunoassay in pregnancy (Cakir et al.
# 2026); THAREJA: SomaScan, Qatar Genome Programme (Thareja et al. 2023)
header_line() {  # header_line URL: first line of a remote gzip file, read from its first 60 kB
  # The byte range ends mid-stream, so gunzip reports a truncated file and head closes the pipe early; pipefail is
  # off inside this substitution, and an empty header stops the script instead.
  local hdr
  hdr=$(set +o pipefail; curl -sL -r 0-60000 "$1" | gunzip 2>/dev/null | head -1)
  [ -n "$hdr" ] || { echo "could not read the header of $1" >&2; return 1; }
  printf '%s\n' "$hdr"
}
while read -r lab acc; do
  [ -s "$DL/gc/$lab.mhc.tsv" ] && [ -s "$DL/gc/$lab.cis.tsv" ] && [ -s "$DL/gc/$lab.header" ] && continue
  from_cache "gc/$lab.mhc.tsv" && from_cache "gc/$lab.cis.tsv" && from_cache "gc/$lab.header" && continue
  u="$(gcst_dir "$acc")/harmonised/$acc.h.tsv.gz"
  echo "tabix $lab $acc"
  (cd "$DL/gc" && curl -fsL --retry 4 -o "$acc.h.tsv.gz.tbi" "$u.tbi" \
    && header_line "$u" > "$lab.header" \
    && "$TABIX" "$u" 6:28000000-34500000 > "$lab.mhc.tsv" \
    && "$TABIX" "$u" 2:112273900-113284600 > "$lab.cis.tsv" && rm -f "$acc.h.tsv.gz.tbi")
done <<< "$LIST"

# ---- SomaScan files without a usable index: download, keep the MHC and IL1A cis windows
region() {  # region RELPATH URL BUILD
  local rel="$1" url="$2" build="$3" tmp
  [ -s "$DL/$rel" ] && return 0
  from_cache "$rel" && return 0
  tmp="$DL/full/tmp.$$"
  curl -fL --retry 4 -o "$tmp" "$url"
  if [ "$build" = 38 ]; then cond='($1=="6" && $2>=28000000 && $2<=34500000) || ($1=="2" && $2>=112273900 && $2<=113284600)'
  else cond='($1=="6" && $2>=28400000 && $2<=33500000) || ($1=="2" && $2>=113031500 && $2<=114042200)'; fi
  case "$url" in *.gz) zcat "$tmp" ;; *) cat "$tmp" ;; esac | awk -F'\t' "NR==1 || $cond" > "$DL/$rel.part"
  case "$rel" in *.gz) gzip -n "$DL/$rel.part" && mv "$DL/$rel.part.gz" "$DL/$rel" ;; *) mv "$DL/$rel.part" "$DL/$rel" ;; esac
  rm -f "$tmp"
}
region full/YANG_EUR_IL1A.region.tsv "$(gcst_dir GCST90621891)/GCST90621891.tsv.gz" 38              # Knight ADRC (Yang et al. 2025)
region full/KORA_IL1A.region.tsv "$(gcst_dir GCST90101160)/GCST90101160_buildGRCh37.tsv.gz" 37      # KORA (Suhre et al. 2017)
region full/AGES_IL1A.region.tsv.gz "$(gcst_dir GCST90088784)/GCST90088784_buildGRCh37.tsv" 37      # AGES (Gudjonsson et al. 2022)
region full/INTERVAL_IL1A.region.tsv.gz "$(gcst_dir GCST90241573)/GCST90241573_GRCh37.tsv.gz" 37    # INTERVAL (Sun et al. 2018)
echo "fetch_data: done"
