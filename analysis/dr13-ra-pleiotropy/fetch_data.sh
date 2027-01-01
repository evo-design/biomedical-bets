#!/usr/bin/env bash
# Download every public input used by analysis/dr13-ra-pleiotropy (about 75 MB once filtered).
#
# Destination: DL = ${BB_DATA:-data}/dr13-ra-pleiotropy. Run from the repository root. Files that already exist and are
# non-empty are kept, so a second run downloads nothing. LOCAL_CACHE may name a colon-separated list of directories
# laid out like DL; a file found there under the same relative path is copied instead of downloaded. By default it
# points at the inputs of the sibling page anti-il1a-olink, which uses the same 1000 Genomes, chain and DBDS files.
#
#   bash analysis/dr13-ra-pleiotropy/fetch_data.sh
#
# Needs curl, tabix and bgzip (htslib; remote tabix reads only the needed blocks of the indexed FinnGen and Pan-UKB
# files), gzip and awk. DBDS_DIR may point to a directory holding IL1a_caab_GWAS.tsv.gz from the DBDS archive;
# otherwise the 12.5 GB archive is downloaded from Zenodo and unpacked with 7z.
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/dr13-ra-pleiotropy"
LOCAL_CACHE="${LOCAL_CACHE:-$DATA/anti-il1a-olink}"
TABIX="${TABIX:-tabix}"
BGZIP="${BGZIP:-bgzip}"
KG=http://ftp.1000genomes.ebi.ac.uk/vol1/ftp
FG=https://storage.googleapis.com/finngen-public-data-r12/summary_stats
PU=https://pan-ukb-us-east-1.s3.amazonaws.com
mkdir -p "$DL"/{kg,chain,dbds,finngen,panukb}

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

# ---- UCSC liftOver chain (hg19 to hg38)
get https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz chain/hg19ToHg38.over.chain.gz \
    3830230bea2d5850e61b088edb25ec667eeb08df555a53ec3ac25c2a3542302d

# ---- DBDS anti-IL-1alpha IgG GWAS (von Stemann et al. 2026; Zenodo 10.5281/zenodo.19483219, CC BY 4.0, GRCh38):
# rows on chr6 28.0-34.5 Mb of the whole-cohort file
if [ ! -s "$DL/dbds/IL1a_mhc.tsv.gz" ] && ! from_cache dbds/IL1a_mhc.tsv.gz; then
  DBDS_DIR="${DBDS_DIR:-$DL/dbds/archive}"
  if [ ! -s "$DBDS_DIR/IL1a_caab_GWAS.tsv.gz" ]; then
    mkdir -p "$DBDS_DIR"
    curl -fL --retry 4 -C - -o "$DBDS_DIR/cytokine_autoantibody_summary_statistics.7z" \
      https://zenodo.org/api/records/19483219/files/cytokine_autoantibody_summary_statistics.7z/content
    (cd "$DBDS_DIR" && 7z e -y cytokine_autoantibody_summary_statistics.7z 'IL1a_caab_GWAS.tsv.gz' -r)
  fi
  zcat "$(find "$DBDS_DIR" -name IL1a_caab_GWAS.tsv.gz | head -1)" \
    | awk -F'\t' 'NR==1 || ($1=="6" && $2>=28000000 && $2<=34500000)' | gzip -n > "$DL/dbds/IL1a_mhc.tsv.gz.part"
  mv "$DL/dbds/IL1a_mhc.tsv.gz.part" "$DL/dbds/IL1a_mhc.tsv.gz"
fi

# ---- FinnGen release 12 (Kurki et al. 2023; GRCh38): manifest with case counts, and the HLA class II window
# 6:32.40-32.72 Mb of each endpoint
get "$FG/finngen_R12_manifest.tsv" finngen/finngen_R12_manifest.tsv \
    730fc3f54f6a73d37dc6fc9c6a0fd13159f4134bbc274e93c4db980f93120772
for ep in M13_RHEUMA RHEUMA_SEROPOS_STRICT RHEUMA_SERONEG M13_GOUT L12_HIDRADENITISSUP I9_PERICARD I9_CHD I9_MI_STRICT \
          K11_UC_STRICT2 L12_PSORIASIS J10_ASTHMA_EXMORE; do
  [ -s "$DL/finngen/$ep.tsv.gz" ] && continue
  from_cache "finngen/$ep.tsv.gz" && continue
  echo "tabix FinnGen $ep"
  tmp="$DL/finngen/tmp_$ep"; mkdir -p "$tmp"
  (cd "$tmp" && "$TABIX" -h "$FG/release/finngen_R12_$ep.gz" 6:32400000-32720000 | gzip -n > "../$ep.tsv.gz.part")
  mv "$DL/finngen/$ep.tsv.gz.part" "$DL/finngen/$ep.tsv.gz"; rm -rf "$tmp"
done

# ---- Pan-UK Biobank (GRCh37): phenotype manifest, and three SNPs (rs116067873, rs7451882, rs13207893) per phecode.
# The flat files have no '#' header, so the first line is read from the first compressed block; the tabix indexes sit
# in a separate folder and are fetched next to the query.
get "$PU/sumstats_release/phenotype_manifest.tsv.bgz" panukb/phenotype_manifest.tsv.bgz \
    58343c50b06be5cee7a56a1d1a38c30065aa4321a8d8e6b3471d971e0a5b812c
for code in 714.1 274.1 705.3 420.2 411 411.2 411.4 555.2 696.4; do
  rel="panukb/phecode-$code.tsv"
  [ -s "$DL/$rel" ] && continue
  from_cache "$rel" && continue
  echo "tabix Pan-UKB phecode $code"
  f="phecode-$code-both_sexes.tsv.bgz"
  tmp="$DL/panukb/tmp_$code"; mkdir -p "$tmp"
  (cd "$tmp" && curl -fsL --retry 4 -o "$f.tbi" "$PU/sumstats_flat_files_tabix/$f.tbi" \
    && { curl -fsL -r 0-65535 "$PU/sumstats_flat_files/$f" | gunzip 2>/dev/null | head -1 || true; } > header \
    && "$TABIX" "$PU/sumstats_flat_files/$f" 6:32569953-32569953 6:32580692-32580692 6:32586922-32586922 > rows \
    && cat header rows > "../phecode-$code.tsv.part")
  head -c 3 "$DL/$rel.part" | grep -q '^chr' || { echo "unexpected Pan-UKB header for $code" >&2; exit 1; }
  mv "$DL/$rel.part" "$DL/$rel"; rm -rf "$tmp"
done
echo "fetch_data: done"
