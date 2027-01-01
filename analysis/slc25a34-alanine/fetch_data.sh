#!/usr/bin/env bash
# Download every public input used by analysis/slc25a34-alanine.
#
# Destination: DL = ${BB_DATA:-data}/slc25a34-alanine/dl (see shared/paths.py). Run from the repository root. Files that
# already exist and are non-empty are skipped, so a second run downloads nothing. All inputs are open access.
#
#   bash analysis/slc25a34-alanine/fetch_data.sh               # download what is missing (about 1.5 GB, mostly the
#                                                              # 249 UK Biobank gene-burden files)
#   CHECK_ONLY=1 bash analysis/slc25a34-alanine/fetch_data.sh  # only check that the sources answer
#
# Local copies: if BURDEN_CACHE names directories (colon-separated) that hold GWAS Catalog burden files named
# <accession>.tsv.gz, those files are linked instead of downloaded.
# Needs curl, tabix (htslib with remote-file support; BB_TABIX to override), mafft is used later by the analysis, and
# Python 3 (BB_PYTHON) with pandas.
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/slc25a34-alanine/dl"
A=analysis/slc25a34-alanine
CHECK_ONLY="${CHECK_ONLY:-0}"
BURDEN_CACHE="${BURDEN_CACHE:-}"
PY="${BB_PYTHON:-python3}"
PYBIN="$(dirname "$(command -v "$PY")")"
TABIX="${BB_TABIX:-$( [ -x "$PYBIN/tabix" ] && echo "$PYBIN/tabix" || command -v tabix )}"
UA="generic-research-client/1.0"
FAILED=0
mkdir -p "$DL"

check() {  # check URL: ask for the first byte
  local code
  code=$(curl -sL -A "$UA" --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

get() {  # get URL DEST [LOCAL_COPY]: plain download (or link to a local copy of the same public file)
  local url="$1" dest="$2" local_copy="${3:-}"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then return 0; fi
  mkdir -p "$(dirname "$dest")"
  if [ -n "$local_copy" ] && [ -s "$local_copy" ]; then ln -s "$(readlink -f "$local_copy")" "$dest"; return 0; fi
  echo "get  $url -> $dest"
  local attempt
  for attempt in 1 2 3 4 5 6 7 8; do   # the EBI server sometimes refuses connections or cuts transfers short
    if curl -fsSL -A "$UA" --retry 5 --retry-delay 20 --retry-connrefused -o "$dest.part" "$url"; then
      mv "$dest.part" "$dest"; return 0
    fi
    echo "  download attempt $attempt failed; retrying" >&2; rm -f "$dest.part"; sleep $((attempt * 20))
  done
  echo "download failed: $url" >&2; exit 1
}

api() {  # api URL DEST: JSON or text from a web API (GET)
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "api  $url -> $dest"
  curl -fsSL -A "$UA" --retry 10 --retry-delay 20 --retry-connrefused -H 'Accept: application/json' -o "$dest.part" "$url"
  [ -s "$dest.part" ] || { echo "empty response from $url" >&2; exit 1; }
  mv "$dest.part" "$dest"
}

region() {  # region URL DEST REGION [HEADER_LINE]: remote tabix query; the file's header goes on top
  local url="$1" dest="$2" reg="$3" hdr="${4:-}"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; check "$url.tbi"; return 0; fi
  if [ -s "$dest" ]; then return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "tabix $url $reg -> $dest"
  local tmp; tmp=$(mktemp -d)
  if [ -z "$hdr" ]; then
    curl -fsSL -A "$UA" --retry 10 --retry-delay 20 --retry-connrefused -r 0-65535 -o "$tmp/head.gz" "$url"
    "$PY" -I -c "import sys,zlib; d=zlib.decompressobj(31).decompress(open(sys.argv[1],'rb').read()); print(d.split(b'\n')[0].decode().lstrip('#'))" \
      "$tmp/head.gz" > "$dest.part"
  else
    printf '%s\n' "$hdr" > "$dest.part"
  fi
  local ok=0
  for attempt in 1 2 3 4 5 6; do   # servers sometimes refuse connections; retry with back-off
    if ( cd "$tmp" && "$TABIX" "$url" "$reg" > rows.tsv ); then ok=1; break; fi
    echo "  tabix attempt $attempt failed; retrying" >&2; sleep $((attempt * 15))
  done
  [ "$ok" = 1 ] || { echo "remote tabix failed for $url" >&2; exit 1; }
  [ -s "$tmp/rows.tsv" ] || { echo "remote tabix returned no rows for $url $reg" >&2; exit 1; }
  cat "$tmp/rows.tsv" >> "$dest.part"
  rm -rf "$tmp"
  mv "$dest.part" "$dest"
}

# ---------------------------------------------------------------- UK Biobank NMR gene-burden results (GWAS Catalog)
# Zoodsma et al. 2025 (Nature Genetics; PMID 41044249): REGENIE gene-burden tests of whole-exome variants against all
# 249 Nightingale NMR measures in 434,646 people of British ancestry, without polygenic-score adjustment. One file per
# measure; burden_studies.tsv lists the 249 accessions, traits, and URLs.
while IFS=$'\t' read -r acc trait url; do
  lc=""
  IFS=':' read -ra dirs <<< "$BURDEN_CACHE"
  for d in "${dirs[@]:-}"; do [ -n "$d" ] && [ -s "$d/$acc.tsv.gz" ] && { lc="$d/$acc.tsv.gz"; break; }; done
  get "$url" "$DL/burden/$acc.tsv.gz" "$lc"
done < <(tail -n +2 "$A/burden_studies.tsv")

# ---------------------------------------------------------------- GWAS Catalog harmonized summary statistics (GRCh38)
EBI=http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics
ebi_url() { local acc="$1" n lo hi; n=${acc#GCST}; lo=$(( (10#$n - 1) / 1000 * 1000 + 1 )); hi=$(( lo + 999 ));
  echo "$EBI/GCST${lo}-GCST${hi}/$acc/harmonised/$acc.h.tsv.gz"; }
# UK Biobank exome-wide single-variant results for alanine (Zoodsma et al. 2025; GCST90497090), across SLC25A34.
region "$(ebi_url GCST90497090)" "$DL/gwascat/GCST90497090_exwas_alanine.tsv" 1:15730000-15745000
# UK Biobank imputed genome-wide alanine (GCST90497095) and the 33-cohort NMR meta-analysis without UK Biobank
# (Karjalainen et al. 2024; alanine GCST90301943), chr1:15.60-15.90 Mb.
region "$(ebi_url GCST90497095)" "$DL/gwascat/GCST90497095_gwas_alanine.tsv" 1:15600000-15900000
region "$(ebi_url GCST90301943)" "$DL/gwascat/GCST90301943_meta_alanine.tsv" 1:15600000-15900000
# The same meta-analysis for 13 further measures, at R233W (1:15738693) and the common variant rs3817269 (1:15729869).
while read -r acc trait; do
  region "$(ebi_url "$acc")" "$DL/gwascat/${acc}_meta_${trait}.tsv" 1:15729869-15738693
done <<'EOF'
GCST90302073 pyruvate
GCST90301990 lactate
GCST90301965 glutamine
GCST90301967 glycine
GCST90301949 citrate
GCST90301948 3-hydroxybutyrate
GCST90301942 acetone
GCST90301964 glucose
GCST90301952 creatinine
GCST90301974 histidine
GCST90301987 isoleucine
GCST90301994 leucine
GCST90302122 valine
EOF

# ---------------------------------------------------------------- METSIM metabolome PheWeb (Finnish men, Metabolon)
api "https://pheweb.org/metsim-metab/api/variant/1-15738693-C-T" "$DL/metsim/r233w.json"

# ---------------------------------------------------------------- Ensembl REST: R233W allele frequencies (gnomAD)
api "https://rest.ensembl.org/variation/human/rs150136696?pops=1;content-type=application/json" "$DL/ensembl/rs150136696.json"
# SLC25A34 one-to-one orthologs in mammals (taxon 40674) with protein sequences.
api "https://rest.ensembl.org/homology/symbol/human/SLC25A34?type=orthologues;target_taxon=40674;sequence=protein;aligned=0;content-type=application/json" \
    "$DL/ensembl/slc25a34_mammal_orthologs.json"
# Exons and coding start and end of the canonical SLC25A34 transcript, to place the GTEx splicing QTL intron.
api "https://rest.ensembl.org/lookup/id/ENST00000294454?expand=1;content-type=application/json" "$DL/ensembl/ENST00000294454.json"
# Variant Effect Predictor annotation of the SLC25A34 variants in the exome-wide file (POST of the variant list).
if [ "$CHECK_ONLY" = "1" ]; then check "https://rest.ensembl.org/info/ping?content-type=application/json"
else "$PY" "$A/00_vep.py" "$DL/gwascat/GCST90497090_exwas_alanine.tsv" "$DL/ensembl/vep_exwas.json"; fi

# ---------------------------------------------------------------- UniProt: reviewed human SLC25 carriers
api "https://rest.uniprot.org/uniprotkb/stream?format=fasta&query=%28organism_id%3A9606%29%20AND%20%28reviewed%3Atrue%29%20AND%20%28%28gene%3ASLC25A%2A%29%20OR%20%28gene%3AUCP%2A%29%20OR%20%28gene%3AMTCH%2A%29%29" \
    "$DL/uniprot/slc25_human_reviewed.fasta"

# ---------------------------------------------------------------- AlphaFold DB: SLC25A34 model and AlphaMissense scores
get https://alphafold.ebi.ac.uk/files/AF-Q6PIV7-F1-model_v6.pdb "$DL/afdb/AF-Q6PIV7-F1-model_v6.pdb"
get https://alphafold.ebi.ac.uk/files/AF-Q6PIV7-F1-aa-substitutions.csv "$DL/afdb/AF-Q6PIV7-F1-aa-substitutions.csv"

# ---------------------------------------------------------------- GTEx portal API v2 (release v8)
GTX=https://gtexportal.org/api/v2
V=chr1_15729869_G_A_b38   # rs3817269
G=ENSG00000162461.7       # SLC25A34
api "$GTX/association/singleTissueEqtl?variantId=$V&datasetId=gtex_v8&itemsPerPage=1000" "$DL/gtex/eqtl_rs3817269.json"
api "$GTX/association/singleTissueSqtl?variantId=$V&datasetId=gtex_v8&itemsPerPage=1000" "$DL/gtex/sqtl_rs3817269.json"
api "$GTX/expression/medianGeneExpression?gencodeId=$G&datasetId=gtex_v8&itemsPerPage=1000" "$DL/gtex/median_slc25a34.json"
for t in Muscle_Skeletal Liver Kidney_Cortex; do
  api "$GTX/association/dyneqtl?gencodeId=$G&variantId=$V&tissueSiteDetailId=$t&datasetId=gtex_v8" "$DL/gtex/dyneqtl_rs3817269_$t.json"
done

# ---------------------------------------------------------------- FinnGen release 12 (remote tabix)
FG=https://storage.googleapis.com/finngen-public-data-r12/summary_stats
FGH="chrom	pos	ref	alt	rsids	nearest_genes	pval	mlogp	beta	sebeta	af_alt	af_alt_cases	af_alt_controls"
get "$FG/finngen_R12_manifest.tsv" "$DL/finngen/finngen_R12_manifest.tsv"
for ep in T2D T2D_WIDE KELA_DIAB_INSUL_EXMORE E4_OBESITY E4_HYPERCHOL I9_HYPTENS I9_CHD NAFLD K11_LIVER \
          N14_CHRONKIDNEYDIS DM_NEPHROPATHY M13_GOUT; do
  region "$FG/release/finngen_R12_$ep.gz" "$DL/finngen/${ep}_r233w.tsv" 1:15738693-15738693 "$FGH"
done
region "$FG/release/finngen_R12_T2D.gz" "$DL/finngen/T2D_rs3817269.tsv" 1:15729869-15729869 "$FGH"

# ---------------------------------------------------------------- Pan-UK Biobank (GRCh37; R233W is 1:16065188 C>T)
region "https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files/phecode-250.2-both_sexes.tsv.bgz" \
    "$DL/panukb/phecode-250.2_r233w.tsv" 1:16065188-16065188

if [ "$CHECK_ONLY" = "1" ] && [ "$FAILED" -gt 0 ]; then echo "$FAILED sources failed" >&2; exit 1; fi
echo "fetch_data.sh: done"
