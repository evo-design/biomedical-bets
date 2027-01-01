#!/usr/bin/env bash
# Download every public input used by analysis/rp1-arg793gly. Run from the repository root:
#   bash analysis/rp1-arg793gly/fetch_data.sh                # download what is missing
#   CHECK_ONLY=1 bash analysis/rp1-arg793gly/fetch_data.sh   # only check that every URL answers
# Destination follows shared/paths.py: DL = ${BB_DATA:-data}/rp1-arg793gly/dl. Existing non-empty files are kept, so
# a cached copy may be linked in place and a second run downloads nothing. Responses of web APIs (NCBI Datasets,
# NCBI E-utilities, Ensembl VEP, gnomAD) are saved once and reused; the copies used were retrieved on
# December 26-27, 2026. All inputs are open access.
#
# Inputs
#   1. NCBI Datasets: RefSeq orthologs of human RP1 (Gene ID 6101) in mammals (taxon 40674), and every annotated
#      protein isoform of those genes (FASTA).
#      NCBI taxonomy dataset reports of those species, and the UniProt record of human RP1 (P56715).
#   2. Bowhead whale genome project (bowhead-whale.org; Keane et al. 2015): predicted proteins and genome scaffolds.
#      The bowhead has no NCBI annotation.
#   3. UCSC hg38 447-way (Zoonomia and primates) species tree, the Cactus 447-way genome alignment around RP1 codons
#      786-800 (UCSC API), and phyloP447way base-wise conservation (bigWig, 10 GB).
#   4. ClinVar: variant records (VCV XML) for RP1 p.Arg793Gly (VCV 3028102) and p.Arg793Lys (VCV 1998511), and the
#      variant_summary table (copy dated December 22, 2026).
#   5. AlphaFold DB model AF-P56715-F1 (v6): per-residue confidence (pLDDT) and AlphaMissense scores of every
#      possible substitution in RP1.
#   6. Ensembl VEP REST: SIFT, PolyPhen-2, CADD, REVEL, and AlphaMissense for chr8:54626259 A>G (GRCh38).
#   7. gnomAD GraphQL API: the variant in gnomAD v4.1 (GRCh38) and v2.1.1 and ExAC (GRCh37, chr8:55538819 A>G).
#   8. AnAge build 15 (maximum longevity and adult body mass), for the lifespan regression.
#   9. GENCODE release 44 comprehensive annotation (GRCh38): the RP1 MANE Select coding exons (ENST00000220676), for
#      per-codon phyloP.
# The species panel of the lifespan regression is lifespan_species.tsv in this folder; its residue calls come from
# steps 01 and 02, so it needs no download.
set -euo pipefail
cd "$(dirname "$0")/../.."   # repository root
DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/rp1-arg793gly/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0
UA="Mozilla/5.0 (X11; Linux x86_64)"
PY="${BB_PYTHON:-python3}"

check() {
  local code
  code=$(curl -sL -A "$UA" --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL -A "$UA" --retry 8 --retry-delay 15 --retry-all-errors -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

post_json() {  # post_json URL BODY DEST
  local url="$1" body="$2" dest="$3"
  if [ "$CHECK_ONLY" = "1" ]; then echo "skip POST check $url"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "post $url -> $dest"
  curl -fsSL --retry 8 --retry-delay 15 --retry-all-errors -H 'Content-Type: application/json' \
    -d "$body" -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# 1. NCBI Datasets orthologs and their proteins
NDS=https://api.ncbi.nlm.nih.gov/datasets/v2
get "$NDS/gene/id/6101/orthologs?taxon_filter=40674&page_size=1000" "$DL/ncbi/rp1_orthologs_mammalia.json"
if [ "$CHECK_ONLY" != "1" ]; then
  body=$($PY -c "import json,sys; d=json.load(open(sys.argv[1])); ids=sorted(int(r['gene']['gene_id']) for r in d['reports']); print(json.dumps({'gene_ids': ids, 'include_annotation_type': ['FASTA_PROTEIN']}))" "$DL/ncbi/rp1_orthologs_mammalia.json")
  post_json "$NDS/gene/download" "$body" "$DL/ncbi/rp1_orthologs_protein.zip"
fi

# NCBI taxonomy (order and family labels, lineages) for every ortholog species plus the bowhead (taxon 27602)
if [ "$CHECK_ONLY" != "1" ]; then
  taxa=$($PY -c "import json,sys; d=json.load(open(sys.argv[1])); print(','.join(str(t) for t in sorted({int(r['gene']['tax_id']) for r in d['reports']} | {27602})))" "$DL/ncbi/rp1_orthologs_mammalia.json")
  get "$NDS/taxonomy/taxon/$taxa/dataset_report" "$DL/ncbi/taxonomy_dataset_report.json"
fi

# UniProt record of human RP1 (domain coordinates)
get "https://rest.uniprot.org/uniprotkb/P56715.json" "$DL/uniprot/P56715.json"

# 2. Bowhead whale (Keane et al. 2015 assembly and annotation; cached copies may be linked)
BW=http://www.bowhead-whale.org/static/downloads
get "$BW/bowhead_whale_proteins.zip" "$DL/bowhead/bowhead_whale_proteins.zip"
get "$BW/bowhead_whale_scaffolds.zip" "$DL/bowhead/bowhead_whale_scaffolds.zip"

# 3. UCSC 447-way tree and phyloP (the bigWig is 10 GB; a cached copy may be linked; md5 checked in 04_variant.py)
UCSC=https://hgdownload.soe.ucsc.edu/goldenPath/hg38
get "$UCSC/cactus447way/hg38.447way.scientificNames.nh.txt" "$DL/ucsc/hg38.447way.scientificNames.nh.txt"
get "$UCSC/phyloP447way/md5sum.txt" "$DL/ucsc/phyloP447way_md5sum.txt"
get "$UCSC/phyloP447way/hg38.phyloP447way.bw" "$DL/ucsc/hg38.phyloP447way.bw"

# 3b. UCSC 447-way Cactus alignment block(s) around RP1 codons 786-800 (UCSC API JSON of the bigMaf track)
get "https://api.genome.ucsc.edu/getData/track?genome=hg38;track=cactus447way;chrom=chr8;start=54626237;end=54626282" \
  "$DL/ucsc/cactus447way_chr8_54626237_54626282.json"

# 4. ClinVar
EU=https://eutils.ncbi.nlm.nih.gov/entrez/eutils
get "$EU/efetch.fcgi?db=clinvar&rettype=vcv&is_variationid&id=3028102" "$DL/clinvar/vcv_3028102.xml"
get "$EU/efetch.fcgi?db=clinvar&rettype=vcv&is_variationid&id=1998511" "$DL/clinvar/vcv_1998511.xml"
get https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz "$PUB/raw/clinvar_variant_summary.txt.gz"

# 5. AlphaFold DB and AlphaMissense (served to browser user agents only)
AF=https://alphafold.ebi.ac.uk/files
get "$AF/AF-P56715-F1-confidence_v6.json" "$DL/alphafold/AF-P56715-F1-confidence_v6.json"
get "$AF/AF-P56715-F1-aa-substitutions.csv" "$DL/alphafold/AF-P56715-F1-aa-substitutions.csv"

# 6. Ensembl VEP REST
get "https://rest.ensembl.org/vep/human/region/8:54626259-54626259:1/G?AlphaMissense=1&CADD=1&REVEL=1&canonical=1&mane=1&content-type=application/json" \
  "$DL/vep/rp1_c2377AG_vep.json"

# 7. gnomAD GraphQL (GRCh38 for v4; GRCh37 for v2.1.1 and ExAC)
GQ=https://gnomad.broadinstitute.org/api
q4='{"query":"{ variant(variantId: \"8-54626259-A-G\", dataset: gnomad_r4) { variant_id exome { ac an } genome { ac an } } }"}'
q2='{"query":"{ variant(variantId: \"8-55538819-A-G\", dataset: gnomad_r2_1) { variant_id exome { ac an } genome { ac an } } }"}'
qe='{"query":"{ variant(variantId: \"8-55538819-A-G\", dataset: exac) { variant_id exome { ac an } } }"}'
post_json "$GQ" "$q4" "$DL/gnomad/gnomad_r4_8-54626259-A-G.json"
post_json "$GQ" "$q2" "$DL/gnomad/gnomad_r2_1_8-55538819-A-G.json"
post_json "$GQ" "$qe" "$DL/gnomad/exac_8-55538819-A-G.json"

# 8. AnAge build 15 (shared copy)
get https://genomics.senescence.info/species/dataset.zip "$PUB/raw/anage_species_dataset.zip"

# 9. GENCODE release 44 (shared copy)
get https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz \
  "$PUB/raw/gencode_v44_annotation.gtf.gz"

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) did not answer" >&2; exit 1; fi
echo "fetch_data.sh: done"
