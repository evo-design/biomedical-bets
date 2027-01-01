#!/usr/bin/env bash
# Download every public input of the polya-brakes analysis. Run from the repository root:
#   bash analysis/polya-brakes/fetch_data.sh
# Files land under ${BB_DATA:-data}/public/ (shared resources) and ${BB_DATA:-data}/polya-brakes/ (this bet), which is
# where shared/paths.py and common.py look for them. Existing files are kept.
#
# Junction counts themselves are not downloaded here: 02_fetch_snaptron.py and 07_living_tissue.py query the Snaptron
# web API (https://snaptron.cs.jhu.edu/, compilations gtexv2 and srav3h) gene by gene and cache the responses under
# ${BB_DATA:-data}/polya-brakes/snaptron/.
set -euo pipefail

DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
OWN="$DATA/polya-brakes"
mkdir -p "$PUB/raw" "$PUB/data/clingen" "$PUB/data/hg38_annotations" "$PUB/hg38" \
         "$OWN/polyasite" "$OWN/polyadb/extracted" "$OWN/tools" "$OWN/snaptron/living" "$OWN/snaptron/nmd_metadata"

get() {  # get <url> <destination>
  if [ -s "$2" ]; then echo "have $2"; return; fi
  echo "fetch $1"
  curl -fL --retry 3 -o "$2.part" "$1"
  mv "$2.part" "$2"
}

# GENCODE release 44 (GRCh38), comprehensive gene annotation (md5 of our copy ee330cfe6d0654ba9b9cf434d5c1bfb1)
get https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz \
    "$PUB/raw/gencode_v44_annotation.gtf.gz"

# ClinGen gene curation list, GRCh38. This file is updated continuously; the analysis used the version dated
# 22 Dec 2026 (header line 2; md5 ee8adb7fcf751751efb77281542ec1ff). A later download will differ slightly.
get https://ftp.clinicalgenome.org/ClinGen_gene_curation_list_GRCh38.tsv \
    "$PUB/data/clingen/ClinGen_gene_curation_list_GRCh38.tsv"

# UCSC RepeatMasker track for hg38 (Alu filter)
get https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/rmsk.txt.gz \
    "$PUB/data/hg38_annotations/rmsk.txt.gz"

# UCSC hg38 genome (sequence context and translation of truncated reading frames); pyfaidx builds the .fai index
if [ ! -s "$PUB/hg38/hg38.fa" ]; then
  get https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz "$PUB/hg38/hg38.fa.gz"
  gunzip "$PUB/hg38/hg38.fa.gz"
fi

# PolyASite 2.0 atlas, GRCh38 (Ensembl 96 annotation) (md5 of our copy d78001b7c10b8fe7e2c847aa32e86425).
# The server did not answer a HEAD request when this script was last checked (23 Dec 2026); retry later if it fails.
get https://polyasite.unibas.ch/download/atlas/2.0/GRCh38.96/atlas.clusters.2.0.GRCh38.96.bed.gz \
    "$OWN/polyasite/atlas.clusters.2.0.GRCh38.96.bed.gz"

# PolyA_DB v3.2, human (hg19 coordinates; lifted to hg38 by common.lift_polyadb) (md5 f7024ba6b78a36285e872f860c2040d5)
get https://exon.apps.wistar.org/polya_db/v3/download/3.2/human_pas.zip "$OWN/polyadb/human_pas.zip"
if [ ! -s "$OWN/polyadb/extracted/human.PAS.txt" ]; then
  unzip -o -j "$OWN/polyadb/human_pas.zip" -d "$OWN/polyadb/extracted"
fi

# UCSC liftOver (Linux x86_64 binary) and the hg19-to-hg38 chain
get https://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64/liftOver "$OWN/tools/liftOver"
chmod +x "$OWN/tools/liftOver"
get https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz "$OWN/tools/hg19ToHg38.over.chain.gz"

# Snaptron gtexv2 sample metadata (GTEx v8 runs with tissue SMTSD, ischaemic time SMTSISCH, RNA integrity SMRIN)
# (md5 7ff9505f8b98ac2a4b280ce565b2e3f7)
get https://snaptron.cs.jhu.edu/data/gtexv2/samples.tsv "$OWN/snaptron/gtexv2_samples.tsv"

# Snaptron srav3h sample metadata used to choose the living-tissue cohorts in 07_living_tissue.py. Each query matches
# study titles; the file name is the query with every non-alphanumeric character replaced by "_" (as 07 expects).
srav3h_samples() {  # srav3h_samples <sfilter query> <destination>
  if [ -s "$2" ]; then echo "have $2"; return; fi
  local q
  q=$(python3 -c 'import urllib.parse, sys; print(urllib.parse.quote(sys.argv[1]))' "$1")
  curl -fsL --retry 3 -o "$2" "https://snaptron.cs.jhu.edu/srav3h/samples?sfilter=$q"
}
for q in 'study_title:cardiomyocytes' 'study_title:"heart failure"' 'study_title:"dilated cardiomyopathy"' \
         'study_title:"left ventricle"' 'study_title:"temporal lobe epilepsy"' 'study_title:"cortical neurons"' \
         'study_title:"human brain"' 'study_title:"fetal brain"' 'study_title:"arrhythmogenic"' \
         'study_title:"hypertrophic cardiomyopathy"' 'study_title:"neurons derived"' 'study_title:"cortical organoids"'; do
  f=$(printf '%s\n' "$q" | tr -c 'A-Za-z0-9' '_')
  srav3h_samples "$q" "$OWN/snaptron/living/$f.tsv"
done

# Snaptron srav3h sample metadata from which the paired NMD-inhibition designs in nmd_design.json were picked by hand
# (provenance only; no script reads these files).
for q in 'study_title:UPF1' 'study_title:nonsense-mediated' 'study_title:NMD' 'study_abstract:UPF1' 'study_title:SMG1' \
         'study_title:SMG6' 'study_title:cycloheximide' 'study_title:UPF2' 'study_title:UPF3B' \
         'study_title:"nonsense mediated"'; do
  f=$(printf '%s\n' "$q" | tr -c 'A-Za-z0-9' '_')
  srav3h_samples "$q" "$OWN/snaptron/nmd_metadata/$f.tsv"
done

echo "done"
