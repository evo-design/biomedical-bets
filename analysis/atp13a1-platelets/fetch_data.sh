#!/usr/bin/env bash
# Download every public input used by analysis/atp13a1-platelets.
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/atp13a1-platelets/dl
# Run from the repository root. Files that already exist and are non-empty are skipped, so a second run downloads
# nothing. All inputs are public summary statistics served by public web APIs or open buckets; none needs a login or
# a data access agreement. About 15 MB in total.
#
#   bash analysis/atp13a1-platelets/fetch_data.sh
#
# Sources:
#   Genebass browser API (UK Biobank exomes)    https://main.genebass.org/api/...          (00_fetch_api.py)
#   Ensembl REST (1000 Genomes phase 3 LD)      https://rest.ensembl.org/...                (00_fetch_api.py)
#   GTEx portal API v2 (release v8 eQTLs)       https://gtexportal.org/api/v2/...           (00_fetch_api.py)
#   IMPC statistical results (mouse)            https://www.ebi.ac.uk/mi/impc/solr/...      (00_fetch_api.py)
#   Pan-UK Biobank GWAS summary statistics (per-ancestry flat files, GRCh37; platelet count 30080, plateletcrit
#   30090), rows within 1 Mb of ATP13A1 read by remote tabix query from the public bucket:
#     https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files/continuous-<field>-both_sexes-irnt.tsv.bgz
#   To keep the whole files instead (about 1.5 GB each), download those URLs and their .tbi indexes.
#
# Needs curl, tabix (htslib; BB_TABIX to override) and Python 3 with the standard library (BB_PYTHON).
set -euo pipefail
A=analysis/atp13a1-platelets
DATA="${BB_DATA:-data}"
DL="$DATA/atp13a1-platelets/dl"
PY="${BB_PYTHON:-python3}"
TABIX="${BB_TABIX:-tabix}"

# ATP13A1, GRCh37 19:19,756,007-19,774,502 (Ensembl), +-1 Mb
REGION="19:18756007-20774502"
PANUKB=https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files
mkdir -p "$DL/panukb"
for f in 30080 30090; do
  dest="$DL/panukb/continuous-$f-both_sexes-irnt_atp13a1_1Mb.tsv"
  if [ -s "$dest" ]; then echo "have $dest"; continue; fi
  url="$PANUKB/continuous-$f-both_sexes-irnt.tsv.bgz"
  tmp=$(mktemp -d)
  echo "tabix $url $REGION -> $dest"
  # header: the first line of the file (column names, not prefixed with #)
  curl -fsSL --retry 10 --retry-delay 20 --retry-all-errors -r 0-65535 "$url" -o "$tmp/head.gz"
  "$PY" -c "import sys,zlib; d=zlib.decompressobj(31).decompress(open(sys.argv[1],'rb').read()); sys.stdout.write(d.decode().split('\n',1)[0]+'\n')" "$tmp/head.gz" > "$tmp/out.tsv"
  # htslib downloads the .tbi index into the working directory, so run it inside the temporary directory
  (cd "$tmp" && "$TABIX" "$url" "$REGION") >> "$tmp/out.tsv"
  n=$(($(wc -l < "$tmp/out.tsv") - 1))
  if [ "$n" -lt 1000 ]; then echo "too few rows ($n) from $url" >&2; exit 1; fi
  mv "$tmp/out.tsv" "$dest"; rm -rf "$tmp"
done

"$PY" "$A/00_fetch_api.py"
echo "fetch_data.sh: done"
