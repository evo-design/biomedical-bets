#!/usr/bin/env bash
# Download the public inputs of alk2-hepatocyte-ratio into $BB_DATA/alk2-hepatocyte-ratio (default data/alk2-hepatocyte-ratio).
# Run from the repository root. Existing files are kept, so a second run downloads nothing.
set -euo pipefail
D="${BB_DATA:-data}/alk2-hepatocyte-ratio"
UA='Mozilla/5.0 (compatible; research-data-client/1.0)'
mkdir -p "$D"/{hpa,gtex,gse190756,gse325522}

get() {   # get <url> <out>: plain download (small or generated files); keeps an existing non-empty file
    local url="$1" out="$2"
    [[ -s "$out" ]] && return 0
    curl -sSfL --retry 5 --retry-delay 10 -m 1800 -A "$UA" -o "$out.tmp" "$url"
    mv "$out.tmp" "$out"; echo "ok $out"
}

getr() {  # getr <url> <out>: large file; resume until the server reports the end
    local url="$1" out="$2"
    if [[ -s "$out" && ! -f "$out.part" ]]; then return 0; fi
    touch "$out.part"
    for i in $(seq 1 40); do
        code=$(curl -sS -L -C - -m 1800 -A "$UA" -w '%{http_code}' -o "$out" "$url" || true)
        if [[ "$code" == "416" ]]; then rm -f "$out.part"; echo "ok $out"; return 0; fi
        sleep 3
    done
    echo "FAILED $url" >&2; exit 1
}

# 1. Human Protein Atlas version 26 (current in December 2026): single-cell type table (nCPM per gene and cell type),
#    and the gene entries of ACVR1 and BMPR1A (XML, with the annotated immunostaining level per tissue cell type)
get https://v26.proteinatlas.org/download/tsv/rna_single_cell_type.tsv.zip "$D/hpa/rna_single_cell_type.tsv.zip"
get https://v26.proteinatlas.org/ENSG00000115170.xml "$D/hpa/ENSG00000115170_ACVR1.xml"
get https://v26.proteinatlas.org/ENSG00000107779.xml "$D/hpa/ENSG00000107779_BMPR1A.xml"

# 2. GTEx v8 median gene TPM per tissue
get https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz \
    "$D/gtex/GTEx_v8_gene_median_tpm.gct.gz"

# 3. GEO GSE190756: liver and heart RNA-seq of rodent, mole, and shrew species (salmon gene values; the liver files
#    cover 24 species and 94 libraries) and its sample sheet
getr https://ftp.ncbi.nlm.nih.gov/geo/series/GSE190nnn/GSE190756/suppl/GSE190756_RAW.tar "$D/gse190756/GSE190756_RAW.tar"
get "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE190756&targ=gsm&form=text&view=brief" "$D/gse190756/gsm_brief.txt"
if [[ ! -f "$D/gse190756/UNPACKED" ]]; then
    tar -xf "$D/gse190756/GSE190756_RAW.tar" -C "$D/gse190756" --wildcards '*Liver*'
    touch "$D/gse190756/UNPACKED"
fi

# 4. GEO GSE325522: bulk RNA-seq raw counts of many organs of cynomolgus macaque, dog, pig, mouse, and rat
getr https://ftp.ncbi.nlm.nih.gov/geo/series/GSE325nnn/GSE325522/suppl/GSE325522_zoomap_rcnt_all_samples1.csv.gz \
    "$D/gse325522/GSE325522_zoomap_rcnt_all_samples1.csv.gz"

# 5. CZ CELLxGENE Census (release 2025-11-08): hepatocytes of human and mouse liver. This pull is run by run_all.sh as
#    a SLURM step (01_census_pull.py) and cached in $D/census/.
echo "fetch_data.sh: inputs in $D"
