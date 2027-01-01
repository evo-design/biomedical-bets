#!/usr/bin/env bash
# Public inputs for the rasgef1c-microglia analysis. Run from the repository root:
#     bash analysis/rasgef1c-microglia/fetch_data.sh
#     CHECK_ONLY=1 bash analysis/rasgef1c-microglia/fetch_data.sh   # only check that every URL answers
# Destinations follow shared/paths.py: shared resources under ${BB_PUBLIC:-${BB_DATA:-data}/public}, files specific to
# this bet under ${BB_DATA:-data}/rasgef1c-microglia/dl. Files already present (with the expected size where given) are
# skipped. About 2 GB, almost all of it the microglia eQTL archive. Every input is open access.
# The CELLxGENE Census pull is not here: it is step 00_census_pull.py, run through SLURM by run_all.sh.
set -euo pipefail

DATA="${BB_DATA:-data}"
PUBLIC="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/rasgef1c-microglia/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
PY="${BB_PYTHON:-python3}"
mkdir -p "$PUBLIC/data/hpa" "$DL"

# fetch URL DEST [EXPECTED_BYTES]
fetch() {
    local url="$1" dest="$2" size="${3:-}"
    if [[ "$CHECK_ONLY" == "1" ]]; then
        local code
        code=$(curl -sL --retry 3 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
        case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; exit 1 ;; esac
        return
    fi
    if [[ -s "$dest" ]]; then
        if [[ -z "$size" || "$(stat -L -c %s "$dest")" == "$size" ]]; then
            echo "present: $dest"
            return
        fi
        echo "size mismatch, re-downloading: $dest"
    fi
    mkdir -p "$(dirname "$dest")"
    echo "downloading: $url"
    curl -fL --retry 10 --retry-delay 10 --retry-all-errors -C - -o "$dest.part" "$url"
    if [[ -n "$size" && "$(stat -c %s "$dest.part")" != "$size" ]]; then
        echo "ERROR: $dest.part has $(stat -c %s "$dest.part") bytes, expected $size" >&2
        exit 1
    fi
    mv "$dest.part" "$dest"
}

# ---- Human Protein Atlas, version 26 -----------------------------------------------------------------------------------
# Single-cell type table (nCPM per cell type, 20,162 genes x 155 cell types) and the immune-cell RNA data set (sorted
# blood cell types, nTPM).
fetch https://v26.proteinatlas.org/download/tsv/rna_single_cell_type.tsv.zip \
      "$PUBLIC/data/hpa/rna_single_cell_type.tsv.zip" 16426358
fetch https://v26.proteinatlas.org/download/tsv/rna_immune_cell.tsv.zip \
      "$PUBLIC/data/hpa/rna_immune_cell.tsv.zip" 2751254

# ---- Microglia eQTL summary statistics (Haglund et al. 2025, Zenodo record 13343729) ------------------------------------
# Full associations of the microglia single-nucleus eQTL map; only the chromosome 5 member is extracted and only rows for
# RASGEF1C are kept. A local copy of the archive may be linked to $DL/haglund/ beforehand to avoid the download.
HAG="$DL/haglund/Microglia_full_dataset.tar.gz"
fetch "https://zenodo.org/api/records/13343729/files/Microglia_full_dataset.tar.gz/content" "$HAG" 1869191340
if [[ "$CHECK_ONLY" != "1" && ! -s "$DL/haglund/chr5_RASGEF1C.csv" ]]; then
    echo "extracting RASGEF1C rows from the chromosome 5 member"
    tar -xzOf "$HAG" Microglia/Microglia_chr5_full_associations.csv.gz | gzip -dc \
        | awk -F, 'NR == 1 || $2 == "RASGEF1C"' > "$DL/haglund/chr5_RASGEF1C.csv.part"
    mv "$DL/haglund/chr5_RASGEF1C.csv.part" "$DL/haglund/chr5_RASGEF1C.csv"
fi

# ---- Web APIs: Snaptron (srav3h), Ensembl REST, GTEx portal v10 ---------------------------------------------------------
# Raw responses are cached under $DL/api/; see 00_fetch_api.py for the exact queries.
if [[ "$CHECK_ONLY" == "1" ]]; then
    fetch "https://snaptron.cs.jhu.edu/srav3h/samples?sfilter=study_title:SREBP" /dev/null
    fetch "https://rest.ensembl.org/lookup/symbol/homo_sapiens/RASGEF1C?content-type=application/json" /dev/null
    fetch "https://gtexportal.org/api/v2/dataset/" /dev/null
else
    "$PY" -I analysis/rasgef1c-microglia/00_fetch_api.py "$DL/api"
fi
echo "fetch_data.sh: done"
