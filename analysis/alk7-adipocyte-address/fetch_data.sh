#!/usr/bin/env bash
# Download every public input used by analysis/alk7-adipocyte-address.
#
# Destination: DL = ${BB_DATA:-data}/alk7-adipocyte-address. Run from the repository root. Files that already exist
# and are non-empty are kept. All inputs are open access (no login or data access agreement).
#
#   bash analysis/alk7-adipocyte-address/fetch_data.sh                # download what is missing (about 1.0 GB)
#   CHECK_ONLY=1 bash analysis/alk7-adipocyte-address/fetch_data.sh   # only check that every URL answers
#
# Local copies: HPA_CACHE (a directory holding the HPA v26 zips under their HPA names), GEO_CACHE (the GEO GSE176171
# files under their GEO names), UNIPROT_CACHE (uniprot_human_sp.tsv.gz in the layout written below) and SURFY_CACHE
# (table_S3_surfaceome.xlsx) are linked instead of downloaded when they hold a file of the expected size.
# The HPA single-cell cluster file is also looked for in the shared public folder (${BB_PUBLIC:-$DATA/public}/data/hpa).
set -euo pipefail

DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/alk7-adipocyte-address"
CHECK_ONLY="${CHECK_ONLY:-0}"
HPA_CACHE="${HPA_CACHE:-}"
GEO_CACHE="${GEO_CACHE:-}"
UNIPROT_CACHE="${UNIPROT_CACHE:-}"
SURFY_CACHE="${SURFY_CACHE:-}"
FAILED=0
mkdir -p "$DL"

get() {  # get URL DEST [LOCAL_COPY [EXPECTED_BYTES]]
  local url="$1" dest="$2" local_copy="${3:-}" bytes="${4:-}"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; FAILED=$((FAILED + 1)) ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then return 0; fi
  mkdir -p "$(dirname "$dest")"
  if [ -n "$local_copy" ] && [ -s "$local_copy" ]; then
    if [ -z "$bytes" ] || [ "$(stat -L -c %s "$local_copy")" = "$bytes" ]; then
      ln -s "$(readlink -f "$local_copy")" "$dest"
      return 0
    fi
    echo "local copy $local_copy has an unexpected size; downloading instead" >&2
  fi
  echo "get  $url -> $dest"
  curl -fsSL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  if [ -n "$bytes" ] && [ "$(stat -c %s "$dest.part")" != "$bytes" ]; then
    echo "size mismatch for $url" >&2; exit 1
  fi
  mv "$dest.part" "$dest"
}

# ---------------------------------------------------------------- Human Protein Atlas, release 26 (10 November 2026)
HPA=https://v26.proteinatlas.org/download/tsv
hpa_local() { if [ -n "$HPA_CACHE" ]; then echo "$HPA_CACHE/$1"; elif [ -s "$PUB/data/hpa/$1" ]; then echo "$PUB/data/hpa/$1"; fi; }
get "$HPA/rna_single_cell_cluster.tsv.zip" "$DL/hpa/rna_single_cell_cluster.tsv.zip" "$(hpa_local rna_single_cell_cluster.tsv.zip)" 203123283
get "$HPA/normal_ihc_data.tsv.zip"         "$DL/hpa/normal_ihc_data.tsv.zip"         "$(hpa_local normal_ihc_data.tsv.zip)" 5617166
get "$HPA/ms_tissue.tsv.zip"               "$DL/hpa/ms_tissue.tsv.zip"               "$(hpa_local ms_tissue.tsv.zip)" 2215153
get "$HPA/dvp_cell_type.tsv.zip"           "$DL/hpa/dvp_cell_type.tsv.zip"           "$(hpa_local dvp_cell_type.tsv.zip)" 3104067

# ---------------------------------------------------------------- Emont et al. 2022, GEO GSE176171 (human 10x snRNA-seq)
GEO=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE176nnn/GSE176171/suppl
get "$GEO/GSE176171_Hs10X.counts.mtx.gz"          "$DL/geo/GSE176171_Hs10X.counts.mtx.gz"          "${GEO_CACHE:+$GEO_CACHE/GSE176171_Hs10X.counts.mtx.gz}" 774265254
get "$GEO/GSE176171_Hs10X.counts.barcodes.tsv.gz" "$DL/geo/GSE176171_Hs10X.counts.barcodes.tsv.gz" "${GEO_CACHE:+$GEO_CACHE/GSE176171_Hs10X.counts.barcodes.tsv.gz}" 659346
get "$GEO/GSE176171_Hs10X.counts.features.tsv.gz" "$DL/geo/GSE176171_Hs10X.counts.features.tsv.gz" "${GEO_CACHE:+$GEO_CACHE/GSE176171_Hs10X.counts.features.tsv.gz}" 233057
get "$GEO/GSE176171_cell_metadata.tsv.gz"         "$DL/geo/GSE176171_cell_metadata.tsv.gz"         "${GEO_CACHE:+$GEO_CACHE/GSE176171_cell_metadata.tsv.gz}" 28423178

# ---------------------------------------------------------------- SURFY in silico surfaceome (Bausch-Fluck et al. 2018)
get "https://wollscheidlab.org/SURFY/table_S3_surfaceome.xlsx" "$DL/surfy/table_S3_surfaceome.xlsx" \
    "${SURFY_CACHE:+$SURFY_CACHE/table_S3_surfaceome.xlsx}" 6864772

# ---------------------------------------------------------------- UniProtKB/Swiss-Prot human, release 2026_04
# The REST stream serves the current release; the release is recorded in uniprot_release.txt. Our copy is 2026_04
# (4 November 2026, 20,429 entries). A later release may move a few genes in or out of the surface list.
UNIPROT_URL='https://rest.uniprot.org/uniprotkb/stream?compressed=true&format=tsv&query=%28organism_id%3A9606%29%20AND%20%28reviewed%3Atrue%29&fields=accession,id,gene_primary,gene_names,protein_name,length,cc_subcellular_location,ft_topo_dom,ft_transmem,ft_intramem,ft_lipid,ft_signal'
U="$DL/uniprot/uniprot_human_sp.tsv.gz"
if [ "$CHECK_ONLY" = "1" ]; then
  get "${UNIPROT_URL/stream?compressed=true&/search?size=1&}" "$U"
elif [ ! -s "$U" ]; then
  mkdir -p "$DL/uniprot"
  if [ -n "$UNIPROT_CACHE" ] && [ -s "$UNIPROT_CACHE/uniprot_human_sp.tsv.gz" ]; then
    ln -s "$(readlink -f "$UNIPROT_CACHE/uniprot_human_sp.tsv.gz")" "$U"
    echo "2026_04" > "$DL/uniprot/uniprot_release.txt"
  else
    echo "get  UniProt REST stream -> $U"
    curl -fsS --retry 3 -D "$DL/uniprot/headers.txt" -o "$U.part" "$UNIPROT_URL"
    mv "$U.part" "$U"
    grep -i '^x-uniprot-release:' "$DL/uniprot/headers.txt" | tr -d '\r' | awk '{print $2}' > "$DL/uniprot/uniprot_release.txt"
  fi
fi
[ "$CHECK_ONLY" = "1" ] || echo "UniProt release: $(cat "$DL/uniprot/uniprot_release.txt")"

if [ "$CHECK_ONLY" = "1" ]; then
  echo "$FAILED URL(s) failed"
  [ "$FAILED" = "0" ]
fi
