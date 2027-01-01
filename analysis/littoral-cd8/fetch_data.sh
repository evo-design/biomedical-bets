#!/usr/bin/env bash
# Public inputs for the littoral-cd8 analysis. Run from the repository root:
#     bash analysis/littoral-cd8/fetch_data.sh
#     CHECK_ONLY=1 bash analysis/littoral-cd8/fetch_data.sh   # only check that every URL answers
# Destinations follow shared/paths.py: shared resources under ${BB_PUBLIC:-${BB_DATA:-data}/public}, files specific to
# this bet under ${BB_DATA:-data}/littoral-cd8/dl. Files already present with the expected size are skipped.
# About 3.3 GB in total, most of it the Tabula Sapiens spleen h5ad. Every input is open access.
set -euo pipefail

DATA="${BB_DATA:-data}"
PUBLIC="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/littoral-cd8/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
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
        if [[ -z "$size" || "$(stat -c %s "$dest")" == "$size" ]]; then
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

# ---- Human Protein Atlas, version 26 ------------------------------------------------------------------------------------
# Single-cell clusters per tissue (nCPM per cluster), the immune-cell RNA data set (sorted blood cell types, nTPM), and the
# normal-tissue immunohistochemistry annotations.
fetch https://v26.proteinatlas.org/download/tsv/rna_single_cell_cluster.tsv.zip \
      "$PUBLIC/data/hpa/rna_single_cell_cluster.tsv.zip" 203123283
fetch https://v26.proteinatlas.org/download/tsv/rna_immune_cell.tsv.zip \
      "$PUBLIC/data/hpa/rna_immune_cell.tsv.zip" 2751254
fetch https://v26.proteinatlas.org/download/tsv/normal_ihc_data.tsv.zip "$DL/hpa/normal_ihc_data_v26.tsv.zip"

# ---- GTEx release v10 (RNA-SeQC 2.4.2), open access ----------------------------------------------------------------------
GT=https://storage.googleapis.com/adult-gtex/bulk-gex/v10/rna-seq
fetch "$GT/tpms-by-tissue/gene_tpm_v10_spleen.gct.gz" "$DL/gtex_v10/gene_tpm_v10_spleen.gct.gz" 35885850
fetch "$GT/tpms-by-tissue/gene_tpm_v10_whole_blood.gct.gz" "$DL/gtex_v10/gene_tpm_v10_whole_blood.gct.gz" 84039414

# ---- CZ CELLxGENE Discover h5ad files (dataset version ids are fixed) ---------------------------------------------------
# Tabula Sapiens, spleen (doi:10.1126/science.abl4896); dataset version 5498457f-6a18-4766-b9a3-a2c8c4662703.
fetch https://datasets.cellxgene.cziscience.com/5498457f-6a18-4766-b9a3-a2c8c4662703.h5ad \
      "$DL/cxg/tabula_sapiens_spleen.h5ad" 2654711797
# Tabula Microcebus (mouse lemur), spleen; dataset version 038459b5-a2d5-49be-afe7-a52db60f01a3.
fetch https://datasets.cellxgene.cziscience.com/038459b5-a2d5-49be-afe7-a52db60f01a3.h5ad \
      "$DL/cxg/tabula_microcebus_spleen.h5ad" 75114943

# ---- Cynomolgus macaque spleen scRNA-seq (Qu et al. 2022 Nat Commun, GEO GSE196792, sample GSM5901088, one animal) ------
GEO=https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5901nnn/GSM5901088/suppl
fetch "$GEO/GSM5901088_Spleen_barcodes.tsv.gz" "$DL/cyno_spleen/GSM5901088_Spleen_barcodes.tsv.gz" 51331
fetch "$GEO/GSM5901088_Spleen_features.tsv.gz" "$DL/cyno_spleen/GSM5901088_Spleen_features.tsv.gz" 268604
fetch "$GEO/GSM5901088_Spleen_matrix.mtx.gz" "$DL/cyno_spleen/GSM5901088_Spleen_matrix.mtx.gz" 42260672

# ---- Mouse endothelial cells of 11 organs, including spleen (Kalucka et al. 2020 Cell, ArrayExpress E-MTAB-8077) ------
# Reprocessed by the EBI Single Cell Expression Atlas (unfiltered gene x cell counts and per-cell metadata). The https
# address of ftp.ebi.ac.uk did not answer from our cluster; plain http works.
SCEA=http://ftp.ebi.ac.uk/pub/databases/microarray/data/atlas/sc_experiments/E-MTAB-8077
fetch "$SCEA/E-MTAB-8077.aggregated_counts.mtx.gz" "$DL/mouse_ec/E-MTAB-8077.aggregated_counts.mtx.gz" 198959217
fetch "$SCEA/E-MTAB-8077.aggregated_counts.mtx_rows" "$DL/mouse_ec/E-MTAB-8077.aggregated_counts.mtx_rows" 1355916
fetch "$SCEA/E-MTAB-8077.aggregated_counts.mtx_cols" "$DL/mouse_ec/E-MTAB-8077.aggregated_counts.mtx_cols" 1385790
fetch "$SCEA/E-MTAB-8077.cell_metadata.tsv" "$DL/mouse_ec/E-MTAB-8077.cell_metadata.tsv" 20174287

# ---- Bgee 16.0 processed bulk RNA-seq (kallisto TPM, uniform pipeline per species) --------------------------------------
# Studies with both spleen and lymph node libraries. ERP003613 is the Human Protein Atlas tissue panel; SRP051959 is the
# Non-Human Primate Reference Transcriptome Resource (chimpanzee, cynomolgus macaque); SRP096937 and SRP410543 are
# cynomolgus macaque tissue panels.
BG=https://www.bgee.org/ftp/bgee_v16_0/download/processed_expr_values/rna_seq
for x in Homo_sapiens:ERP003613:107266719 Pan_troglodytes:SRP051959:11360712 \
         Macaca_fascicularis:SRP051959:17295659 Macaca_fascicularis:SRP096937:10822837 \
         Macaca_fascicularis:SRP410543:268159627; do
    IFS=: read -r sp ex sz <<< "$x"
    fetch "$BG/$sp/${sp}_RNA-Seq_read_counts_TPM_$ex.tsv.gz" "$DL/bgee/${sp}_RNA-Seq_read_counts_TPM_$ex.tsv.gz" "$sz"
done

# ---- MIBI-TOF tissue microarray (Liu et al. 2022 Lab Invest, doi:10.1038/s41374-022-00778-8), Zenodo record 5945388 ----
# Per-cell tables (Mesmer segmentation, size-normalised marker intensities) for six serial sections of 21 cores,
# including one spleen, three lymph node, four tonsil and two thymus cores. CC BY 4.0.
fetch "https://zenodo.org/api/records/5945388/files/DataTables.zip/content" "$DL/mibi/DataTables.zip" 65495275

# ---- Ensembl orthologues of the genes used in step 5 (REST API; the release is recorded in ensembl_info.json) -----------
ENS="https://rest.ensembl.org"
TGT="target_species=pan_troglodytes;target_species=macaca_fascicularis"
for s in CD8A CD8B CD8B2 KLRF1 STAB2 CD3E; do
    fetch "$ENS/homology/symbol/human/$s?type=orthologues;format=condensed;content-type=application/json;$TGT" \
          "$DL/ensembl/orth_$s.json"
done
fetch "$ENS/info/data?content-type=application/json" "$DL/ensembl/ensembl_info.json"
