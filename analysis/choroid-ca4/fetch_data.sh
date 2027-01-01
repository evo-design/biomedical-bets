#!/usr/bin/env bash
# Public inputs of the choroid-ca4 analysis. Run from the repository root:
#     bash analysis/choroid-ca4/fetch_data.sh
#     CHECK_ONLY=1 bash analysis/choroid-ca4/fetch_data.sh   # only check that every URL answers
# Files land under ${BB_DATA:-data}/choroid-ca4/. Files already present with the expected size are kept, so a second
# run downloads nothing. About 0.9 GB from GEO. Every input is open access.
#
# The CELLxGENE Census endothelial pull (DATA/choroid-ca4/census/) is also a cached download, but it needs the
# cellxgene_census package and several hours on a compute node, so run_all.sh submits it (00_census_pull.py and
# 00_census_meta.py) only when DATA/choroid-ca4/census/DONE is missing. Census release 2025-11-08 (long-term support).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/choroid-ca4/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
mkdir -p "$DL"/{voigt2019,voigt2022,walchli2024}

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
    echo "downloading: $url"
    curl -fL --retry 10 --retry-delay 10 --retry-all-errors -o "$dest.part" "$url"
    if [[ -n "$size" && "$(stat -c %s "$dest.part")" != "$size" ]]; then
        echo "ERROR: $dest.part has $(stat -c %s "$dest.part") bytes, expected $size" >&2
        exit 1
    fi
    mv "$dest.part" "$dest"
}
geo() {  # geo GSM FILE DESTDIR : one supplementary file of a GEO sample
    local gsm="$1" f="$2" dir="$3"
    fetch "https://ftp.ncbi.nlm.nih.gov/geo/samples/${gsm:0:7}nnn/$gsm/suppl/$f" "$dir/$f"
}

# ---- Voigt et al. 2019 (PNAS), GEO GSE135922: human RPE/choroid, 7 donors, macular and peripheral punches -----------
# Per-sample log-normalized expression tables with the authors' cluster labels (donors 4-7 enriched for CD31+ cells).
for s in GSM4037981_macula_donor_1 GSM4037982_macula_donor_2 GSM4037983_macula_donor_3 \
         GSM4037984_peripheral_donor_1 GSM4037985_peripheral_donor_2 GSM4037986_peripheral_donor_3 \
         GSM4037987_macula_donor_4_enriched GSM4037988_macula_donor_5_enriched GSM4037989_macula_donor_6_enriched \
         GSM4037990_macula_donor_7_enriched GSM4037991_peripheral_donor_4_enriched GSM4037992_peripheral_donor_5_enriched \
         GSM4037993_peripheral_donor_6_enriched GSM4037994_peripheral_donor_7_enriched; do
    geo "${s%%_*}" "${s}_expression.tsv.gz" "$DL/voigt2019"
done

# ---- Voigt et al. 2022 (Hum Mol Genet), GEO GSE183320: human choroid, CD31-enriched, 21 donors (raw counts) ----------
for s in GSM5659235_donor_1_control GSM5659236_donor_2_control GSM5659237_donor_3_control GSM5659238_donor_4_control \
         GSM5659239_donor_5_control GSM5659240_donor_6_control GSM5659241_donor_7_control GSM5659242_donor_8_control \
         GSM5659243_donor_9_control GSM5659244_donor_10_control GSM5659245_donor_11_nAMD GSM5659246_donor_12_AMD \
         GSM5659247_donor_13_AMD GSM5659248_donor_14_AMD GSM5659249_donor_15_AMD GSM5659250_donor_16_AMD \
         GSM5659251_donor_17_AMD GSM5659252_donor_18_nAMD GSM5659253_donor_19_AMD GSM5659254_donor_20_AMD \
         GSM5659255_donor_21_AMD; do
    geo "${s%%_*}" "${s}_counts.csv.gz" "$DL/voigt2022"
done

# ---- Walchli et al. 2024 (Nature), GEO GSE256493: the 11 adult temporal-lobe samples (10x filtered matrices) -------
for s in GSM8101534_Epilepsy_26112018 GSM8101535_Epilepsy_13122018 GSM8101536_temporal_lobe_20190219 \
         GSM8101537_TLE_19_03_2019 GSM8101538_TL_10-10-2019_ECs GSM8101539_TL_27-01-2020_EC \
         GSM8101593_TL_patient9_EC_1 GSM8101594_TL_patient9_EC_2 GSM8101597_TL_patient7_EC \
         GSM8101598_TL_patient10_EC_1 GSM8101599_TL_patient10_EC_2; do
    for part in barcodes.tsv.gz features.tsv.gz matrix.mtx.gz; do
        geo "${s%%_*}" "${s}_${part}" "$DL/walchli2024"
    done
done
echo "fetch_data.sh: done"
