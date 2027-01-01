#!/usr/bin/env bash
# Download the public inputs of the rat-margin-caveats analysis. Run from the repository root:
#   bash analysis/rat-margin-caveats/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/rat-margin-caveats/fetch_data.sh    # only check that every URL answers
# Files land under ${BB_DATA:-data}/rat-margin-caveats/dl/. Existing files are kept, so a second run downloads nothing.
# All inputs are public: US labels (DailyMed structured product labels), EU product information and assessment reports
# (European Medicines Agency), FDA pharmacology reviews (Drugs@FDA), and the ChEMBL 37 SQLite database (EMBL-EBI).
# Labels change over time: the analysis records the version and date of each label it reads (results/documents.tsv).
# The page reports the versions current on December 27, 2026.
set -euo pipefail
DATA="${BB_DATA:-data}"
DL="$DATA/rat-margin-caveats/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
mkdir -p "$DL/labels" "$DL/ema" "$DL/fda" "$DL/chembl"
UA="Mozilla/5.0 (X11; Linux x86_64) research-download"

get() {  # get <url> <destination>; EMA answers HTTP 429 when asked too quickly, so wait and retry
  if [ "$CHECK_ONLY" = "1" ]; then
    for i in 1 2 3 4 5 6; do
      code=$(curl -sL -A "$UA" -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
      case "$code" in 200|206) echo "ok   $code  $1"; return ;; 429) sleep $((10 * i)) ;; *) break ;; esac
    done
    echo "FAIL $code  $1" >&2; exit 1
  fi
  if [ -s "$2" ]; then echo "have $2"; return; fi
  echo "fetch $1"
  curl -fsSL -A "$UA" --retry 8 --retry-delay 20 --retry-all-errors -o "$2.part" "$1"
  mv "$2.part" "$2"
  sleep 3
}

# --- US labels (DailyMed SPL XML and version metadata). Gemtesa = vibegron, Isturisa = osilodrostat; Myrbetriq =
#     mirabegron, Orgovyx = relugolix, and Orilissa = elagolix are comparators. ---
DM=https://dailymed.nlm.nih.gov/dailymed/services/v2/spls
for pair in gemtesa:25f21d25-14f8-4fda-91f6-7aa8b68aa1c8 isturisa:f3a5ec24-63c3-4d83-b1c0-6c550fbe7ae2 \
            myrbetriq:ba9e9e15-e666-4c56-9271-2e24739cfa2d orgovyx:077a92f6-9f1b-479a-87c7-c92b5db6aa9c \
            orilissa:a86757b3-09c5-fd3b-1223-244e94f50a66; do
  name=${pair%%:*}; setid=${pair##*:}
  get "$DM/$setid.xml" "$DL/labels/$name.xml"
  get "$DM/$setid/history.json" "$DL/labels/$name.history.json"
done

# --- EU product information (SmPC) and CHMP assessment reports; Obgemsa = vibegron, Isturisa = osilodrostat ---
EMA=https://www.ema.europa.eu/en/documents
get "$EMA/product-information/obgemsa-epar-product-information_en.pdf" "$DL/ema/obgemsa_smpc.pdf"
get "$EMA/product-information/isturisa-epar-product-information_en.pdf" "$DL/ema/isturisa_smpc.pdf"
get "$EMA/assessment-report/obgemsa-epar-public-assessment-report_en.pdf" "$DL/ema/obgemsa_epar.pdf"
get "$EMA/assessment-report/isturisa-epar-public-assessment-report_en.pdf" "$DL/ema/isturisa_epar.pdf"
get "$EMA/rmp-summary/obgemsa-epar-risk-management-plan_en.pdf" "$DL/ema/obgemsa_rmp.pdf"

# --- FDA pharmacology/toxicology reviews: NDA 213006 (vibegron) and NDA 212801 (osilodrostat) ---
FDA=https://www.accessdata.fda.gov/drugsatfda_docs/nda/2020
get "$FDA/213006Orig1s000PharmR.pdf" "$DL/fda/213006_PharmR.pdf"
get "$FDA/212801Orig1s000PharmR.pdf" "$DL/fda/212801_PharmR.pdf"

# --- ChEMBL 37 SQLite (tarball 5 GB; unpacked database 30 GB). A cached copy may be linked in place beforehand:
#     ln -s /path/to/chembl_37.db "$DL/chembl/chembl_37.db" ---
CH=https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_37/chembl_37_sqlite.tar.gz
if [ "$CHECK_ONLY" = "1" ]; then
  get "$CH" /dev/null
elif [ ! -s "$DL/chembl/chembl_37.db" ]; then
  get "$CH" "$DL/chembl/chembl_37_sqlite.tar.gz"
  tar -xzf "$DL/chembl/chembl_37_sqlite.tar.gz" -C "$DL/chembl" --strip-components=2 chembl_37/chembl_37_sqlite/chembl_37.db
  rm "$DL/chembl/chembl_37_sqlite.tar.gz"
else
  echo "have $DL/chembl/chembl_37.db"
fi
