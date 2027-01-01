#!/usr/bin/env bash
# Download the public inputs of the hsd1-mouse-potency analysis. Run from the repository root:
#   bash analysis/hsd1-mouse-potency/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/hsd1-mouse-potency/fetch_data.sh    # only check that every URL answers
# Files land under ${BB_DATA:-data}/hsd1-mouse-potency/. Existing files are kept, so a second run downloads nothing.
# Inputs (both open access):
#   - BindingDB_All.zip, the BindingDB snapshot deposited on Zenodo (record 14224599; 453,358,674 bytes;
#     md5 92249877c504b531b473a747e4e96ff8; the member BindingDB_All.tsv is dated December 19, 2023).
#   - ChEMBL release 37 as an SQLite database (EMBL-EBI; tarball about 5 GB, database 30 GB), used for the
#     human-versus-mouse potency panels and the 11beta-HSD1 assays.
# Cached copies of the same public files can be linked instead of downloaded: set BINDINGDB_LOCAL to a copy of the
# Zenodo zip (it is linked only if its md5 matches) and CHEMBL_LOCAL to an unpacked chembl_37.db.
set -euo pipefail
DATA="${BB_DATA:-data}"
OWN="$DATA/hsd1-mouse-potency"
CHECK_ONLY="${CHECK_ONLY:-0}"
BINDINGDB_LOCAL="${BINDINGDB_LOCAL:-}"
CHEMBL_LOCAL="${CHEMBL_LOCAL:-}"
BDB_URL=https://zenodo.org/api/records/14224599/files/BindingDB_All.zip/content
BDB_MD5=92249877c504b531b473a747e4e96ff8
CH_URL=https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_37/chembl_37_sqlite.tar.gz
mkdir -p "$OWN/chembl"

check() {
  code=$(curl -sIL -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; exit 1 ;; esac
}
if [ "$CHECK_ONLY" = "1" ]; then check "$BDB_URL"; check "$CH_URL"; exit 0; fi

# --- BindingDB (Zenodo 14224599) ---
Z="$OWN/BindingDB_All.zip"
if [ -s "$Z" ]; then
  echo "have $Z"
elif [ -n "$BINDINGDB_LOCAL" ] && [ -s "$BINDINGDB_LOCAL" ] && [ "$(md5sum < "$BINDINGDB_LOCAL" | cut -d' ' -f1)" = "$BDB_MD5" ]; then
  ln -s "$(readlink -f "$BINDINGDB_LOCAL")" "$Z"; echo "link $Z"
else
  echo "fetch $BDB_URL"
  curl -fL --retry 5 --retry-delay 20 -o "$Z.part" "$BDB_URL"
  mv "$Z.part" "$Z"
fi
[ "$(md5sum < "$Z" | cut -d' ' -f1)" = "$BDB_MD5" ] || { echo "md5 mismatch for $Z" >&2; exit 1; }

# --- ChEMBL 37 SQLite ---
DB="$OWN/chembl/chembl_37.db"
if [ -s "$DB" ]; then
  echo "have $DB"
elif [ -n "$CHEMBL_LOCAL" ] && [ -s "$CHEMBL_LOCAL" ]; then
  ln -s "$(readlink -f "$CHEMBL_LOCAL")" "$DB"; echo "link $DB"
else
  echo "fetch $CH_URL"
  curl -fL --retry 5 --retry-delay 20 -o "$OWN/chembl/chembl_37_sqlite.tar.gz" "$CH_URL"
  tar -xzf "$OWN/chembl/chembl_37_sqlite.tar.gz" -C "$OWN/chembl" --strip-components=2 chembl_37/chembl_37_sqlite/chembl_37.db
  rm "$OWN/chembl/chembl_37_sqlite.tar.gz"
fi
