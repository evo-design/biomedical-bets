#!/usr/bin/env bash
# Download the public input of the chembl-species-gaps analysis. Run from the repository root:
#   bash analysis/chembl-species-gaps/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/chembl-species-gaps/fetch_data.sh    # only check that the URL answers
# The file lands under ${BB_DATA:-data}/chembl-species-gaps/. An existing file is kept, so a second run downloads nothing.
# Input (open access): ChEMBL release 37 as an SQLite database (EMBL-EBI; tarball about 5 GB, database about 30 GB).
# A cached copy of the same public file can be linked instead of downloaded: set CHEMBL_LOCAL to an unpacked chembl_37.db.
set -euo pipefail
DATA="${BB_DATA:-data}"
OWN="$DATA/chembl-species-gaps"
CHECK_ONLY="${CHECK_ONLY:-0}"
CHEMBL_LOCAL="${CHEMBL_LOCAL:-}"
CH_URL=https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_37/chembl_37_sqlite.tar.gz
mkdir -p "$OWN/chembl"

check() {
  code=$(curl -sIL -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; exit 1 ;; esac
}
if [ "$CHECK_ONLY" = "1" ]; then check "$CH_URL"; exit 0; fi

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
