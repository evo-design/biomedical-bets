#!/usr/bin/env bash
# Download the ClinVar releases used by analysis/clinvar-vus-partners.
#   bash analysis/clinvar-vus-partners/fetch_data.sh        (run from the repository root)
# Destination: ${BB_DATA:-data}/clinvar-vus-partners/raw/. Files that already exist and are non-empty are kept.
#
# Monthly tab-delimited releases from the NCBI ClinVar archive (the first release of each month): variant_summary
# (one row per variant and assembly, with the aggregate classification and review status) and submission_summary
# (one row per submitted record, with its classification, review status, collection method, submitter, and SCV
# accession and version), for December 2020, December 2022, January 2025, and December 2026 (released December 3,
# 2026). NCBI moves older months into a folder per year, so both locations are tried. About 1.8 GB in total.
# The sha256 of the copies we analyzed is checked at the end.
set -euo pipefail
DATA="${BB_DATA:-data}"
D="$DATA/clinvar-vus-partners/raw"
mkdir -p "$D"
BASE="https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/archive"

get() {  # get FILE YEAR
  local f="$1" y="$2" dest="$D/$1"
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  for url in "$BASE/$y/$f" "$BASE/$f"; do
    echo "get  $url -> $dest"
    if curl -sfL --retry 3 --retry-delay 10 -o "$dest.part" "$url"; then mv "$dest.part" "$dest"; return 0; fi
  done
  echo "could not download $f" >&2
  exit 1
}

for m in 2020-12 2022-12 2025-01 2026-12; do
  get "variant_summary_$m.txt.gz" "${m%-*}"
  get "submission_summary_$m.txt.gz" "${m%-*}"
done

cd "$D"
sha256sum -c <<'SUMS'
c0a58a61189e56dc173b5c54a738f82ef8c0b28c3c32db98d40f152f181b72c3  variant_summary_2020-12.txt.gz
c974b5a83b9059b6df10b7b064eedc47d0ea7f4dea1021cdbd2857f467a74e76  submission_summary_2020-12.txt.gz
5efe6aba151cacb7ebe9c555d5b1be29fce53ee4118a86989bb226660f7d8efa  variant_summary_2022-12.txt.gz
c587672e851fb8d75b56fbae186ac53a8cc9eb1cc83814c42c1bc26ec3d80b7b  submission_summary_2022-12.txt.gz
931322c5b576e4d46c82b2e275ef0920661ef9c39c1acf62ed48e6756f24d7aa  variant_summary_2025-01.txt.gz
72e4e545d66ad46d2c009e2ccc83270d5eeb55873cceb9f9401f018420c74aba  submission_summary_2025-01.txt.gz
7d914c8f4bb038110e3a3f79ae6771459a0c4df5b457f72a484fd16cc0cbf647  variant_summary_2026-12.txt.gz
26f6dc6b700a0a519ccabf6a3c24f8159d99a6f94a9f79265058c7335427e7c2  submission_summary_2026-12.txt.gz
SUMS
