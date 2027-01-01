#!/usr/bin/env bash
# Download the public documents used for the case studies into DATA/impossible-survival-numbers/documents/.
# Run from the repository root: bash analysis/impossible-survival-numbers/fetch_data.sh
# Files that are already present are not downloaded again; SHA-256 sums are written to documents/SHA256SUMS.
set -euo pipefail
D="${BB_DATA:-data}/impossible-survival-numbers/documents"
mkdir -p "$D"
get() {   # get <file name> <url>
  if [ ! -s "$D/$1" ]; then
    curl -fsSL --retry 3 --retry-delay 20 -o "$D/$1.part" "$2"
    mv "$D/$1.part" "$D/$1"
    sleep 2
  fi
}
# IMpower150: US prescribing information for atezolizumab (2018 and October 2026) and the EMA variation report
get atezolizumab_label_2018.pdf https://www.accessdata.fda.gov/drugsatfda_docs/label/2018/761034s009lbl.pdf
get atezolizumab_label_2026.pdf https://www.accessdata.fda.gov/drugsatfda_docs/label/2026/761034s065lbl.pdf
get ema_tecentriq_ii0007g.pdf https://www.ema.europa.eu/en/documents/variation-report/tecentriq-h-c-004143-ii-0007-g-epar-assessment-report-variation_en.pdf
# SWOG S1826: EMA variation report for nivolumab
get ema_opdivo_vr0000304938.pdf https://www.ema.europa.eu/en/documents/variation-report/opdivo-vr-0000304938-epar-assessment-report-variation_en.pdf
# ASCENT-04: EMA variation report for sacituzumab govitecan
get ema_trodelvy_vr0000320818.pdf https://www.ema.europa.eu/en/documents/variation-report/trodelvy-vr-0000320818-epar-assessment-report-variation_en.pdf
# Trial reports (PubMed records with abstracts): CheckMate 066 and the IMpower150 final overall survival analysis
EU=https://eutils.ncbi.nlm.nih.gov/entrez/eutils
get pubmed_checkmate066.xml "$EU/efetch.fcgi?db=pubmed&id=25399552&retmode=xml"
get pubmed_impower150_final.xml "$EU/efetch.fcgi?db=pubmed&id=34311108&retmode=xml"
(cd "$D" && sha256sum ./*.pdf ./*.xml > SHA256SUMS)
