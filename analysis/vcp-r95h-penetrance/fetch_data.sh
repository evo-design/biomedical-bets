#!/usr/bin/env bash
# Download every public input of analysis/vcp-r95h-penetrance. Run from the repository root:
#   bash analysis/vcp-r95h-penetrance/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/vcp-r95h-penetrance/fetch_data.sh   # only check that the services answer
# Files land under ${BB_DATA:-data}/vcp-r95h-penetrance/ (about 4 MB); existing files are kept, so a second run
# downloads nothing. 00_fetch.py lists the files:
#   1. NCBI Datasets v2: the ortholog report for human VCP (Gene ID 7415) and the RefSeq proteins of those genes.
#   2. NCBI Taxonomy (E-utilities): the lineage of every ortholog species.
#   3. UniProt REST: UniProtKB records with gene name VCP in Mammalia, with lineage, and human P55072.
#   4. gnomAD browser API (gnomAD v4.1): VCP c.284G>A (p.Arg95His, 9-35067909-C-T), the ClinVar variants of VCP, and
#      the variant record of each ClinVar P/LP missense variant present in gnomAD exomes.
#   5. NCBI ClinVar (E-utilities): variation 1513178.
# UniProt, gnomAD, and ClinVar answers can change with new releases; the page uses the files fetched on 2026-12-27
# (gnomad_vcp_clinvar_variants.json on 2026-12-30).
set -euo pipefail
A=analysis/vcp-r95h-penetrance
PY="${BB_PYTHON:-python3}"
if [ "${CHECK_ONLY:-0}" = "1" ]; then
  FAILED=0
  for u in "https://api.ncbi.nlm.nih.gov/datasets/v2/gene/id/7415/orthologs?page_size=1" \
           "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/einfo.fcgi" \
           "https://rest.uniprot.org/uniprotkb/P55072.fasta" \
           "https://gnomad.broadinstitute.org/"; do
    code=$(curl -sL --retry 3 -o /dev/null -w '%{http_code}' --max-time 120 "$u" || true)
    case "$code" in 200) echo "ok   $code  $u" ;; *) echo "FAIL $code  $u" >&2; FAILED=$((FAILED + 1)) ;; esac
  done
  [ "$FAILED" -eq 0 ] || exit 1
  exit 0
fi
$PY $A/00_fetch.py
echo "fetch_data.sh: done"
