#!/usr/bin/env bash
# Download the public inputs of the pnpla3-b6-exon analysis. Run from the repository root:
#   bash analysis/pnpla3-b6-exon/fetch_data.sh
# Files land under ${BB_DATA:-data}/pnpla3-b6-exon/. Existing non-empty files are kept, so a second run downloads
# nothing. All inputs are open access (a few MB of REST responses plus one 55-MB MGI report):
#   - Ensembl REST (release 116): the Pnpla3 gene record and gene region +/- 5 kb in GRCm39 (C57BL/6J), 15 other mouse
#     strain assemblies, M. spretus, M. caroli, M. pahari, and rat; GRCm39 transcript models; three protein sequences
#   - UniProt REST: Q91WW7 (reviewed mouse PNPLA3, 413 residues), E9QNZ9 (C57BL/6J model), Q9NST1 (human)
#   - NCBI E-utilities: GenBank cDNAs AY037763 and BC028792 (the two mRNAs behind Q91WW7)
#   - EVA REST: Mouse Genomes Project genotypes (study PRJEB53906) at GRCm39 chr15:84071900-84072060
#   - MGI: MGI_PhenoGenoMP.rpt (genetic backgrounds of the Pnpla3 knock-in genotypes)
# See 00_fetch.py for the exact URLs. Set BB_PYTHON to choose the interpreter (default python3; needs no extra modules).
set -euo pipefail
PY="${BB_PYTHON:-python3}"
$PY analysis/pnpla3-b6-exon/00_fetch.py
