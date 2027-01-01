#!/usr/bin/env bash
# Download the public inputs of the olfml1-b6-truncation analysis. Run from the repository root:
#   bash analysis/olfml1-b6-truncation/fetch_data.sh
# Files land under ${BB_DATA:-data}/olfml1-b6-truncation/. Existing non-empty files are kept, so a second run downloads
# nothing. All inputs are open access (REST responses of a few MB plus three MGI reports of about 170 MB together):
#   - Ensembl REST (release 116; the /info/data response is cached and 01_olfml1.py stops unless it reports 116; it was
#     fetched on December 28, 2026, one day after the other records, when the service still served release 116): the Olfml1 gene record and gene region +/- 3 kb in GRCm39 (C57BL/6J), 15 other mouse
#     strain assemblies, three other Mus species (where Ensembl has a record), and rat; GRCm39 gene records of Olfml1,
#     Acbd4, Hyi, and Abhd1 with transcripts; the GRCm39 Olfml1 canonical protein; GRCm39 chr11:102994600-102995000
#   - UniProt REST: Q6UWY5 (human OLFML1), Q66H86 (rat), Q8BSH2 (mouse), and a search for all mouse Olfml1 entries
#   - NCBI E-utilities: GenBank cDNAs AK032948, AK140277, BC047207 (Olfml1), BC048371, AK008243, AK079604 (Acbd4), and
#     RefSeq mRNAs NM_172907, NM_026601, NM_021304, NM_025988
#   - EVA REST: Mouse Genomes Project (study PRJEB53906) genotypes at the four lesion sites
#   - MGI: MRK_List2.rpt (marker types), MGI_PhenotypicAllele.rpt (alleles), MGI_PhenoGenoMP.rpt (phenotype
#     annotations), and the allele page of the IMPC Acbd4 knockout (MGI:7730719)
# See 00_fetch.py for the exact URLs. Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
PY="${BB_PYTHON:-python3}"
$PY analysis/olfml1-b6-truncation/00_fetch.py
