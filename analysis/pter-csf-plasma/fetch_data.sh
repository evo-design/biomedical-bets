#!/usr/bin/env bash
# Download every public input of analysis/pter-csf-plasma (run from the repository root).
# Destination: ${BB_DATA:-data}/pter-csf-plasma/. Existing files are kept, so a second run only fills in what is missing.
#
#   1. GWAS Catalog harmonised summary statistics, region chr10:16,300,000-16,600,000 (GRCh38) only, read by HTTP range
#      requests through each file's tabix index (fetch_regions.py), from
#      https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/ :
#        Wang et al. 2024 (CSF and brain; PubMed 39528826): GCST90318040, GCST90318094, GCST90318175 (CSF N-acetyl-beta-
#          alanine, N-acetyltaurine, N-acetylalanine); GCST90318548, GCST90318637, GCST90318846 (brain, same order)
#        Panyard et al. 2021 (Wisconsin CSF; PubMed 33437055): GCST90026206 (N-acetyl-beta-alanine)
#        Chen et al. 2023 (CLSA plasma; PubMed 36635386): GCST90199866, GCST90199967, GCST90200303
#        Schlosser et al. 2023 (GCKD plasma and urine; PubMed 37277652): GCST90265538, GCST90265539 (N-acetyl-beta-
#          alanine plasma, urine), GCST90265600, GCST90265601 (N-acetyltaurine plasma, urine)
#        Yang et al. 2025 (Knight ADRC plasma, European ancestry; PubMed 40789849): GCST90615705, GCST90615874
#        Reus et al. 2025 (Dutch CSF features; PubMed 40021830): GCST90291861 (6.57_166.02), GCST90291434 (2.92_130.05),
#          GCST90291622 (3.00_130.05), GCST90291582 (3.04_132.06), GCST90291101 (annotated N-acetylalanine)
#   2. 1000 Genomes high-coverage phased panel (Byrska-Bishop et al. 2022), chr10:16,300,000-16,600,000, by range request,
#      and the phase-3 sample panel (population labels):
#        https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/
#          20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.chr10.filtered.SNV_INDEL_SV_phased_panel.vcf.gz
#        https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel
#   3. METSIM metabolite PheWeb (Yin et al. 2022) variant records: https://pheweb.org/metsim-metab/api/variant/<id>
#   4. GWAS Catalog REST API v2 curated associations of plasma studies without full summary statistics:
#        https://www.ebi.ac.uk/gwas/rest/api/v2/associations?accession_id=<GCST>&size=500
#
#   bash analysis/pter-csf-plasma/fetch_data.sh        # about 25 MB transferred; network-bound, a few minutes
set -euo pipefail
A=analysis/pter-csf-plasma
PY="${BB_PYTHON:-python3}"
D="${BB_DATA:-data}/pter-csf-plasma"
mkdir -p "$D/gwas" "$D/1kg" "$D/api"

$PY $A/fetch_regions.py gwas "$D/gwas" 10 16300000 16600000 \
  GCST90318040 GCST90318094 GCST90318175 GCST90318548 GCST90318637 GCST90318846 GCST90026206 \
  GCST90199866 GCST90199967 GCST90200303 GCST90265538 GCST90265539 GCST90265600 GCST90265601 \
  GCST90615705 GCST90615874 GCST90291861 GCST90291434 GCST90291622 GCST90291582 GCST90291101

KGB=https://ftp.1000genomes.ebi.ac.uk/vol1/ftp
$PY $A/fetch_regions.py url "$D/1kg/region.vcf" chr10 16300000 16600000 \
  $KGB/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.chr10.filtered.SNV_INDEL_SV_phased_panel.vcf.gz
get() {  # get URL OUTFILE: download once, fail loudly after retries
  if [ -s "$2" ]; then echo "have $2"; return; fi
  curl -sSf --retry 5 --retry-delay 10 -m 300 -A "bb-fetch/0.1" -o "$2.tmp" "$1"
  mv "$2.tmp" "$2"; echo "got $2"
}
get $KGB/release/20130502/integrated_call_samples_v3.20130502.ALL.panel "$D/1kg/phase3_2504.panel"

for v in 10-16441082-G-A 10-16513465-T-C; do
  get "https://pheweb.org/metsim-metab/api/variant/$v" "$D/api/metsim_$v.json"
done
for g in GCST90245316 GCST90245330 GCST90299720 GCST90300141 GCST90103076 GCST90103090; do
  get "https://www.ebi.ac.uk/gwas/rest/api/v2/associations?accession_id=$g&size=500" "$D/api/gwascat_assoc_$g.json"
done
