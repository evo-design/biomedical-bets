# adgrl2-flrt2: lower liver latrophilin-2 (ADGRL2) may raise blood FLRT2

The bet: rs3748770-A, a common variant 714 bp upstream of *ADGRL2*, lowers *ADGRL2* mRNA in liver and raises plasma
FLRT2, a latrophilin ligand, on Olink antibody assays (UK Biobank and two independent Greek isolate cohorts) and on
SomaScan aptamer assays (six cohorts, by about half the Olink effect), while FLRT1, FLRT3, and cerebrospinal fluid FLRT2
show no significant change (FLRT3 in the Qatar cohort is closest, z = 1.96, p = 0.05). A SomaScan latrophilin aptamer falls with the same allele. Liver latrophilin-2 may bind circulating FLRT2 and remove it.
This folder reproduces every number and the figure on the page from public summary statistics and public APIs.

## Inputs

| Input | Version / accession | Used for |
|---|---|---|
| UKB-PPP Olink Explore GWAS (Loya et al. 2025), GWAS Catalog harmonized files | GCST90469248 (FLRT2), GCST90470026 (NELL1), GCST90468804 (CNTN2), and GCST90468070 (UK Biobank serum GGT, same study set); downloaded December 29, 2026 | discovery, locus, other FLRT2 loci, GGT, TENM2 allele alignment |
| Replication GWAS, GWAS Catalog harmonized files | GCST90059963 (MANOLIS and Pomak Olink); SomaScan GCST90087388 (AGES-Reykjavik), GCST90161301, GCST90161302, GCST90162114 (Qatar), GCST90617930, GCST90617931, GCST90618173, GCST90609540 (Knight ADRC), GCST90233828, GCST90235483 (AASK), GCST90441571, GCST90443697 (Shetland); cerebrospinal fluid GCST90422093, GCST90423808 (SomaScan) and GCST90943384 (Olink Explore HT) | replication, FLRT1, FLRT3, latrophilin aptamer, CSF |
| GWAS Catalog study records | REST API v2 | sample sizes and traits |
| GTEx Portal API v2 | gtex_v8 and gtex_v10 single-tissue eQTLs of chr1_81800220_G_A_b38 and chr4_61358200_T_C_b38 (rs35872772) and the GTEx variant records of rs35872772; gtex_v8 independent liver eQTLs of ADGRL2 (ENSG00000117114.19) | expression direction, the liver lead, eQTLs of the ADGRL3 variant |
| Ensembl REST | 1000 Genomes phase 3 EUR LD (rs3748770-rs3811468, rs1363490-rs7726117); protein-coding genes in chr1:81.3-82.3 Mb; canonical ADGRL2 transcript; VEP consequences (canonical transcripts) of rs141826184, rs35872772, and rs1363490 | locus, figure gene track, variant consequences |

`fetch_data.sh` downloads everything to `${BB_DATA:-data}/adgrl2-flrt2/dl/` (about 10 MB). Windows of the GWAS files
are read by remote tabix (`fetch_regions.py`, listed in `regions.tsv`); the AGES file has no tabix index and is read in
HTTP ranges by `fetch_ages.py`; the APIs are queried by `fetch_api.py`.

## Run order

`bash analysis/adgrl2-flrt2/run_all.sh all` (from the repository root; seconds per step, one core, no SLURM):

1. `fetch_data.sh`: downloads (cached).
2. `01_plasma.py`: UKB-PPP and Greek-cohort Olink FLRT2 at rs3748770 and rs3811468; FLRT2 at the TENM2, LRP1 R1993W,
   and ADGRL3 variants; NELL1 and CNTN2 at LRP1 R1993W; serum GGT at rs3748770, rs1363490, and rs7726117; the locus
   table.
3. `02_somascan.py`: SomaScan FLRT2 in six cohorts, its Stouffer meta-analysis (weights sqrt(n)), the z expected at the
   Olink effect, SD-scale effects (z / sqrt(2pqn)), FLRT1, FLRT3, the latrophilin aptamer at ADGRL2 and ADGRL3, and CSF.
4. `03_annot.py`: GTEx eQTLs, the GTEx v8 liver lead of ADGRL2 (rank 1 of its independent liver eQTLs), GTEx eQTLs
   of rs35872772, VEP consequences, protein-coding genes within 500 kb, distance to the ADGRL2 TSS, LD.
5. `04_numbers.py`: `numbers.json`.
6. `05_fig1.py`: `figures/fig1.{pdf,png}`, copied to `site/assets/figures/adgrl2-flrt2/`.

`run_all.sh figures` reruns steps 5 and 6 only.

## Outputs

`results/`: `olink_variants.tsv`, `locus.tsv`, `somascan.tsv`, `somascan_meta.tsv`, `aptamer_windows.tsv`,
`gtex_eqtl.tsv`, `gtex_liver_lead.tsv`, `gtex_rs35872772.tsv`, `variant_consequences.tsv`, `locus_genes.tsv`,
`ld_tenm2.tsv`, `study_sizes.tsv`. `numbers.json` holds every number shown on the page; `cited_numbers.tsv` lists
parameters, identifiers, and the one number cited from a paper.

## Controls and caveats

- Specificity: FLRT1 and FLRT3 on SomaScan; CSF FLRT2. No panel-wide scan of all Olink proteins at rs3748770 was run.
- Two assay chemistries (Olink antibodies, SomaScan aptamers) and four ancestries. SomaScan effects on the SD scale are
  approximated from z, allele frequency, and n; the SomaScan effect is about half the Olink effect, which is reported.
  n is each study's sample size in its GWAS Catalog record; for the Knight ADRC files the per-variant n at rs3748770 is
  slightly smaller (2,308 against 2,338 and 404 against 414), a negligible difference for the weights.
- The latrophilin aptamer (SomaScan 20578-10) is annotated as latrophilin-3; its lack of any signal around ADGRL3 is
  shown, and the reading that it detects latrophilin-2 is an inference.
- The TENM2 alleles are aligned through serum GGT, which both rs1363490-C and rs7726117-C raise; the direction of
  rs7726117 on liver TENM2 is taken from Currin et al. 2025.
- No conditional analysis was run (no LD matrix), and no binding or uptake experiment exists.
