# gpr1-ccl28: variants in the chemerin receptor gene GPR1 may set plasma CCL28

The bet: common and rare variants in *GPR1* (*CMKLR2*), an atypical chemerin receptor that recruits arrestin and can
scavenge its ligand, change the plasma level of the mucosal chemokine CCL28 and of no other chemokine, so GPR1 may bind
and clear CCL28. This folder reproduces every number and the figure on the page from public summary statistics and
public APIs.

## Inputs

| Input | Version / accession | Used for |
|---|---|---|
| UKB-PPP Olink Explore GWAS (Loya et al. 2025), GWAS Catalog harmonized files | GCST90468580 (CCL28), GCST90468219 (ADAM23), GCST90470428 (chemerin), GCST90468760 (CKMT1A/B), GCST90470438 (RBP2), GCST90470568 (SELPLG), and the 40 chemokine assays; downloaded December 28, 2026 | discovery effects, chemokine specificity, coloc |
| GWAS Catalog study list for PubMed 39789286 | REST API v2 | selecting the 40 Olink chemokine assays |
| Replication GWAS, GWAS Catalog harmonized files | GCST90088125 (AGES SomaScan), GCST90161533 (Qatar SomaScan), GCST90649843 (Uganda Olink Explore), GCST90612916 (Knight ADRC African-ancestry SomaScan), GCST90274769 (SCALLOP Olink Target-96), GCST90277800 (Estonian Olink Target-96), GCST90425522 and GCST90943138 (CSF SomaScan) | replication |
| GWAS Catalog association and study records | rs7584901 (Fenland, GCST90246916); sample sizes of all studies | Fenland replication, n |
| Open Targets Platform GraphQL API | release 26.09, study UKB_PPP_EUR_CCL28_Q9NRJ3_OID20569_v1 | credible sets and PIPs |
| GTEx Portal API v2 | GTEx v10 single-tissue eQTLs of rs3732083 and rs4673345 | expression direction |
| Ensembl REST | VEP (rs3732083, rs138365581); 1000 Genomes phase 3 EUR LD (rs3732083-rs7584901, rs4673345-rs76854079); protein-coding genes in chr2:205.8-206.6 Mb | annotation, figure gene track |

`fetch_data.sh` downloads everything to `${BB_DATA:-data}/gpr1-ccl28/dl/` (about 8 MB). Windows of the GWAS files are
read by remote tabix (`fetch_regions.py`, listed in `regions.tsv`); the APIs are queried by `fetch_api.py`.

## Run order

`bash analysis/gpr1-ccl28/run_all.sh all` (from the repository root; seconds per step, one core, no SLURM):

1. `fetch_data.sh`: downloads (cached).
2. `01_plasma.py`: UKB-PPP effects of rs3732083-C (GPR1 I307V), rs4673345-G, rs138365581-C (GPR1 S124G), and
   rs141421422-C (CMKLR1 I62S) on CCL28 and other proteins; the 40-chemokine panel; coloc of CCL28 with ADAM23 and
   chemerin; the locus table for the figure.
3. `02_replication.py`: the same alleles in eight other cohorts, with the z expected at the UKB-PPP effect for the
   cohorts that report SD units (all but the Knight ADRC African-ancestry cohort, whose betas are on another scale).
4. `03_annot.py`: Open Targets credible sets, GTEx eQTLs, VEP, Fenland row and LD, and the Ensembl gene table.
5. `04_numbers.py`: `numbers.json`.
6. `05_fig1.py`: `figures/fig1.{pdf,png}`, copied to `site/assets/figures/gpr1-ccl28/`.

`run_all.sh figures` reruns steps 5 and 6 only.

## Outputs

`results/`: `loya_variants.tsv`, `chemokine_panel.tsv`, `coloc.tsv`, `adam23_check.tsv`, `locus.tsv`, `replication.tsv`,
`credible_sets.tsv`, `gtex_eqtl.tsv`, `vep.tsv`, `fenland.tsv`, `ld_second_signal.tsv`, `genes.tsv`. `numbers.json` holds every
number shown on the page; `cited_numbers.tsv` lists parameters and identifiers.

## Controls and caveats

- Specificity: all 40 Olink chemokines (CCL, CXCL, and XCL symbols, CX3CL1, and PF4 and PPBP, which are CXCL4 and
  CXCL7), including the other ligands of CCR10 and CCR3, read at the same variants
  (only CCL28 has |z| > 2); chemerin, the canonical GPR1 ligand, as a comparison.
- Replication across platforms (Olink Explore, SomaScan) and ancestries; the attenuated SCALLOP Olink Target-96 result
  and the cerebrospinal fluid nulls are reported.
- ADAM23 co-moves at both GPR1 variants; coloc (approximate Bayes factors, priors 1e-4, 1e-4, 5e-6) favors distinct
  causal variants. A conditional analysis was not possible without an LD matrix.
- The S124G result is exploratory. The I307V block also contains *NDUFS1* and *EEF1B2*.
- UKB-PPP p-values are the calibrated values of Quickdraws, so they are smaller than a normal p-value for z = beta / SE,
  which is the z used throughout. No chemokine other than CCL28 reaches |z| > 2 with either z.
