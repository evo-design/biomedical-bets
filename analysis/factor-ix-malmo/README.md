# factor-ix-malmo

**Hypothesis.** The rise in plasma factor IX that the Olink antibody assay reports for the G (alanine-148) allele of
rs6048, the Malmö polymorphism of *F9*, may be an artifact of antibody binding. The same allele lowers venous
thromboembolism (VTE) risk, slightly lowers factor IX clotting activity, and shows no comparable rise on SomaScan
aptamers or by ELISA, so drug-target Mendelian randomization built on Olink factor IX reverses the sign of the
predicted effect of factor IX inhibition. Web copy: `content/bets/factor-ix-malmo.json`.

Every number on the page is regenerated from public data by the scripts below and stored in `numbers.json`; numbers
quoted from papers are listed in `cited_numbers.tsv`. References are checked with
`python3 shared/bibcheck.py analysis/factor-ix-malmo/refs.tsv`.

## Inputs (all public; `fetch_data.sh` downloads them)

| Input | Version / access | Used for |
|---|---|---|
| Open Targets Platform | release 26.12 parquet: `credible_set` (1 part), `credible_set_variant` (20 parts), `study` (2 parts) | UK Biobank Pharma Proteomics Project (UKB-PPP) Olink factor IX credible sets (OID20349); lead variant of every UKB-PPP credible set (allele-coding check); GWAS credible sets that contain rs6048 (published VTE meta-analyses) |
| FinnGen R12 public summary statistics | `I9_VTE`, `I9_PULMEMB`, remote tabix chrX 139.0-140.1 Mb (GRCh38); `finngen_R12_pheno_n.tsv` | VTE and pulmonary embolism effects |
| FinnGen R10 protein QTLs | release 2023-03-02: `Olink_Batch1_F9`, `SomaScan_Batch2_seq.5307.12`, `SomaScan_Batch2_seq.4876.32`, same region | factor IX effects in the same biobank on both platforms; regional plots; colocalization |
| Eldjarn et al. 2023, Nature, Supplementary Tables | PMC10567571 version 1 (MOESM3 workbook) | ST6 same-person Olink-SomaScan correlation; ST19 Iceland SomaScan cis pQTLs (aptamer specificity); ST25 Iceland Olink; ST30/ST31 cross-platform lookups |
| Cai et al. 2025, Genome Biology, Additional file 1 | PMC12243311 version 1 | Table S2 Olink pQTLs (factor IX rows; allele-coding check) |
| NEO study (Han et al. 2024, eJHaem), supplementary workbook | PMC10887265 version 1 | Table S3 factor IX activity by rs6048 genotype (adjusted and crude models) |
| Ensembl REST (rest.ensembl.org, GRCh38; not versioned; files downloaded December 25, 2026; the server reported release 116 on December 28, 2026) | 1000 Genomes phase 3 genotypes of rs6048 and rs12008759; population lists (EUR, FIN, GBR, CEU); VEP | signed haplotype correlation in phased women; protein change |

## Run order (from the repository root)

```
bash analysis/factor-ix-malmo/run_all.sh all       # everything (cached downloads; step 1 through SLURM)
bash analysis/factor-ix-malmo/run_all.sh figures   # numbers.json and figures from existing results/
```

| Step | Script | Resources | Output |
|---|---|---|---|
| 0 | `fetch_data.sh` | network, about 4.6 GB (mostly Open Targets) | `DATA/factor-ix-malmo/dl/` |
| 1 | `01_extract.py` via `compute.sbatch` | SLURM, 1 CPU, about 16 GB used (24 GB requested), about 1 minute | `DATA/factor-ix-malmo/tables/` (factor IX rows of the Eldjarn tables; UKB-PPP factor IX credible sets; credible sets at rs6048 and rs12008759; UKB-PPP lead variants) |
| 2 | `02_assays.py` | seconds | `results/assay_effects.tsv`, `cross_platform.tsv`, `somascan_cis.tsv`, `olink_somascan_corr.tsv`, `cai_f9.tsv`, `cai_coding.tsv`, `neo_fix_activity.tsv`, `ukbppp_f9_cs_rs6048.tsv`, `ukbppp_f9_cs_leads.tsv` (lead of each UKB-PPP factor IX credible set, ranked by P; the step stops if rs6048 is not first), `rs6048_vep.tsv` (protein change on the canonical *F9* transcript, precursor residue 194 and mature residue 148; the step stops if it is not Thr148Ala) |
| 3 | `03_vte_mr.py` | seconds | `results/vte_finngen.tsv`, `vte_published.tsv`, `ld_r.tsv`, `mr.tsv`, `joint_pqtl.tsv`, `coloc.tsv`, `region.tsv` |
| 8 | `08_numbers.py` | seconds | `numbers.json` |
| 9, 10 | `09_fig1.py`, `10_fig2.py` | seconds | `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}`, copies in `site/assets/figures/factor-ix-malmo/` |

## Methods in brief

- **Alignment.** Every effect is expressed per G allele of rs6048 (chrX:139,551,121 A>G, GRCh38; alanine 148 of the
  mature protein) and per A allele of rs12008759 (chrX:139,566,367 G>A). FinnGen and Open Targets give the
  alternative allele; Eldjarn et al. the minor allele (G for rs6048). Cai et al. list `chr:pos_REF,ALT` without
  naming the effect allele; the coding check below shows the betas are for the first-listed allele, so they are
  sign-flipped. Where a table gives only an effect and a P value, SE = |beta| / z.
- **NEO activity.** Per-allele effects in % of normal activity divided by the study's activity SD (19.07%); P from
  the reported 95% CI.
- **Allele-coding check (Cai et al.).** Cis rows of Table S2 with non-Hispanic White P < 1e-20, allele frequency 5-95%,
  autosomal; the strongest row per assay, top 80; matched to the UKB-PPP lead of the same protein on chromosome,
  position and both alleles; signs compared.
- **VTE.** FinnGen R12 rows at the two variants; published meta-analysis effects are the Open Targets 26.12
  credible-set rows for rs6048 (GWAS Catalog studies GCST009097, GCST90244158, GCST90797304, GCST90797305).
- **Linkage.** Signed r between rs6048 G and rs12008759 A from phased 1000 Genomes women (X-chromosome genotypes of
  men are haploid and unphased in the REST output, so only women are used).
- **Mendelian randomization.** Exposure UKB-PPP Olink factor IX (marginal effects), outcome FinnGen R12 VTE. Wald
  ratio with second-order delta-method SE; generalized inverse-variance weighting with Omega = S_y R S_y for the two
  variants; joint and conditional effects by the summary-statistic approximation of Yang et al. 2012 (GCTA-COJO,
  two variants), with three linkage panels (GBR exposure / FIN outcome, EUR / EUR, CEU / FIN). The activity
  instrument uses the NEO activity effect as the exposure (F = 5.8).
- **Conditional z in FinnGen (exploratory).** z_cond = (z1 - r z2) / sqrt(1 - r^2) with the FIN r, for Olink, both
  SomaScan aptamers, and VTE.
- **Colocalization.** Wakefield approximate Bayes factors (prior SD 0.15 for protein betas, 0.2 for log odds),
  priors p1 = p2 = 1e-4, p12 = 1e-5, variants matched on position and alleles within chrX 139.05-140.05 Mb.

## Controls and checks

- Aptamer specificity: the SomaScan 5307-12 cis signal leads at rs440051 (-log10 P 51.0), in an Eldjarn LD class
  that contains rs12008759; aptamer 4876-32 detects the same class (joint P 7.1e-27); rs6048 is in neither class.
- Cross-platform agreement where no coding variant is involved: 9 Olink-SomaScan pairs at 7 trans variants (e.g.
  *GCKR* rs1260326, *MLXIPL* rs13234378) share sign and differ by at most 0.062 SD; same-person Spearman 0.47 and
  0.48 between the two factor IX assays.
- Five Olink cohorts agree on the direction at rs6048 (0.285 to 0.447 SD); two SomaScan aptamers in FinnGen and one
  in Iceland show 0.004 to 0.055 SD.
- The Cai et al. coding check: 29 of 80 candidates could be matched; all 29 have opposite signs to UKB-PPP.
- What fails or stays open: the Iceland SomaScan effect (0.031 SD) is small but not zero; no mass-spectrometry
  factor IX pQTL data on the X chromosome were available; the conditional protein analysis is exploratory and uses
  45 to 263 reference women; the activity instrument is weak and rests on one cohort; colocalization cannot separate
  rs6048 from linked variants (rs35480988, rs422187); whether alanine 148 changes antibody binding (artifact) or
  raises antigen without activity is not settled by these data.
