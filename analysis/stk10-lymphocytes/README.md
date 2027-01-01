# Inherited *STK10* loss may lower blood lymphocytes, so STK10 antithrombotics may need lymphocyte monitoring

STK10 (LOK) is a Ste20-family kinase proposed as an antithrombotic target after its deletion from mouse platelets
impaired arterial and venous thrombosis. This analysis asks what lifelong loss of STK10 does to blood counts. It
reproduces, from public data, (1) the UK Biobank exome burden association of predicted loss-of-function (pLoF)
variants in *STK10* with lower lymphocyte count and its allelic series, (2) the specificity of the effect to
lymphocytes among white cells, (3) the effect of a different Finnish frameshift in FinnGen and of single stop-gain
alleles in Genes & Health and BioBank Japan, (4) blood counts and spleen immunophenotyping of IMPC *Stk10* knockout
mice, (5) infection endpoints in FinnGen carriers of the frameshift, and (6) STK10 binding of approved kinase
inhibitors in two profiling studies.

## Inputs

All inputs are public and are fetched by `fetch_data.sh` (cached under `${BB_DATA:-data}/stk10-lymphocytes/dl/`).

| Input | Source | Version / access | Used for |
|---|---|---|---|
| Genebass gene PheWAS (pLoF), variant QC, variant associations (field 30120, irnt) | main.genebass.org API | Genebass (UK Biobank 394,841 exomes), accessed 25 Dec 2026 | burden P values, allelic series |
| FinnGen R12 Kanta lab GWAS 3019198 (lymphocyte count), 3002030 (lymphocyte %) | finngen-public-data-r12 bucket, remote tabix of chr5:172,042,079-172,188,411 | release 12 | frameshift 5:172093772 AG>A |
| FinnGen LD server | api.finngen.fi, panel sisu42 | SISu v4.2 | haplotype of the frameshift (partners with r2 >= 0.5, annotated with VEP) |
| FinnGen R13 LoF burden results (STK10 rows) and variant list | finngen-public-data-r13/lof | release 13 | infection endpoints; STK10 LoF variants in FinnGen |
| Genes & Health exome results GCST90727334 (lymphocytes), GCST90727339 (neutrophils), GCST90727370 (white cells), GCST90727331 (LDL-C) | GWAS Catalog harmonised files, remote tabix | Kim et al. 2026 | STK10 alleles; PCSK9 calibration |
| BioBank Japan lymphocyte count (Lym) | pheweb.jp region API (GRCh37) and phenotype list | Sakaue et al. 2021 | p.Arg156Ter |
| IMPC statistical results (Stk10), per-animal haematology (knockouts and matched controls) | EBI IMPC Solr (statistical-result, experiment) | accessed 25 Dec 2026 | blood counts, spleen, organ weight |
| Ensembl VEP with LOFTEE; reference sequence | rest.ensembl.org (GRCh38), grch37.rest.ensembl.org | Ensembl release 116 | consequence and LoF calls; allele orientation |
| ChEMBL STK10 (CHEMBL3981) activities from CHEMBL1908390 (Davis 2011) and CHEMBL3991601 (Klaeger 2017); molecule phases | ChEMBL API | accessed 25 Dec 2026 | approved drugs' STK10 binding |

## Run order

```
bash analysis/stk10-lymphocytes/run_all.sh all       # fetch (cached), compute, numbers.json, figures
bash analysis/stk10-lymphocytes/run_all.sh figures   # numbers.json and figures from results/
```

Every step is light (one core, under 1 GB, seconds) and runs locally; nothing is submitted to SLURM. The first
fetch streams the 550 MB FinnGen R13 burden file once and keeps only the STK10 rows.

| Step | Script | Output (results/) |
|---|---|---|
| fetch | `fetch_data.sh`, `01_fetch_api.py` | `dl/` files listed above |
| UK Biobank | `02_ukb.py` | `ukb_burden_blood_traits.tsv`, `ukb_hc_plof_variants.tsv`, `ukb_allelic_series.json` |
| other cohorts | `03_cohorts.py` | `finngen_frameshift.json`, `finngen_r13_infections.{tsv,json}`, `gh_stk10.json`, `gh_hc_plof.tsv`, `bbj_stk10.json`, `outside_ukb_pooled.json` |
| mice | `04_impc.py` | `impc_blood.json`, `impc_blood_animals.{tsv,json}`, `impc_spleen.{tsv,json}` |
| drugs | `05_drugs.py` | `drugs_stk10.{tsv,json}` |
| numbers | `06_numbers.py` | `numbers.json` |
| figures | `07_fig1.py`, `08_fig2.py` | `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}` and the site copies |

## Methods in brief

- **Allelic series.** LOFTEE high-confidence pLoF variants from the Genebass variant table were joined to the
  variant-level associations with inverse-rank-normalised lymphocyte count. Per-variant standard errors are
  |beta| / z, with z from the two-sided P value. Pooled effects are fixed-effect inverse-variance-weighted (IVW)
  means; the leave-one-out estimate drops the variant with the smallest P among those with at least 3 carrier alleles.
- **Other cohorts.** Genes & Health alleles were oriented to GRCh38 and annotated with VEP/LOFTEE on the canonical
  transcript ENST00000176763. Two frameshift records (5:172093887 TC>T, 5:172093891 C>CT) have identical frequency,
  beta and SE; applied together to the reference they give an in-frame change (VEP: codons 358-360, LEE to LRE, a
  single glutamate-to-arginine substitution), so only p.Arg189Ter is treated as a clean truncating allele. BioBank Japan variants were annotated on GRCh37. The three
  variants in linkage with the FinnGen frameshift (r2 >= 0.5 in SISu v4.2) were annotated with VEP on the canonical
  transcript; all three are intronic.
- **Infections.** FinnGen R13 endpoints of the AB1 (infectious disease) chapter whose names contain ZOSTER,
  HERPES_SIMPLEX, BACT, SEPSIS or VIRAL, plus J10_PNEUMONIA (48 endpoints); Bonferroni over these.
- **Mice.** IMPC's linear mixed-model results are reported as published (sex as a covariate, and body weight where
  IMPC retained it: every measure on the page except total white cell count); per-animal values of knockouts and of the
  controls in the same metadata group reproduce IMPC's means and are plotted. Spleen ratios divide knockout by control
  mean counts per sample within each sex (these counts are per fixed number of acquired cells, so they are shares).
- **Drugs.** Approved = ChEMBL maximum phase 4; one constant per molecule and study (lowest exact value first).

## Controls

- *PCSK9* frameshift in Genes & Health lowers LDL cholesterol (-1.41 SD, one-sided P = 8.1e-8): the cohort pipeline
  recovers a known loss-of-function effect.
- Within UK Biobank, the effect is spread across alleles (6 of 21 variants with >= 3 carrier alleles lower the count
  at P < 0.05, none raise it; leave-one-out IVW one-sided P = 2.1e-6).
- Other white-cell traits (white cells, neutrophils, monocytes, eosinophils, basophils) show no burden association;
  in mice neutrophil and monocyte counts do not change.
- Per-animal IMPC means are checked against IMPC's reported means (the script stops if they differ).

## Limitations

The per-allele UK Biobank estimate comes from the discovery cohort. Outside UK Biobank the human evidence is one
Finnish frameshift on one haplotype; the Genes & Health and BioBank Japan stop-gain alleles are too rare to inform.
The mice are homozygous knockouts; blood subsets, lymph nodes and lymphocyte egress were not measured. Whether
partial pharmacological inhibition reproduces a lost gene copy is unknown.
