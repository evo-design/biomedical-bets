# A 1p32 haplotype, PTH, calcium, and non-renal hyperparathyroidism

Hypothesis: a low-frequency haplotype on chromosome 1p32, tagged by the T allele of rs112174050 (GRCh38
1:51,115,799), may raise parathyroid hormone (PTH), serum calcium, and the risk of hyperparathyroidism that does not
stem from kidney disease, in people of European ancestry, and that rs78132596 T, 96 bp away (a different allele, not a tag
of the same haplotype), does the same in people of African ancestry.
The page is `content/bets/parathyroid-1p32.json`; the figures are `figures/fig1.png` and `figures/fig2.png` (copied to
`site/assets/figures/parathyroid-1p32/`).

What the analysis shows, from public summary statistics only:

- Hyperparathyroidism: odds ratio 1.43 per allele in FinnGen release 12 (p 1.5e-29), 1.75 for ICD-10 E21 in Pan-UKBB
  (p 1.2e-4), 1.46 in Million Veteran Program (MVP) European ancestry (phecode 252.1, p 7.9e-7), and 1.57 for
  rs78132596 in MVP African ancestry (p 8.1e-12).
- The renal split: MVP renal secondary hyperparathyroidism (phecode 588.2) is unchanged (OR 1.06, p 0.53); the
  difference from 252.1 gives z 2.74 in European, 4.00 in African (rs78132596), and 2.76 in all participants.
- Biochemistry: calcium up in UK Biobank, MVP, and BioVU (BioVU had no part in finding the signal); plasma PTH up in
  UK Biobank Olink (0.048 SD, p 0.011; three-cohort meta-analysis p 0.007, but p 0.25 without UK Biobank); phosphate
  down; kidney function and vitamin D unchanged.
- Chromatin (exploratory): both leads sit in one H3K27ac peak in parathyroid adenomas from two ENCODE donors (top 6.5% and 9.7% of
  peaks) and in no H3K27ac peak of six other tissues; the target gene is unresolved (*C1orf185*, which contains the
  leads, has no parathyroid RNA).

Caveats carried on the page: diagnosis codes, not confirmed primary disease; FinnGen and UK Biobank found the signal
and do not replicate it; the PTH evidence rests mainly on one cohort; most calcium-raising alleles also nudge PTH
upward (190 of 332 other calcium leads), so the PTH test discriminates less than expected; the tumor evidence is one
nested FinnGen endpoint.

Credit: the association values are in public resources (FinnGen, Pan-UK Biobank, MVP and other GWAS Catalog studies,
ENCODE parathyroid chromatin from Jung et al. 2024); the page reads them together as a parathyroid disease locus.

## Inputs

| Input | Version / access | Used for |
|---|---|---|
| Pan-UK Biobank flat files (Karczewski et al. 2024) | 2021 release, GRCh37, public S3 | calcium (field 30680, full file for the lead scan), albumin, ALP, creatinine, cystatin C, phosphate, 25-hydroxyvitamin D (irnt); ICD-10 E21, N20; phecodes 252.1, 227.2, 585.3 |
| FinnGen summary statistics (Kurki et al. 2023) | release 12, GRCh38 | E4_HYPERPARA, E4_PARATHYRO, CD2_BENIGN_PARATHYROID, N14_CHRONKIDNEYDIS, N14_RENFAIL, N14_DIALYSIS |
| FinnGen PheWeb variant API and Risteys | release 12, retrieved 25 December 2026 | PheWAS of rs112174050 (2,470 endpoints; values reported only for p < 0.05); E4_HYPERPARA definition |
| MVP (Verma et al. 2024) via GWAS Catalog harmonised files | GCST90475693, GCST90475692, GCST90477331, GCST90475176, GCST90475175 and the other MVP accessions listed in `00_fetch.py`, GRCh38 | phecodes 252.1, 588.2, 585.33, 261.4, kidney stones; calcium; eGFR |
| UK Biobank Olink plasma PTH (Loya et al. 2025) | GCST90470372, original GRCh37 file, md5-checked | PTH at the leads, controls, and calcium leads |
| INTERVAL SomaScan PTH (Sun et al. 2018) | GCST90242201 | PTH replication |
| BioVU (Dennis et al. 2021) | GCST90012622, GCST90012708, GCST90012717, GCST90012780 | calcium, intact PTH, phosphate, 25-hydroxyvitamin D |
| UK Biobank whole-genome E21 analysis (2025) | GCST90473188 | hyperparathyroidism in the same cohort, whole genomes |
| ENCODE histone ChIP-seq peaks (Jung et al. 2024; ENCODE 2020) | 12 GRCh38 bed files (accessions in `03_locus.py`) | parathyroid adenoma H3K27ac, H3K4me1, H3K4me2, H3K4me3; H3K27ac of six other tissues |
| Human Protein Atlas consensus tissue RNA | version 26.0 (v26.proteinatlas.org), `rna_tissue_consensus.tsv.zip`, retrieved 25 December 2026; the extracted table is MD5-checked and identical to version 25's | parathyroid nTPM of nearby genes |
| GTEx portal API v2 | GTEx v8 | single-tissue eQTL and sQTL of the lead, its two proxies, and a *SORT1* control |
| Ensembl REST pairwise LD | 1000 Genomes phase 3 (EUR and FIN), Ensembl release current at download | r² and D′ between the lead and its two proxies |
| GENCODE | v44 | protein-coding genes and distances |

`fetch_data.sh` (which runs `00_fetch.py` and `00b_fetch_ld.py`) downloads everything into `data/parathyroid-1p32/` (about 3.5 GB; existing
files are kept). Full local copies of the Pan-UKBB and FinnGen files may be linked into
`data/parathyroid-1p32/full/` to avoid remote tabix.

## Run order

```
bash analysis/parathyroid-1p32/run_all.sh all       # fetch (cached), steps 01-04, numbers.json, figures
bash analysis/parathyroid-1p32/run_all.sh figures   # numbers.json and figures from existing results/
```

| Script | Does | Resources | Writes |
|---|---|---|---|
| `00b_fetch_ld.py` (from `fetch_data.sh`) | Ensembl pairwise LD of the lead with rs113487566 and rs41287288 | seconds, network | `results/ld_proxies.tsv` |
| `01_scan.py` (`01_scan.sbatch`) | Pan-UKBB calcium leads (p < 5e-8, frequency 0.5% to 99.5%, not low confidence, outside the MHC, 500 kb greedy clumping by distance, without LD clumping); UK Biobank PTH and BioVU rows at the leads and targets | SLURM, 1 core, about 2 min, 3.5 GB | `results/calcium_leads.tsv`, `pth_at_positions.tsv`, `biovu_targets.tsv` |
| `02_lookups.py` | all per-variant lookups oriented to the risk allele; renal-split tests; PTH meta-analysis; study sizes; HPA; GTEx counts | 1 core, under a minute | `results/lookups.tsv`, `stats.json` |
| `03_locus.py` | regional tracks and leads; genes in the window; ENCODE peak overlap, signal rank, and genome share | 1 core, under a minute | `results/region_*.tsv`, `genes_window.tsv`, `encode_*.tsv` |
| `04_pth_leads.py` | PTH at the calcium leads; FinnGen PheWAS table | 1 core, seconds | `results/pth_at_calcium_leads.tsv`, `finngen_phewas.tsv`, `context.json` |
| `08_numbers.py` | every number on the page | seconds | `numbers.json` |
| `09_fig1.py`, `10_fig2.py` | Figures 1 and 2 | seconds | `figures/fig{1,2}.{pdf,png}` |

## Methods in brief

- Estimates are read at the exact position and alleles of each variant and oriented to the risk allele (T for both
  leads). Where an MVP file gives only an odds ratio and p, SE = |log OR| / z with z from the two-sided p.
- Renal split: z = (b_252.1 - b_588.2) / sqrt(se_252.1^2 + se_588.2^2), one-sided (directional prediction). The two
  MVP analyses share controls, so the test is approximate.
- PTH meta-analysis: fixed-effect inverse-variance across UK Biobank Olink, INTERVAL, and BioVU, with Cochran's Q.
- ENCODE: a variant is in a peak if its position falls in a peak interval; signal rank is the share of peaks with
  signal at least that of the overlapping peak; genome share is merged peak length over chromosomes 1-22, X, Y.

## Controls

- PTH assay controls: the PTH-raising alleles at *CYP24A1* (rs6127099), *CASR* (rs73186030), and *RGS14*
  (rs4074995) all raise UK Biobank Olink PTH.
- Kidney and vitamin D negative controls: eGFR, chronic kidney disease, renal failure, dialysis, creatinine, cystatin
  C, 25-hydroxyvitamin D, and vitamin D deficiency.
- *C1orf185* truncating allele (rs184105748, Gln84Ter) as a test of the host gene: calcium unchanged.
- Tissue specificity: H3K27ac in six other tissues, all of which mark the *CDKN2C* promoter (positive control).
- GTEx: a *SORT1* variant returns 39 eQTL rows, so a lead with none is a real absence in the portal.
- Calcium-lead comparison (exploratory): PTH z of 332 other calcium leads, to see how unusual the
  lead's PTH rise is.

## Notes

- Pan-UKBB 227.2 (benign parathyroid neoplasm): the lead is present in the full file (OR 1.28, p 0.25); its proxy
  rs41287288 (r² = 1 with the lead in 1000 Genomes Europeans) gives the same answer (OR 1.27, p 0.27).
- The FinnGen PheWeb API returns association values only for endpoints with p < 0.05 (126 of 2,470); Fig. 1F
  plots those.
