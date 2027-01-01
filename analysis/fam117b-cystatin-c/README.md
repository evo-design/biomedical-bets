# FAM117B-lowering haplotype, plasma cystatin C, and myeloid light scatter (fam117b-cystatin-c)

The bet: a common haplotype that lowers *FAM117B* expression (lead rs10208580-G, 29.7% of European chromosomes) may
raise plasma cystatin C without changing creatinine or kidney filtration, alongside light-scatter increases restricted
to monocytes, dendritic cells, and HLA-DR+ NK cells. The allele raises cystatin C in 400,940 Pan-UK Biobank Europeans
(z 20.0) with creatinine flat (z 0.95), urea slightly up (z 3.06), and no rise in FinnGen chronic kidney disease
(OR 1.01); it raises cystatin C on Olink (z 3.71) while three other filtered proteins move in different directions (prostaglandin D
synthase up, z 2.07; β2-microglobulin flat; α1-microglobulin down, z -2.63); the regional cystatin C signal
follows the whole-blood *FAM117B* eQTL (R² 0.90 over 1,074 variants) more than *ICA1L* (0.16) or *BMPR2* (0.29); and
it raises monocyte scatter traits in the INTERVAL Sysmex data (side scatter z 30.3; other cells |z| <= 3.85) and only
myeloid and HLA-DR+ NK scatter traits among 1,005 BloodVariome traits. The mechanism is unresolved, the lysosomal panel
moves in both directions, and *ICA1L* is not excluded. The web page text is `content/bets/fam117b-cystatin-c.json`.

Credit: Marongiu et al. 2022 (an intronic *FAM117B* variant and monocyte volume and side scatter); Homilius et al. 2023
(a nearby *BMPR2*-assigned variant and monocyte side scatter after ex vivo perturbation); Kleeman et al. 2023 (monocytes
secrete cystatin C); Xu et al. 2011 (immune control of cystatin C synthesis in mice); Titan et al. 2026 (loci acting on
cystatin C independently of kidney function bias filtration estimates). The sarcoidosis association of the locus is
published (Yuan et al. 2025; Ricci et al. 2025). This analysis reads published association results and combines them;
it recomputes no association from individual-level data.

## Inputs

All inputs are public and need no login. `fetch_data.sh` (which calls `00_fetch.py`) downloads them to
`DL = DATA/fam117b-cystatin-c/dl/` (`DATA` defaults to `data/`, see `shared/paths.py`); files already present are kept.
Downloaded on 28 and 29 December 2026.

| Input | Version used | Location |
|---|---|---|
| Pan-UK Biobank summary statistics, both sexes, inverse-rank-normalized, European-ancestry columns: fields 30720 (cystatin C), 30700 (creatinine), 30670 (urea), 30130 (monocyte count), 30000 (white cell count), 30140 (neutrophil count), 30120 (lymphocyte count); phenotype manifest for sample sizes | public S3 bucket `pan-ukb-us-east-1`, rows in GRCh37 chr2:202,700,000-204,300,000 read by remote tabix | `DL/panukb/`, `DL/panukb_phenotype_manifest.tsv.bgz` |
| eQTLGen cis-eQTLs (Võsa et al. 2021), whole blood, up to 31,684 people | 2019-12-11 release, FDR < 0.05, probe level | `DL/2019-12-11-cis-eQTLsFDR0.05-ProbeLevel-CohortInfoRemoved-BonferroniAdded.txt.gz` |
| Akbari et al. 2023 Sysmex blood cell morphology GWAS, INTERVAL, 63 traits | GWAS Catalog GCST90281192-GCST90281254, harmonized files, rows in GRCh38 chr2:202,620,000-202,627,000; study list from the GWAS Catalog REST API v2 | `DL/akbari/` |
| Loya et al. 2025 UK Biobank Olink GWAS, 47,745 European-ancestry participants: cystatin C (GCST90468894), β2-microglobulin, prostaglandin D synthase, α1-microglobulin, and 31 lysosomal proteins (accessions in `00_fetch.py`) | GWAS Catalog harmonized files, same window | `DL/loya/<accession>_<protein>.tsv` |
| FinnGen release 12: N14_CHRONKIDNEYDIS and D3_SARCOIDOSIS; release manifest for case counts | public bucket `finngen-public-data-r12`, same window | `DL/finngen/`, `DL/finngen_R12_manifest.tsv` |
| BloodVariome (Lopez de Lapuente Portilla et al. 2026, bioRxiv) Supplementary Tables S4B and S4D | Europe PMC preprint PPR1217052 supplementary files (the Europe PMC zip download can arrive truncated; the file used has sha256 b407dd624008b4e411aa9517396a797c73c7d753fc25e114153a70581e353e70, 10,086,139 bytes) | `DL/EMS215071-supplement-Supplementary_Tables.xlsx` |

## Run order

`bash analysis/fam117b-cystatin-c/run_all.sh all` from the repository root (about a minute on one core after the
downloads, under 2 GB):

1. `fetch_data.sh` / `00_fetch.py`: downloads (cached).
2. `01_extract.py`: eQTLGen rows in the region and the BloodVariome rows of credible set cs_126 (candidate genes
   *FAM117B* and *ICA1L*), written to `DATA/fam117b-cystatin-c/work/`.
3. `02_analyze.py`: every number of the page; writes `results/*.tsv` and `results/numbers_02.json`.
4. `03_numbers.py`: `numbers.json` with derived values.
5. `04_fig1.py` and `05_fig2.py`: `figures/fig1.{pdf,png}` and `figures/fig2.{pdf,png}`, copied to
   `site/assets/figures/fam117b-cystatin-c/`.

`run_all.sh figures` repeats steps 4 and 5 from existing results.

## Outputs

- `results/panukb_lead.tsv`: rs10208580-G effects on cystatin C, creatinine, urea, and four blood counts (Fig. 1A).
- `results/olink_lead.tsv`: effects on cystatin C, three filtered proteins, and 31 lysosomal proteins (Fig. 1A and B).
- `results/eqtl_profile.tsv` and `results/eqtl_points.tsv`: regional z-score comparison of cystatin C with whole-blood
  eQTLs of nearby genes (Fig. 1C to E).
- `results/akbari_profile.tsv`: effects on the 63 Sysmex traits (Fig. 2A).
- `results/bloodvariome_traits.tsv`: the 1,005 BloodVariome traits of credible set cs_126 with lineage labels (Fig. 2B).
- `numbers.json`: every number quoted on the page; `cited_numbers.tsv` lists the numbers taken from papers or used as
  parameters or identifiers.

## Notes

- All effects are oriented to the *FAM117B*-lowering allele, rs10208580-G (GRCh37 chr2:203,490,441; GRCh38
  chr2:202,625,718). rs10208580 is present in all 63 Sysmex files; the code would fall back to the proxy rs72926952-T
  only for a file that lacked it, and none did.
- The BloodVariome lead variant is chr2:202,613,145 (GRCh38), 12.6 kb from rs10208580. Its effect-allele symbol is not
  legible in Table S4B/S4D; the effect allele was taken from its frequency (29.6%, matching rs10208580-G at 29.7%) and
  the sign agreement with the Sysmex data. Pan-UK Biobank gives the same cystatin C signal at that variant (z 20.0); the
  code checks that Pan-UK Biobank has one biallelic row there (GRCh37 chr2:203,477,868, C>A) and orients the effect to A,
  the allele whose European frequency (29.7%) matches the atlas effect-allele frequency.
- z-scores are β / standard error throughout. In the Loya files some reported P values are smaller than the β and
  standard error imply; the page quotes z-scores only.
- The regional comparison keeps variants with Pan-UK Biobank European minor allele frequency above 1% and matched
  alleles; R² is computed on the 1,074 variants that are significant eQTLs (FDR < 0.05) for all three genes (each
  gene's own significant set is in `results/eqtl_profile.tsv`: R² 0.84, 0.06, and 0.16). The public eQTLGen release
  lists only FDR < 0.05 pairs, so weak eQTLs are absent; this raises R² and leaves the empty band around zero in
  Fig. 1C to E.
- BloodVariome lineages come from the cell population named in each trait (after "in", or before "% of" or
  ", absolute count"); the few ratio traits are T-cell based.
