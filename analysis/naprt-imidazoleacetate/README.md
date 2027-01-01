# NAPRT and imidazoleacetate riboside (naprt-imidazoleacetate)

Imidazoleacetate phosphoribosyltransferase (EC 6.3.4.8) joins imidazoleacetate, a product of histamine and histidine
breakdown, to phosphoribosyl pyrophosphate (PRPP) with ATP. It was described in rat liver in 1964 (Crowley 1964;
Moss et al. 1976) and has no assigned gene. The bet is that the enzyme is nicotinate phosphoribosyltransferase
(NAPRT), which runs the same kind of ATP-coupled ribosylation on nicotinate. The evidence is genetic and comes from
public summary statistics:

- The C allele of rs10094377 (GRCh38 chr8:143,601,980, inside *TIGD5*, 23 kb from *NAPRT*) raises
  1-ribosyl-imidazoleacetate (IAA-R) in spinal fluid (z = 24.9, n = 2,543), brain, plasma, and urine, positive in all
  eight studies, and modestly lowers imidazoleacetate in GCKD plasma and urine (z = -2.25 and -2.27). Twelve
  measurements of 1-methyl-4- and 1-methyl-5-imidazoleacetate show no clear effect (largest |z| = 2.06).
- The same allele is one of a few near-equivalent variants at the top of the *NAPRT* eQTL signal in eQTLGen blood
  (z = 104.6), raises NAPRT protein in UK Biobank plasma (z = 47.7), and is a significant *NAPRT*-raising eQTL in 47
  GTEx v8 tissues. Over 1,022 shared variants the spinal-fluid IAA-R z profile
  correlates with the *NAPRT* eQTL profile at r = 0.97, the highest of 32 genes with at least 10 shared variants.
- The IAA-R signal separates from the *PYCR3* K150N (rs2242090) signal for S-1-pyrroline-5-carboxylate (P5C) by
  approximate conditional analysis, and a second IAA-R signal (rs1062391) behaves like *NAPRT* expression and protein
  rather than *TIGD5* expression.
- GCKD plasma imidazoleacetate mirrors IAA-R across the locus (r = -0.91 over 259 variants, against CLSA IAA-R;
  -0.70 over 620 variants against spinal-fluid IAA-R).

No enzymology has been done. Published inhibitor data for the classic enzyme fit human NAPRT for salicylate and not
for aspirin, phenylbutazone, or indomethacin, and the lead variant also raises *TIGD5*. The web page text is
`content/bets/naprt-imidazoleacetate.json`.

## Inputs

All inputs are public and open access. `fetch_data.sh` downloads them; run it from the repository root
(`CHECK_ONLY=1` only checks that each source answers). Locations follow `shared/paths.py`: `DATA` defaults to `data/`,
`PUBLIC` to `data/public/`, and `DL` below means `DATA/naprt-imidazoleacetate/dl/`. Summary statistics are read by
remote tabix over chr8:143,350,000-143,850,000 (GRCh38), so only that window is stored.

| Input | Version used | Location |
|---|---|---|
| Spinal-fluid and brain metabolite GWAS (Wang et al. 2024): IAA-R GCST90318022 and GCST90318522, imidazoleacetate (brain) GCST90319135, 1-methyl-4-imidazoleacetate GCST90317966 and GCST90318430, 1-methyl-5-imidazoleacetate GCST90318062 and GCST90318584, P5C GCST90318235 | GWAS Catalog harmonized files | `DL/gwas/` |
| CLSA plasma (Chen et al. 2023): IAA-R GCST90199815, 1-methyl-4- GCST90199717, 1-methyl-5- GCST90199901, P5C GCST90200381 | GWAS Catalog harmonized | `DL/gwas/` |
| GCKD plasma and urine (Schlosser et al. 2023): IAA-R GCST90264280 and GCST90264281, imidazoleacetate GCST90264645 and GCST90264646, 1-methyl-4- GCST90264223 and GCST90264224, 1-methyl-5- GCST90264225 and GCST90264226 | GWAS Catalog harmonized | `DL/gwas/` |
| Knight ADRC plasma (Yang et al. 2025): IAA-R European GCST90615636 and African ancestry GCST90607312, 1-methyl-4- GCST90615512, 1-methyl-5- GCST90615772 | GWAS Catalog harmonized | `DL/gwas/` |
| HELIOS Singapore plasma IAA-R (Wang et al. 2025) GCST90557837; blood imidazoleacetate missingness (Faquih et al. 2026) GCST90840445, a logistic GWAS of the odds that imidazoleacetate is missing, which the GWAS Catalog record labels as levels | GWAS Catalog harmonized | `DL/gwas/` |
| UK Biobank Pharma Proteomics Project NAPRT protein (Olink; summary statistics of Loya et al. 2025) GCST90469999 | GWAS Catalog harmonized | `DL/gwas/` |
| Study metadata (sample size, ancestry) for every accession above | GWAS Catalog REST API v2 (December 2026) | `DL/gwas_meta/` |
| eQTLGen phase I cis-eQTLs, all SNP-gene pairs at FDR < 0.05 (Võsa et al. 2021) | 2019-12-11 release | `DL/eqtlgen/` |
| 1000 Genomes high-coverage phased panel, chr8 window, and pedigree (Byrska-Bishop et al. 2022) | 30x release, 2020 | `DL/kg30x/` |
| GTEx single-tissue eQTLs at chr8_143601980_T_C_b38 | GTEx API v2, v8 dataset | `DL/gtex/` |
| Open Targets Platform `study`, `credible_set`, `credible_set_variant` (about 4.4 GB) | release 26.12 | `DL/opentargets_26.12/` |
| GENCODE gene annotation | release 44 | `PUBLIC/raw/gencode_v44_annotation.gtf.gz` |

`EQTLGEN_MIRROR` and `OT_MIRROR` may name local directories that hold the same eQTLGen file or a complete Open Targets
26.12 mirror; `fetch_data.sh` then links them instead of downloading. The GWAS Catalog REST API and GTEx API can change
over time; the cached files in `DL/` are the ones the analysis used. The inhibitor values in Fig. 2E are typed in
`05_fig2.py` from Moss et al. 1976 (Table II) and Minazzato et al. 2023 (Table 1) and listed in `cited_numbers.tsv`.

## Run order

`bash analysis/naprt-imidazoleacetate/run_all.sh all` runs everything (downloads are cached). `bash
analysis/naprt-imidazoleacetate/run_all.sh figures` rebuilds `numbers.json` and the figures from `results/`.
`python3 tools/check_repro.py naprt-imidazoleacetate` deletes the outputs, re-runs the pipeline, and checks that
`numbers.json` and the figures come out identical. Set `BB_PYTHON` for the Python interpreter (default `python3`) and
`BB_TABIX` for tabix. The analysis used Python 3.12 with pandas, numpy, pyarrow, and matplotlib 3.10, and htslib
tabix.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads the inputs above | network |
| `01_locus.py` | effects of rs10094377-C in every file, with standardized effects; LD with the lead in 525 unrelated Europeans (CEU, TSI, FIN, GBR, IBS; parents removed); proxies at r2 >= 0.8; eQTLGen rows in the window (matched by rsID); z-profile correlations of IAA-R with each gene's eQTL profile; approximate conditional analyses (lead against K150N, lead against rs1062391); substrate mirror correlations; GTEx eQTLs at the lead | one core, under 2 GB, about 2.5 minutes |
| `02_ot.py` (`02_ot.sbatch`) | Open Targets credible sets that contain the lead or a proxy, and every IAA-R and P5C credible set in the window | sent to SLURM by `run_all.sh` (2 cores, 24 GB, under a minute) |
| `03_numbers.py` | merges the per-step numbers into `numbers.json` and adds derived values (conditional ratios, counts, fine-mapping posteriors, distance to *NAPRT*) | seconds |
| `04_fig1.py`, `05_fig2.py` | Figures 1 and 2 | seconds |

## Outputs

- `numbers.json`: every number quoted in the web text.
- `results/`: `lead_table.tsv`, `ld_eur.tsv`, `proxies_r2_0.8.tsv`, `eqtlgen_region.tsv`, `zprofile.tsv`,
  `zprofile_points.tsv`, `conditional.tsv`, `mirror.tsv`, `mirror_points.tsv`, `region_plot.tsv`, `genes_region.tsv`,
  `gtex_rs10094377.tsv`, `numbers_locus.json` (step 01); `ot_proxy_sets.tsv`, `ot_window_sets.tsv`,
  `numbers_ot.json` (step 02).
- Figures: `figures/fig1.{pdf,png}` and `figures/fig2.{pdf,png}`, copied to `site/assets/figures/naprt-imidazoleacetate/`.

## Methods in brief

- Effects are aligned to the C allele of rs10094377 (T>C); z = beta / standard error. Palindromic variants are matched
  on the forward strand, which both the harmonized GWAS files and eQTLGen report.
- Standardized effect per allele: z / sqrt(2 f (1 - f) (n + z^2)), with f the C allele frequency and n the per-variant
  sample size when the file gives it, otherwise the study sample size from the GWAS Catalog; the z^2 term keeps the
  variance explained by the variant in the trait standard deviation. It is not computed for the
  Faquih et al. study, whose outcome is binary.
- z-profile: Pearson correlation between IAA-R z and each gene's eQTLGen z over shared variants in the window, after
  aligning alleles. Genes with at least 10 shared variants are ranked; for *TIGD5* and *PYCR3* (eQTLGen PYCRL) the
  comparison with *NAPRT* (eQTLGen NAPRT1) is repeated on the variants both genes share. The eQTLGen file holds only
  significant (FDR < 0.05) variant-gene pairs, so variants with no blood expression effect are absent from each profile.
- Approximate conditional z for variant 1 given variant 2: (z1 - r z2) / sqrt(1 - r2), with r the signed allele
  correlation from the 1000 Genomes panel. eQTLGen z values are first scaled by sqrt(n_max / n) to a common sample size.
- Mirror: Pearson correlation of imidazoleacetate z and IAA-R z over variants present in both files with |z| >= 3 in
  either. The level studies are GCKD plasma and urine and brain (Fig. 2D plots GCKD plasma against CLSA IAA-R). The
  Faquih et al. study models the odds that imidazoleacetate is missing, so it is reported separately and is not
  counted as a level study or shown in Fig. 1B.
- Open Targets: credible sets (SuSiE-inf or PICS, as released) with any variant at r2 >= 0.8 with the lead, and all
  IAA-R and P5C sets whose lead lies in the window.

## Controls and what does not fit

- Two methylated imidazoleacetates in the same cohorts (12 measurements): largest |z| = 2.06.
- P5C: conditioning on K150N removes the lead's P5C association in CLSA (-12.8 to 1.26), and six of eleven P5C credible
  sets in the window are led by K150N with posterior probability 0.99 to 1; no IAA-R set is.
- *TIGD5*: the lead lies inside the gene and raises its expression in blood (z = 28.3). Its eQTL profile fits IAA-R
  less well than *NAPRT*'s (r 0.91 against 0.97 in spinal fluid), its second signal is stronger than its first (ratio
  2.15, against 0.56 for IAA-R), and GTEx lists no *TIGD5* association for the lead, but genetics does not exclude it.
- In brain and CLSA plasma, the *PYCR3* profile correlates slightly more strongly with IAA-R than *NAPRT*'s does on
  *PYCR3*'s own 17 to 19 variants; on the variants the two genes share, *NAPRT* fits better in all three IAA-R studies.
- Conditional values depend on the LD panel. With 1000 Genomes 30x Europeans, r2(lead, K150N) is 0.31 and
  r2(lead, rs1062391) 0.44; a different panel gives somewhat different conditional z values without changing which
  signal each trait follows.
- Brain imidazoleacetate does not mirror IAA-R (r = 0.44 over 104 variants, n = 405), and the African ancestry Knight
  ADRC plasma study (n = 417) shows no IAA-R effect (z = 0.58).
- The substrate effects at the lead are nominal (GCKD plasma z = -2.25, urine -2.27). In the Faquih et al. blood GWAS of
  missing values, the C allele lowers the odds that imidazoleacetate is missing (z = -4.14), and across the locus
  alleles that raise CLSA IAA-R do the same (r = -0.97 over 242 variants). If missing values mark low levels, this runs
  against the substrate fall seen in GCKD. The deposited file does not state how the outcome was coded, so this
  direction rests on the paper's description of its effects as odds of missingness; the catalog record also gives
  1,482 individuals, against 594 and 4,165 in the paper's two cohorts.
- Inhibitors: salicylate inhibits the rat-liver enzyme and human NAPRT similarly at 0.5 mM (51% and 58%), aspirin does
  not (62% and 11%), and phenylbutazone and indomethacin, which inhibit NAPRT in platelet lysate, did not inhibit the
  rat-liver enzyme (tested in ethanol, which itself inhibited).
