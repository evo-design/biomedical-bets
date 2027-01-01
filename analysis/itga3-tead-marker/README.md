# ITGA3 RNA as a marker of TEAD1 dependency and IAG933 response

The bet: in cancer cell lines, low RNA of *ITGA3* (integrin α3) may mark resistance to the YAP–TEAD inhibitor IAG933
and independence from TEAD1, and high *ITGA3* the reverse. *ITGA3* is a YAP/TEAD target gene, and the marker overlaps
broader YAP/TAZ signatures: it adds to the published four-gene TEAD score, adds less beyond a 57-gene YAP signature,
and adds nothing measurable beyond an 80-gene YAP/TAZ signature. This folder regenerates every number and figure on
the page from public data.

## Inputs

| Input | Version / source | Used for |
|---|---|---|
| DepMap Public 24Q4: `Model.csv`, `CRISPRGeneEffect.csv` (Chronos), `OmicsExpressionProteinCodingGenesTPMLogp1.csv` | figshare article 27993248 | RNA, CRISPR gene effects, lineages, donor split |
| DepMap Public 26Q1 `CRISPRGeneEffect.csv` | figshare article 31660582 | lines screened after 24Q4 (exploratory) |
| DEMETER2 combined RNAi scores (McFarland et al. 2018) | figshare article 6025238, v6 | TEAD1 knockdown |
| Chapeau et al. 2024, *Nature Cancer*, Source Data (supplementary file 2, sheet "Fig 1i") | PMC11286534 open-access copy, SHA-256 e0a83377... | IAG933 GI50 and Amax in 283 lines; published four-gene score |
| Kanai et al. 2024, *Cancers*, supplementary archive, Table S1 ("YAP/TAZ Up", 80 genes) | PMC10930532 open-access copy | YAP/TAZ signature (78 of the 80 genes measured in DepMap) |
| MSigDB C6 `CORDENONSI_YAP_CONSERVED_SIGNATURE` (M2871; Cordenonsi et al. 2011) | gsea-msigdb.org JSON, SHA-256 9aee9a12... | 57-gene YAP signature |
| TCGA PanCanAtlas EB++ RNA-seq, ABSOLUTE purity, sample annotations | GDC publication files | bulk *ITGA3* and four-gene score against purity |
| Sanger tumour organoid biobank (Herranz-Ors et al. 2026, *Nature*), supplementary tables 2, 3, 6 | PMC13581617 open-access copy | transfer test in organoids |

`fetch_data.sh` downloads every file (about 4.6 GB, cached; existing files are kept).

## Run order (from the repository root)

```
bash analysis/itga3-tead-marker/run_all.sh all       # fetch, 01, 02, 03, figures (about 25 minutes, one core)
bash analysis/itga3-tead-marker/run_all.sh figures   # 03 and figures from existing results/
```

| Step | Script | Resources | Output |
|---|---|---|---|
| fetch | `fetch_data.sh` | network | `$BB_DATA/itga3-tead-marker/dl/`, `$BB_PUBLIC/data/depmap_24q4/` |
| 01 | `01_extract.py` | 1 core, under 1 GB, about 15 minutes (mostly reading files) | `$BB_DATA/itga3-tead-marker/extract/` |
| 02 | `02_analysis.py` | 1 core, under 1.5 GB, about 8 minutes | `results/*.tsv`, `results/numbers_02.json` |
| 03 | `03_numbers.py` | seconds | `numbers.json` |
| figures | `04_fig1.py`, `05_fig2.py` | seconds | `figures/fig1.*`, `figures/fig2.*`, site copies |

`01_compute.sbatch` runs steps 01 and 02 as one SLURM job when `BB_SLURM=1` is set.

## Methods in brief

- IAG933 data: the 283 lines of the Fig. 1i source data (the figure legend also gives 283; the paper's main text gives
  263) are matched to DepMap models by cell-line name (upper case,
  letters and digits only; names that are not unique on either side are dropped), then one model per patient is kept
  (275 lines). A GI50 of 30 µM, the largest value in the data, means no half-maximal inhibition in the tested range
  ("not inhibited"). Blood lines are those of the Myeloid and Lymphoid lineages.
- Partial correlations are rank based: outcome and marker ranks are regressed on lineage indicators (lineages with
  fewer than 3 lines pooled) and the ranks of covariates, and the residuals are correlated. Intervals are Fisher's
  with n − 3 − q degrees of freedom for q covariates.
- Signature scores are mean z scores of log2(TPM + 1) over the signature genes (z across all DepMap models with
  RNA). Neither signature contains *ITGA3*. In the IAG933 data the published four-gene score is used; in DepMap
  analyses the mean log2(TPM + 1) of the four genes.
- Donor split: one unengineered model per patient with Chronos and RNA data, fibroblast lines excluded, lineages with
  at least 9 donors (1,047 donors, 24 lineages); a third of each lineage drawn as held out with
  `numpy.random.default_rng(9013)` (347 held out, 700 discovery). This reproduces the split of an earlier exploratory
  scan in which the *ITGA3*–TEAD1 pair was noticed; tail cut-offs are the 15th and 85th percentiles of *ITGA3* in the
  discovery donors, and a line is TEAD1-dependent at a gene effect of −0.5 or below.
- Prediction: linear models of log10 GI50 fitted with one lineage left out at a time; the area under the ROC curve
  for "not inhibited" and its gain from adding *ITGA3* (bootstrap of lines with predictions fixed, 2,000 resamples).
- TCGA: primary tumours, EB++ values clipped at 0 and log2(1 + x), aliquots averaged, ABSOLUTE purity from called
  samples; Spearman correlation with purity in each cancer type with at least 30 tumours (same rules as the
  companion analysis `analysis/tead-score-stroma`).
- Organoids: one organoid per individual with RNA and CRISPR data, individuals also in DepMap excluded; for the few
  organoids screened with both CRISPR libraries, the screen with the majority library is kept; partial correlation of
  *ITGA3* RNA with TEAD1 log fold change adjusted for tissue and library.

## Controls

- Positive control: the published four-gene score correlates with GI50 at ρ = −0.662 over all 283 lines, as stated in
  the source data.
- Negative control: *ITGA3* shuffled within lineage (1,000 permutations) for the GI50 partial correlation.
- Specificity: *ITGA3* RNA against TEAD2, TEAD3, TEAD4, YAP1, WWTR1, ITGA3 and ITGB1 knockouts and against all
  17,102 knockouts; *ITGA3* against all expressed genes for GI50 and for TEAD1 dependency.
- Confounding by lineage: lineage adjustment, solid-tumour lines only, and leaving out one lineage at a time.
- Held-out donors for the CRISPR result; RNAi lines from donors outside the CRISPR set.

## What does not hold or is weak

- Beyond the 80-gene YAP/TAZ signature (78 genes measured), *ITGA3* adds nothing measurable (partial ρ −0.11 for GI50 and −0.05 for
  held-out TEAD1, intervals including zero; no gain in prediction).
- Most of the drug signal is resistance at the 30 µM ceiling: among inhibited lines only, the adjusted correlation is
  −0.16 with an interval reaching zero.
- *ITGA3* was selected from the CRISPR analysis and stood out in several follow-up checks, so the drug analysis is
  exploratory and its genome-wide rank overstates how surprising it is.
- Transfer to tumour-derived organoids is weak (see `results/organoid_partial.tsv`).
- The purity comparison in TCGA is against the four-gene score only; the broad YAP/TAZ signatures were not tested
  against purity, so any practical advantage of bulk *ITGA3* is shown only relative to the four-gene score.
- The CRISPR knockout ranking is a ranking of correlations across lines; reading *ITGA3* as a readout of the program
  (its own knockout shows no link) is an interpretation, and redundancy among α integrins could hide a role.
- Cell lines only; the CRISPR, RNAi and drug data share many lines.

## Outputs

`results/` holds the tables behind every number (`iag933_*`, `crispr_*`, `genomewide_*`, `rnai_tead1.tsv`,
`new26q1_tead1.tsv`, `tcga_purity.tsv`, `organoid_*`) and `numbers_02.json`; `numbers.json` collects the numbers on
the page; `figures/fig1` and `figures/fig2` are the page figures. `cited_numbers.tsv` lists numbers taken from papers
or set as parameters, and `refs.tsv` the references checked with `shared/bibcheck.py`.
