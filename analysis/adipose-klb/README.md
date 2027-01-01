# Adipose beta-klotho may dip during active weight loss and recover at stable weight

Analysis behind the Biomedical Bets page `content/bets/adipose-klb.json`.

**Hypothesis.** Beta-klotho (*KLB*), the co-receptor that FGF21 and FGF21-analogue drugs need to signal through FGFR1
in fat, dips in subcutaneous adipose tissue while people are actively losing weight and recovers once their weight is
stable. Years after bariatric surgery, bulk rises in *KLB* relative to *FGFR1* may mostly reflect a larger adipocyte
share of the biopsy (exploratory). A single biopsy value of adipose *KLB* would then report the phase of weight loss and
the tissue mix more than a lasting receptor level. The page does not claim that the dip changes the response to FGF21
drugs.

**What the code shows.** Within the same people, *KLB* minus *FGFR1* falls during weight loss in three diet trials
(Yoyo, GSE77962: median -0.572 log2, 40 of 46 fell; DiOGenes, GSE60946: *KLB* -0.960 in 135 people; Prague,
GSE11975: 8 of 8 fell) and 3 months after surgery (GSE65540: -0.596, 19 of 22), and rises again at stable weight
(Yoyo +0.372, 39 of 46; DiOGenes +0.705; Prague 8 of 8). The fall holds against every subset of 11 or 12 structural
adipocyte genes but moves with lipogenic genes. Years after surgery, a 5-year rise (GSE199063, +0.445) vanishes against
structural genes, and in single-nucleus data (Loft et al.) the change in cell-group proportions accounts for +0.533 of
a mean +0.799 rise while *KLB* within adipocytes barely moves. Two other late cohorts disagree with each other: no rise
at 1 year (GSE72158), and a rise that survives adipocyte normalisation at 2 years in 8 pairs (GSE66921).

## Inputs

| Input | Version / accession | Used for |
|---|---|---|
| GEO GSE65540 processed counts (`GSE65540_SAT_processed_counts.txt.gz`) | downloaded 25 December 2026 | subcutaneous fat RNA-seq before and 3 months after surgery |
| GEO GSE77962 series matrix; GPL11532 annotation | same | Yoyo diet trial, three visits, body weight |
| GEO GSE60946 series matrix; GPL19141 platform table | same | DiOGenes qPCR panel, three visits |
| GEO GSE11975 series matrix; GPL1708 annotation | same | Prague two-colour arrays, dye-swapped direct comparisons |
| GEO GSE199063 series matrix; GPL23126 platform table (ID and `gene_assignment` columns) | same | women 2 and 5 years after gastric bypass |
| GEO GSE72158 series matrix; GPL10558 annotation | same | 1 year after surgery |
| GEO GSE66921 series matrix; GPL13607 platform table | same | 2 years after surgery, two-colour arrays |
| GEO GSE176171 human 10x counts, barcodes, features, cell metadata (Emont et al. 2022) | same | adipocyte enrichment of *KLB* and *FGFR1* in subcutaneous nuclei |
| Loft et al. 2026 single-nucleus archive, OSF project gqdfz (`aspc_adi_macro.*`, `all_cells.visits`) | same | composition decomposition after surgery |

`fetch_data.sh` downloads everything into `${BB_DATA:-data}/adipose-klb/{geo,emont,loft}/` and keeps existing files
(the GEO files total about 200 MB, the Emont files about 800 MB, the OSF archive 1.8 GB). The OSF download is an
unversioned project archive, so `fetch_data.sh` checks the byte size of each Loft member used; md5 sums of the copies
analyzed (downloaded December 22, 2026): `all_cells.visits` be061e67fc18f47353075bfa39a5d7e0,
`aspc_adi_macro.cells` e66cce146411ef2ea4dee3af009836ce, `aspc_adi_macro.genes` 69c2b7861fcce2b94fb0441f541d584c,
`aspc_adi_macro.annotation` 5bbae5dcc8ca233372072ecf9e420251, `aspc_adi_macro.mtx` 3d52c8b4be341d2e0417b990073f7e9c. `CHECK_ONLY=1 bash
analysis/adipose-klb/fetch_data.sh` only checks that every URL answers.

## Run order

From the repository root (`BB_PYTHON` should point to a Python with numpy, pandas, scipy, statsmodels and matplotlib):

```
bash analysis/adipose-klb/run_all.sh all       # fetch (cached), steps 01-03 in one SLURM job, numbers, figures
bash analysis/adipose-klb/run_all.sh figures   # numbers.json and figures from existing results/
```

| Step | What it does | Resources |
|---|---|---|
| `01_bulk.py` | Paired within-person changes in the seven bulk cohorts: *KLB* minus *FGFR1*, minus structural adipocyte genes (also every non-empty subset), minus lipogenic genes, single genes, immune genes, body weight (Yoyo), fell-then-rose counts, the Yoyo dip against weight loss (Spearman, pooled, within each diet, and adjusted for diet), and a composition regression with its *PLIN4* control (GSE199063). Writes `results/bulk_contrasts.tsv`, `results/bulk_subsets.tsv`, `results/person_changes.tsv`, `results/n01.json`. | about 2 minutes, 1 GB |
| `02_singlenuc.py` | Streams the Loft count matrix once into per patient x visit x cell-group pseudobulk counts (`$BB_DATA/adipose-klb/work/loft_pseudobulk.npz`), and the Emont matrix once for adipocyte against other-nucleus counts per million in subcutaneous samples (`results/emont_ratios.tsv`, `results/emont_donors.tsv`). | about 2 minutes, under 8 GB |
| `03_decompose.py` | Shapley split of the post-surgery change in mixed-nuclei gene minus *FGFR1* into cell-group proportions, counts per nucleus and within-group change, with positive controls, *FGFR1*-like negative controls and a null of 79 genes matched to *KLB*. Donors 25 and 29 also appear as `_poolA`/`_poolB` in a second batch of genotype-pooled libraries that holds their visit-3 nuclei and a second visit-1 sample; these nuclei are merged with the same donor, and a sensitivity run leaves both donors out (`klb_no_pooled`). Writes `results/loft_donors.tsv`, `results/loft_genes.tsv`, `results/loft_adipocyte_share.tsv`, `results/n03.json`. | about 1 minute |
| `05_numbers.py` | Merges the step outputs into `numbers.json` with derived percentages. | seconds |
| `06_fig1.py`, `07_fig2.py` | Figures 1 and 2 (`figures/fig1.*`, `figures/fig2.*`, copied to `site/assets/figures/adipose-klb/`). | seconds |

`run_step.sbatch` runs steps 01 to 03 in one job; its partition line is specific to our cluster.

## Definitions

- Expression: log2(CPM + 1) of counts summed per gene symbol (GSE65540); deposited RMA or SST-RMA values averaged over
  probe sets per gene (GSE77962, GSE199063); log2 of the deposited quantile-normalised signal (GSE72158); log2 of the
  deposited *GUSB*-normalised qPCR values (GSE60946); for the two-colour arrays (GSE11975, GSE66921), deposited log
  ratios oriented to later minus earlier sample, median over probes per gene, dye swaps averaged within person.
- Structural adipocyte genes: *ADIPOQ*, *PLIN1*, *FABP4*, *PLIN4*, *CIDEC*, *LIPE*, *PNPLA2*, *GPD1*, *CD36*, *LPL*,
  *PPARG*, *CIDEA* (11 in GSE77962, which lacks *CIDEC*, in GSE11975, which lacks *CIDEA*, and in GSE72158, which
  lacks *PLIN4*; 4 on the DiOGenes panel). Lipogenic
  genes: *SLC2A4*, *FASN*, *SCD*, *ACACA*, *ELOVL6*, *DGAT2*, *LEP* (5 on the DiOGenes panel).
- Statistics: paired medians with 95% percentile-bootstrap CIs over people (20,000 resamples, fixed seed), Wilcoxon
  signed-rank tests; single-nucleus terms are means with bootstrap CIs over patients.

## Outputs

- `numbers.json`: every number on the page (`bulk`, `subsets`, `cohorts`, `loft`, `emont`, `loft_genes`, `derived`).
- `results/*.tsv`: per-contrast, per-subset, per-person and per-patient tables.
- `figures/fig1.png`, `figures/fig2.png` and PDFs.
- `cited_numbers.tsv`: literature numbers, design facts and analysis parameters shown on the page; `refs.tsv`:
  references (check with `python3 shared/bibcheck.py analysis/adipose-klb/refs.tsv`).

## Controls and what fails

- Dilution: *KLB* minus every non-empty subset of the structural genes is negative in the loss phase and positive in
  the recovery phase for every subset in GSE65540, Yoyo and Prague.
- Specificity: *KLB* moves with the lipogenic genes (Yoyo: +0.009 and +0.003 relative to their mean), so the dip is
  part of a known nutrient-responsive programme of adipocytes and is not specific to the FGF21 pathway.
- Decomposition calibration: the seven stable adipocyte genes drawn as positive controls in Fig. 2D (*PLIN1*, *PLIN4*,
  *ADIPOQ*, *LIPE*, *PNPLA2*, *CIDEA*, *CIDEC*) minus *FGFR1* put 73% to 138% of their change in the proportions
  term, the lowest being *PLIN1* (73%, within-group +0.141), whose split resembles that of *KLB* (67%, +0.205);
  *GPD1*, computed alongside and not drawn, puts 47% in the proportions term with a within-group rise of +0.542; *SLC2A4* and *LEP* show large within-group changes; 11 genes distributed like *FGFR1* across the three cell
  groups give a proportions term of +0.018. A cruder negative-control rule, matching only the adipocyte share, gives
  -0.198 and is reported.
- What fails or disagrees: the composition regression in GSE199063 fails its *PLIN4* positive control; in GSE199063
  the 5-year rise vanishes against all 12 structural genes (-0.043) but not against the 11 without *CIDEA* (+0.144,
  95.9% of 2,047 subsets positive), because *CIDEA* itself rises after surgery and during weight loss in every cohort
  that measures it (+2.565 at 5 years); GSE72158 shows
  no rise at 1 year; GSE66921 (8 pairs, 2 years) shows a rise that survives structural-gene normalisation; recovery
  in Yoyo and DiOGenes is to about baseline, not above it; within adipocytes, a dip during the lifestyle phase of the
  Loft study is not seen. The late-surgery composition account is exploratory.
