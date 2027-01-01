# mash-mouse-acss2-klb

**Hypothesis.** Common diet-based mouse MASH models lower liver RNA for *Acss2* (9 of 10 datasets) and the FGF21
co-receptor *Klb* (beta-Klotho, 10 of 10 datasets) far more than human MASH changes either gene. In an exploratory
analysis, the mouse *Acss2* and *Acly* decreases go loosely with repression of SREBP2 sterol-synthesis targets, which
every MASH diet with 1.25% to 2% cholesterol shows (the 0.2% HFHS diet barely does), but within GSE99010 the repression follows carbon tetrachloride injury
more than the Western diet; the *Klb* decrease is not explained by sugar feeding and may partly reflect cell mix.

Web copy: `content/bets/mash-mouse-acss2-klb.json`. Figure: `figures/fig1.png` (copied to
`site/assets/figures/mash-mouse-acss2-klb/fig1.png`).

## Inputs (all public; `fetch_data.sh` downloads to `${BB_DATA:-data}/mash-mouse-acss2-klb/dl/`)

| Input | Source | Used for |
|---|---|---|
| GSE135251, GSE126848, GSE48452 (GPL11532), GSE167523, GSE130970, GSE193066 | Author count/GCT matrices and series matrices, NCBI GEO | 6 human discovery MASH cohorts (569 samples) |
| GSE162694, GSE213621 | Author count/FPKM tables and series matrices, NCBI GEO | 2 independent human validation cohorts (349 samples) |
| GSE301751, GSE310507, GSE119340, GSE120977, GSE156918, GSE275176, GSE99010 | Author expression matrices and series matrices, NCBI GEO | 7 mouse discovery MASH models (GAN x2, diet NASH on the AMLN diet D09100301, CDAHFD, MCD, HFHS on TD.88137 with 0.2% cholesterol, Western diet + CCl4 against normal diet + oil; the normal diet + CCl4 and Western diet + oil arms of GSE99010 are analyzed separately and enter no meta-analysis) |
| GSE256063, GSE316023 | Author count matrices and series matrices, NCBI GEO | 3 extra mouse MASH datasets (AMLN; GAN room temperature and thermoneutral at week 23; 10 mouse MASH datasets total) |
| GSE110710 | Author liver read-count workbook, NCBI GEO | Cholesterol-free high-fructose and dextrose vs corn-starch chow controls |
| `Homo_sapiens.gene_info.gz`, `Mus_musculus.gene_info.gz`, `MRK_ENSEMBL.rpt`, `HOM_MouseHumanSequence.rpt` | NCBI Gene FTP and MGI (copies of December 27, 2026; MGI release of December 21, 2026; MD5 checked with a warning on mismatch, `STRICT_ANNOT=1` to stop) | Symbol mapping and 10,430 one-to-one mouse-human orthologs |

## Run order

```
bash analysis/mash-mouse-acss2-klb/run_all.sh all       # fetch (cached), DE, meta/checks, numbers.json, fig1
bash analysis/mash-mouse-acss2-klb/run_all.sh figures   # numbers.json and fig1 from existing results/
```

The entire pipeline runs on one core in about 2 minutes (<1.2 GB RAM), so no SLURM wrapper is needed. Set
`BB_PYTHON` to choose the Python interpreter (default `python3`).

| Step | What it does | Output |
|---|---|---|
| `fetch_data.sh` | Downloads all public GEO, NCBI Gene, and MGI inputs (~215 MB), skipping existing non-empty files | `DATA/mash-mouse-acss2-klb/dl/` |
| `01_de_cohorts.py` | Computes Welch differential expression and composition-adjusted OLS (`act`: immune, hepatocyte, cholangiocyte, and activated stellate marker sets; `quies`: immune, hepatocyte, cholangiocyte, quiescent stellate, and endothelial sets; lists in `common.py`) across all 8 human cohorts, 10 mouse MASH datasets, and 2 sugar-chow controls | `DATA/mash-mouse-acss2-klb/work/`, `results/datasets.tsv` |
| `02_meta_and_checks.py` | Stouffer meta-analysis, 10,430 one-to-one ortholog background and inversion-box ranks, SREBP2 dietary-cholesterol score, GSE99010 single-factor arms, and focal summary tables | `results/*.tsv`, `results/ortholog_background.tsv.gz` |
| `03_numbers.py` | Writes every displayed value | `numbers.json` |
| `04_fig1.py` | Draws Figure 1 (`fig1.pdf`, `fig1.png`) and copies `fig1.png` to `site/assets/figures/mash-mouse-acss2-klb/` | `figures/fig1.*`, site PNG |

## Controls and caveats

- **Fibrosis positive controls (`results/focal_meta.tsv`):** *COL1A1*, *LUM*, and *TIMP1* rise across all 6 human
  discovery cohorts (Z +12.26, +11.12, +8.31) and all 10 mouse MASH models (*Col1a1* discovery Z +14.09).
- **Pathway specificity:** SREBP1c fatty-acid synthesis targets (*Fasn*, *Acaca*, *Scd1*, *Srebf1*) rise in GAN and
  AMLN livers, separating SREBP2 cholesterol repression from blanket lipogenic downregulation.
- **Diet cholesterol (`results/cholesterol_scores.tsv`, column `diet_chol_pct`):** % cholesterol by weight from the
  diet descriptions (GAN and AMLN 2%, Western diet TD.120528 1.25%, HFHS TD.88137 0.2% total, CDAHFD and MCD none);
  `02_meta_and_checks.py` checks the HFHS value against the GSE275176 series matrix and groups the datasets as 1.25% to
  2%, 0.2%, and none.
- **Diet-composition control (`GSE110710`):** Cholesterol-free high-fructose chow strongly induces mouse *Acly*
  (+1.95, p = 0.009) and *Acss2* (+1.55, p = 0.034) while leaving *Klb* unchanged (+0.08, p = 0.62).
- **Cell-composition adjustment (`results/mouse_focal.tsv`, `results/human_focal.tsv`; `madj_*` keys in
  `numbers.json`):** The human *ACLY*, *ACSS2*, and *KLB* changes keep their direction after adjustment for liver
  cell-type marker scores. Over the 6 mouse datasets with at least 8 mice per group, the *Klb* fall (combined Z −5.98)
  is not significant in any dataset after adjustment (combined +1.29 and +0.33; GAN-1 −3.51 against +0.16 and +0.14),
  while *Acss2* keeps a combined adjusted Z of −3.47 and −3.56 (GAN-1 −2.46 and −2.91), so part of the mouse *Klb*
  decrease may reflect a changed cell mix. The `act` marker set includes fibrosis genes that rise with disease and can
  absorb part of a real effect; the `quies` set omits them and gives the same *Klb* result.
  Adjusted fits with no residual degrees of freedom (GSE119340, 3 vs 3, and GSE99010 Western diet + CCl4, 2 vs 2)
  are left blank (NaN) in `results/mouse_focal.tsv`.
- **GSE99010 arms (`results/gse99010_arms.tsv`):** normal diet + CCl4 lowers the SREBP2 score (−2.24) and *Acss2*
  (−1.46) about as much as Western diet + CCl4 (−1.79 and −1.60), while Western diet + oil barely moves them (−0.22
  and +0.01), so in this dataset the sterol-gene repression tracks liver injury more than dietary cholesterol.
- **Limitations:** Human *ACSS2* reaches Z > 1.96 in only 1 of 8 cohorts and human *KLB* drops significantly in
  GSE193066 (Z −2.20) and GSE162694 (Z −2.39); all data are bulk RNA; and published ACLY and dual ACLY/ACSS2
  inhibitors still show efficacy in mouse MASH models.
