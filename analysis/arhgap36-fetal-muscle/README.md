# *ARHGAP36*: a fetal muscle gene that returns in aging human muscle but not in aging mouse muscle (arhgap36-fetal-muscle)

*ARHGAP36* is known to rise with age in human skeletal muscle. This analysis asks where the gene is used in
development and whether aging mouse muscle shares the rise. In a human fetal cell atlas (GEO GSE156793), fetal skeletal
muscle cells have more *ARHGAP36* than any of 172 cell types (371.7 CPM; next 147.9), as they do for the fetal myosins
*MYH3* and *MYH8*. In GTEx v8 skeletal muscle (803 donors) the gene rises 3.10-fold between ages 25 and 75 (1.90-fold
after five composition scores), about as steeply as *MYH8* (3.39-fold), and two biopsy cohorts (GSE167186, GSE164471)
show the rise. In Tabula Muris Senis bulk RNA-seq (GSE132040), mouse limb muscle has a median of 0 CPM from 1 to
27 months (no age group above a median of 0.21 CPM) with no trend, while *Myh3* and *Musk* rise with age in the same samples and brain
carries the gene at 8.0 CPM. The web page text is `content/bets/arhgap36-fetal-muscle.json`.

## Inputs

All inputs are public and open access. `fetch_data.sh` downloads them into `DATA/arhgap36-fetal-muscle/dl/` (`DATA`
defaults to `data/`, see `shared/paths.py`); existing files are kept, and `LOCAL_CACHE` may point to directories that
already hold copies. Run it from the repository root (`CHECK_ONLY=1` only checks that each URL answers).

| Input | Version used | Location under `dl/` |
|---|---|---|
| GTEx gene TPM matrix (`GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz`, 1.6 GB) | GTEx v8 | `gtex/` |
| GTEx public sample attributes and subject phenotypes (age in 10-year bins, sex, Hardy scale) | GTEx v8 | `gtex/` |
| Bulk vastus lateralis RNA-seq counts of young, old, and sarcopenic adults, two series matrices | GEO GSE167186 | `gse167186/` |
| GESTALT vastus lateralis RNA-seq counts (53 healthy adults aged 22 to 83) and series matrix | GEO GSE164471 | `gse164471/` |
| Tabula Muris Senis bulk RNA-seq count matrix and metadata (17 organs, 1 to 27 months) | GEO GSE132040 | `gse132040/` |
| Human fetal cell atlas gene table (S2) and mean expression per cell type (S6) | GEO GSE156793 | `gse156793/` |

## Run order

`bash analysis/arhgap36-fetal-muscle/run_all.sh all` runs everything; steps 01 to 05 run in one SLURM job
(`run_compute.sbatch`, submitted with `sbatch --wait`; set `LOCAL_RUN=1` to run them in the current shell instead).
`bash analysis/arhgap36-fetal-muscle/run_all.sh figures` rebuilds `numbers.json` and both figures from `results/`.
`python3 tools/check_repro.py arhgap36-fetal-muscle` deletes the outputs, re-runs the pipeline, and checks that
`numbers.json` and both figures come out identical. Set `BB_PYTHON` to choose the interpreter (Python 3.12, pandas 3.0,
numpy 2.3, scipy 1.16, statsmodels 0.14, matplotlib 3.10). The partition named in `run_compute.sbatch` belongs to our
cluster.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads the inputs above | network, about 1.7 GB |
| `01_gtex_extract.py` | TPM of *ARHGAP36*, the marker genes, and the fetal comparators in the 803 GTEx muscle samples | SLURM, 1 core, 2 GB, about 1 minute |
| `02_gtex_models.py` | age models with and without composition scores, by sex, Hardy scale, fiber type; comparator genes; decade medians | SLURM (same job), seconds |
| `03_cohorts.py` | GSE167186 groups, age and performance correlations; GESTALT age correlation and fold change | SLURM (same job), seconds |
| `04_mouse.py` | Tabula Muris Senis: *Arhgap36* by organ and by age in limb muscle, with *Myh3*, *Myh8*, *Chrng*, *Musk* | SLURM (same job), 1 GB, under 1 minute |
| `05_fetal.py` | fetal atlas ranks of fetal skeletal muscle cells for *ARHGAP36*, *MYH3*, *MYH8*, *CHRNG*, *MYOG* | SLURM (same job), under 1 minute |
| `06_numbers.py` | collects the values quoted on the page into `numbers.json` | interactive |
| `07_fig1.py`, `08_fig2.py` | Figures 1 and 2 (copied to `site/assets/figures/arhgap36-fetal-muscle/`) | interactive |

## Method in brief

- GTEx: ordinary least squares on log2(TPM + 1) with the midpoint of each 10-year age bin, sex, ventilator death
  (Hardy 0), RNA integrity number, and ischemic time; HC3 errors. The 12 donors with no Hardy-scale value are coded
  as non-ventilator deaths; a sensitivity fit without them is the `base_known_hardy` row of `gtex_models.tsv`.
  Fold change between ages 75 and 25 =
  2^(50 × age coefficient). Composition scores are means of z-scored log2(TPM + 1) of marker genes: denervation
  (*CHRNG*, *CHRNA1*, *RUNX1*, *MUSK*, *SCN5A*, *NCAM1*), fibro-adipogenic (*PDGFRA*, *CD34*, *MFAP5*), endothelial
  (*PECAM1*, *CDH5*, *VWF*), immune (*PTPRC*, *CD68*), and myofiber (*ACTA1*, *CKM*).
- Biopsy cohorts: CPM from raw counts over all genes; Mann-Whitney tests between groups, Spearman correlations with
  age and performance, and a partial Spearman correlation adjusted for age within older adults. All 76 GSE167186
  bulk samples come from one sequencing platform (GPL20301; the GPL24676 matrix lists only single-nucleus samples).
  Four of them carry the GEO group label UNCLASSIFIED (ages 71 to 78): they are left out of the group comparisons
  and the tests within older adults and enter only the whole-cohort correlations (n = 76 for age, 73 for
  performance).
- Mouse: CPM over all gene counts (HTSeq summary rows excluded); Spearman correlation with age in months. Organs
  are ranked by median CPM; limb muscle shares the lowest median (0 CPM) with other organs, so its order among them
  in Fig. 1D is arbitrary.
- Fetal atlas: mean CPM per cell type from table S6; rank of "Muscle-Skeletal muscle cells" among 172 cell types.

## Outputs

- `results/`: `gtex_muscle.tsv` (extracted TPM), `gtex_models.tsv`, `gtex_counts.tsv`, `gtex_decades.tsv`, `gtex_score_rho.tsv`,
  `gtex_arhgap36_by_sample.tsv`, `gse167186_summary.tsv`, `gse167186_samples.tsv`, `gestalt_summary.tsv`,
  `gestalt_samples.tsv`, `tms_organs.tsv`, `tms_limb_muscle_samples.tsv`, `tms_limb_muscle_trend.tsv`,
  `fetal_celltypes.tsv`, `fetal_ranks.tsv`.
- `numbers.json`: every number shown on the page; `cited_numbers.tsv` lists literature numbers and parameters.
- `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}`.

## Controls and caveats

- Comparators: the fetal myosins *MYH3* and *MYH8*, which return in regenerating adult muscle, also rank first in fetal
  skeletal muscle cells and rise with age in GTEx (*MYH8* 3.39-fold), so the analysis recovers known fetal muscle genes
  that return in adult muscle. *MYH8* also rises with age in GESTALT.
- Mouse detection: brain carries *Arhgap36* in all 56 samples (median 8.0 CPM), and *Myh3* and *Musk* rise with age in
  the same limb muscle samples, so the absence in muscle is not a failure to detect the gene or age-related remodeling.
- Caveats: marker scores cannot show which cells carry the extra RNA; *ARHGAP36* tracks the denervation score
  (Spearman 0.56) and is induced in some myopathies; the rise is smaller in the healthiest cohort (GESTALT); within
  older adults the gene does not track physical performance; the PKA consequence is untested; the fetal and mouse
  results each rest on one dataset.
