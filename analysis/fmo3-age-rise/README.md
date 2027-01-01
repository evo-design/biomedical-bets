# fmo3-age-rise

**Hypothesis.** RNA for FMO3, the enzyme that oxidizes trimethylamine to TMAO, may rise with age in most adult human
tissues outside the brain, while adult liver shows no clear rise. The rise is shared with FMO2, FMO3 protein rises with
age in adult lung, broad changes in cell makeup do not explain most of it, and TGF-beta and IL-13 lower FMO3 in human
cells, so neither is likely to drive it.

This folder reproduces every number and figure on the bet page from public data.

## Inputs

| Input | Version / accession | Used for |
|---|---|---|
| GTEx v8 gene TPM | GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz (adult-gtex public bucket) | age slopes, genome-wide ranking, FMO family, makeup scores |
| GTEx v8 annotations | GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt and SubjectPhenotypesDS.txt (public; age in 10-year brackets) | tissue, RIN, ischemic time, center, sex, Hardy class, age |
| HGNC complete set | hgnc_complete_set (release of December 22, 2026) | protein-coding gene list |
| Laser-captured islets (Seiron et al. 2021, PLoS One) | supplementary file pone.0247888.s001.xlsx (normalized expression with donor age) | islet FMO3 against age |
| Islet single-cell data of 48 donors (Bandesh et al. 2026) | CZ CELLxGENE collection 58e85c2f-d52e-4c19-8393-b854b84d516e, file 464a2c70-ebab-48c2-818d-be44c0a9c29e.h5ad | stellate and whole-islet FMO3 against age |
| Human Breast Cell Atlas (Kumar et al. 2023) | CZ CELLxGENE dataset 842c6f5d-4a94-4eef-8510-8c792d1124bc (collection 4195ab4c-20bd-4cd3-8b3d-65601277e731; file 296226b4-4916-44a3-97cc-60bdfb95f2e1.h5ad; 714,331 cells, schema 3.1.0 copy) | breast cell states, menopause, per-cell FMO3 |
| CPTAC pan-cancer proteome (Proteomic Data Commons) | Proteome_BCM_GENCODE_v34_harmonized_v1.zip (file 06d29d79-6b87-41ab-9e7c-6e3da1ba9ca9) and Clinical_meta_data_v1.zip (24898fea-3bad-4d5c-8161-4183cc47cd2e) | FMO3 protein against age in tumor-adjacent lung (LUAD, LSCC) |
| Ding et al. 2025, Cell | supplementary Tables S1 (samples, ages) and S2 (age-associated proteins), mmc1.xlsx and mmc2.xlsx | adrenal FMO3 association and the adult bound |
| TGF-beta in lung fibroblasts (GEO) | GSE273882 (kallisto, RAW.tar), GSE130983, GSE136534, GSE97829, GSE178518, GSE129164 (series matrix) | FMO3, FMO2, ACTA2, SERPINE1 with TGF-beta |
| GENCODE v44 annotation | gencode.v44.annotation.gtf.gz | transcript-to-gene map for GSE273882 |
| IL-13 in airway epithelium (GEO) | GSE240741 (kallisto h5 per sample, RefSeq), GSE185200 (STAR counts) | FMO3 with IL-13 in culture |
| Nasal brushings (GEO) | GSE152004 (GALA II, 695 raw counts), GSE267331 (SINUS-52 series matrix) | FMO3 against an IL-13 response score; dupilumab against placebo |
| Living-donor muscle (GEO) | GSE167186 counts and GPL20301 series matrix | FMO3 and EDA2R against age outside GTEx |
| GTEx v8 junctions (recount3 via Snaptron, compilation gtexv2) | samples?all=1 and the two exact FMO3 junctions at exon 6 | exon 6 skipping in lung and liver |

`fetch_data.sh` downloads everything (about 22 GB) into `data/fmo3-age-rise/dl/`; files already present are skipped,
and `CHECK_ONLY=1` only checks that every URL answers. The PLoS supplementary file may refuse scripted downloads; if so,
save it by hand from the article page to the path given in the script. The EBI FTP server that hosts the GENCODE file
is sometimes unreachable; any GENCODE v44 mirror gives the same file. The Proteomic Data Commons hands out short-lived
signed URLs, which the script requests for each file.

## Run order

    bash analysis/fmo3-age-rise/run_all.sh all       # fetch, compute (one SLURM job), numbers, figures
    bash analysis/fmo3-age-rise/run_all.sh figures   # numbers.json and figures from results/

Set `BB_PYTHON` to a Python 3 with pandas, numpy, scipy, statsmodels, h5py, pyarrow, openpyxl, and matplotlib.
Outside SLURM, `all` submits `compute.sbatch` (4 cores, 72 GB, about an hour) with `sbatch --wait`; inside a SLURM job it
runs the same file directly. It runs three streams side by side:

- `01_gtex.py`: per-tissue FMO3 models, the genome-wide ranking, FMO1/2/4/5 slopes, makeup-adjusted slopes, and breast
  by sex.
- `04_breast_extract.py` then `05_breast.py`: reads the breast atlas h5ad with h5py (FMO1-5 counts, total counts per
  cell, and cell metadata) into `data/fmo3-age-rise/work/hbca_cells.parquet`, then the state, donor, and menopause
  analyses.
- `02_islets.py`, `03_protein.py`, `07_tgfb.py`, `08_il13.py`, `09_muscle.py`, `10_exon6.py` in turn.

`11_numbers.py` writes `numbers.json`; `12_fig1.py` to `15_fig4.py` write the four figures and copy them to
`site/assets/figures/fmo3-age-rise/`. Figure scripts read only `results/` and `numbers.json`.

## Definitions

- Tissue model: for each GTEx tissue with at least 100 donors having RIN and ischemic time (cultured cells excluded),
  log2(1 + TPM) is regressed on age (bracket midpoint, in decades) with sex, Hardy death class (missing as its own
  level), collection center, RIN, and ischemic time (hours). Intervals, the robust count, and the single-tissue P values
  quoted on the page use HC3 standard errors; q values are Benjamini-Hochberg across all 46 tissues. Brain tissues are
  the 13 whose GTEx name begins with "Brain" (including spinal cord); counts inside and outside the brain use the
  46-tissue q values. In small intestine (terminal ileum), one sample is alone in its Hardy class, so its HC3 standard
  error is infinite (P 1); its ordinary P is 0.67. Figure 1A marks q < 0.05 from ordinary standard errors.
- Genome-wide ranking: every protein-coding gene gets an ordinary age t statistic in every tissue from the same model
  (covariates projected out). Genes with median TPM above 0.3 in at least 20 tissues are ranked by mean t over the
  tissues where their median exceeds 0.3 (and, as a check, over all tissues).
- FMO family: FMO1, FMO2, FMO4, and FMO5 get the same per-tissue model (ordinary errors, Benjamini-Hochberg q across
  tissues); their slopes are compared with the FMO3 slopes across the 46 tissues by Spearman correlation.
- Makeup adjustment: seven marker panels of five genes each (fibroblast DCN, LUM, COL1A2, PDGFRA, FBLN1; adipocyte
  ADIPOQ, PLIN1, LEP, PLIN4, CIDEC; endothelial PECAM1, VWF, CDH5, CLDN5, EMCN; smooth muscle MYH11, ACTA2, DES, CNN1,
  TAGLN; immune PTPRC, CD68, CD163, CD3E, LYZ; mesothelial MSLN, UPK3B, CALB2, WT1; epithelial EPCAM, KRT8, KRT18,
  CDH1, CLDN4). In each tissue a panel's score is the mean z score of its markers with a median of at least 0.5 TPM,
  used when at least two qualify. The scores are added to the tissue model; the page reports, across the 26 tissues
  with q < 0.05, the median ratio of adjusted to unadjusted slope and the number of adjusted slopes still positive with
  P < 0.05.
- Breast by sex: the tissue model fitted in men and in women separately (HC3 errors; sex drops out of the model).
- CPTAC lung: tumor-adjacent ("Normal") specimens of the LUAD and LSCC cohorts, one per case, with age; Spearman
  correlation of FMO3 (log2 ratio to the common reference) with age in each cohort, pooled by Fisher z with weights
  n - 3 - k (k covariate columns; 0 for the raw version). The adjusted version removes sex, smoking history, and case-ID
  prefix (C3L, C3N, or other, a proxy for enrolling site) from the ranks of both variables by least squares. Every
  protein measured in at least 80% of specimens of both cohorts gets the same pooled raw correlation, and FMO3 is ranked
  among them (rank 1 = most positive).
- Ding adrenal association and the adult bound: the adrenal FMO3 row of Table S2 (Spearman rho and P over all adrenal
  samples) and the donor ages of those samples from Table S1. With n donors, age ranks x (ties averaged), and untied
  protein ranks y, the published rho fixes the centered cross-product C = rho * sqrt(Sxx * n(n^2 - 1)/12). Splitting
  the donors at an age cutoff into k excluded (younger) and m kept donors, C is the sum of the excluded donors' terms,
  the kept donors' own centered cross-product (their within-group Spearman numerator), and a shift term m * k^2 / 4
  that arises because kept donors' full-sample ranks are offset by k. The kept donors' correlation is smallest when the
  excluded donors hold the lowest protein ranks in age order, which maximizes their own terms; solving for the kept
  cross-product and dividing by its maximum gives the lowest Spearman rho among kept donors compatible with the
  published value. It is computed for cutoffs 18, 20, 25, 30, and 35 years.
- Breast atlas: authors' cell-state labels; fibroblasts are Fibro-major, Fibro-matrix, Fibro-prematrix, and
  Fibro-SFRP4. State shares of cells and of FMO1/2/3 counts are pooled over all cells. Per donor: pre-matrix share of
  fibroblasts, fibroblast share of all cells, and pooled FMO3 counts per million (summed FMO3 counts over summed counts
  of all genes, times 10^6) in pre-matrix cells (donors with at least 20) and in all cells. Groups are the atlas's age
  groups ("young" and "old") and menopausal status (unknown left out); two-sided Mann-Whitney tests. The pre-matrix
  shift is also fitted with each donor's most common dissociation time as a categorical covariate (least squares, HC3
  errors). Paired: pre-matrix against major fibroblasts within donors with at least 20 cells of each (sign test).
- TGF-beta: GSE273882 kallisto transcripts are mapped to genes with GENCODE v44 and summed (TPM); each of six lines
  (three control donors, three fibrosis donors) gives the ratio of mean treated to mean untreated TPM. Two further pairs
  labeled by culture medium rather than donor are reported separately and not counted. The other five datasets give
  one comparison per donor or line (counts per million, RPKM, or log2 array signal as deposited). A comparison counts
  as a fall when the treated value is below the control (23 of the 26 falls exceed 20%).
- IL-13 cultures: GSE240741 (sample accessions GSM7708549-GSM7708572 assigned to donors 1-8 and the DMSO, 2-day, and
  3-week arms in that order, as listed in the GEO series matrix), TPM recomputed from estimated counts and effective
  lengths, summed over the four FMO3 RefSeq transcripts (and, as a check, the two that encode the reference protein)
  and the three FMO2 transcripts; log2(1 + TPM); paired t test of the 3-week change. GSE185200: median-of-ratios size factors over genes counted in
  every sample, log2(1 + normalized count), paired change.
- Nasal brushings: GALA II raw counts normalized as for GSE185200; the IL-13 response score is the mean z score of
  POSTN, CLCA1, and SERPINB2 (Woodruff et al. 2007); Spearman correlation with FMO3. SINUS-52: FMO3 is the mean of
  probe sets 206496_at and 40665_at (deposited normalized values); for participants with both samples, the drug-placebo
  difference in change (Welch test) and the baseline-adjusted difference (post ~ arm + pre, HC3 errors).
- Muscle: GSE167186 bulk counts matched to the GPL20301 series matrix by exact sample title; donors classed as
  sarcopenic are left out, which keeps 52 donors (19 young healthy, aged 18-27; 29 old healthy, aged 64-87; and 4 that
  the deposit labels unclassified, aged 71-78); log2(1 + CPM) against age, Spearman correlation, and the least-squares
  slope per decade.
- Exon 6: the exon 5 to exon 7 junction (exon 6 skipped; chr1:171108222-171114006, hg38) and the exon 5 to exon 6
  junction (chr1:171108222-171110797). Exon 6 is 200 nt, so skipping shifts the reading frame. Skip fraction = skipped /
  (skipped + included) reads, in samples of the GTEx RNA-seq freeze (one run per sample, the one with the most input
  reads) with at least 5 local reads; lung and liver compared within donors who have both (sign test). Lung skipping
  against age uses samples with at least 10 local reads and the tissue-model covariates.
- Captured islets: Spearman correlation of the authors' normalized FMO3 with donor age, for all donors, donors aged 18
  or more, and donors aged 21 or more. Islet single-cell data: per donor, pooled counts per million in cells labeled
  "pancreatic stellate cell" and in all cells; Spearman correlation with donor age, pooled over the 17 donors without
  diabetes, 14 with prediabetes, and 17 with type 2 diabetes.

## Controls and limitations

The top genes of the ranking, EDA2R and CDKN2A, are known markers of aging, and EDA2R also rises in the living-donor
muscle data where FMO3 does not, so the muscle null is not a failure of the age signal. In the TGF-beta data, ACTA2 and
SERPINE1 rise in every comparison, and in the IL-13 data the club-cell marker SCGB1A1 falls and the goblet-cell
regulator SPDEF rises. GTEx ages are 10-year brackets, all donors are deceased, tissues share donors, and bulk RNA
mixes cell types; FMO3 was singled out for its age pattern, so its rank is descriptive. CPTAC lung is tumor-adjacent
tissue of middle-aged and older patients. The adrenal bound uses only the published statistic and donor ages. RNA and
protein levels do not measure enzyme activity or TMAO.
