# Genes including *LMO3*, *PLAG1*, and *ACADL* may keep rising with human ovarian age after menopause

The ovary loses its follicles by about age 50. This analysis asks whether genes that rise with age in the ovary before
then keep rising afterward. It models each gene's expression against age in GTEx v8 ovary separately in donors aged
20 to 49 and 50 to 79, picks the steepest risers in the younger group only, and tests how many of them also rise in
the older group.

## Inputs (downloaded by `fetch_data.sh` into `$BB_DATA/postmenopausal-ovary-genes/gtex/`)

| File | Source | Used for |
|---|---|---|
| `GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz` | GTEx v8 (open access) | gene TPM, 56,200 genes; 180 ovary samples |
| `GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt` | GTEx v8 | tissue, RIN, ischemic time, center, expression batch |
| `GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt` | GTEx v8 | decade of age, Hardy scale |

SHA-256 of the annotation files and of the extracted ovary table are written to `results/models.json`.

## Run order

`bash analysis/postmenopausal-ovary-genes/run_all.sh all` from the repository root (or `figures` to redraw).

1. `fetch_data.sh` (cached).
2. `01_extract.py` (SLURM, `01_extract.sbatch`): ovary columns of the TPM table to `$BB_DATA/postmenopausal-ovary-genes/ovary_tpm.tsv.gz`.
3. `02_models.py`: 178 donors with complete covariates (72 aged 20-49, 106 aged 50-79). Per-gene least-squares
   regression of log2(TPM + 1) on the decade midpoint, in all donors and in each age group, under three models:
   technical covariates (RIN, ischemic time, Hardy scale, center); no covariates; and technical covariates plus
   ten cell-compartment marker scores (mean z-scores of marker genes listed in `common.py`; expression batches with at
   least 5 samples would also enter, but no batch reaches 5 within an age group, so only the all-donor fit has one).
   Genes with a median TPM of at least 0.05 are modeled; the selection test uses the 17,566 genes with a median TPM of
   at least 1. Primary test: the 15, 50, and 200 genes with the largest age t in donors
   20-49, and the share of them with a positive age t in donors 50-79, against the share among all 17,566 genes
   (P from 10,000 permutations of the age brackets among the selection donors, refitting every gene, so that the
   correlation between genes is kept; the one-sided binomial P, which treats genes as independent, is also stored).
   Also the reverse direction, the genome-wide Spearman correlation of the two age t
   vectors, and follicle marker scores (oocyte, granulosa, theca) against age. The named genes of the page and of
   Fig. 1B, C, and E are chosen by rule from donors 20-49 only: the genes in the top 15 by age t under all three
   models (LMO3, PLAG1, ACADL, and LINC00954; `named_genes` in `numbers.json`). Their slopes after 50 are therefore
   a test, not part of the choice.
4. `03_numbers.py` writes `numbers.json`; `04_fig1.py` writes `figures/fig1` and copies the PNG to
   `site/assets/figures/postmenopausal-ovary-genes/`.

## Outputs (`results/`)

- `gene_age_t.tsv.gz`: age t of every modeled gene in each model and age group, with median TPM.
- `models.json`: donor counts, selection tests, named genes, follicle score correlations, input hashes.
- `bracket_means.tsv`: per-decade means of the named genes and follicle scores.

## Controls and checks

- Genes are selected in donors 20-49 and tested in donors 50-79, so the test does not reuse the data that chose them.
- Three model specifications; the compartment model includes follicle-cell marker scores, so remaining follicles
  are unlikely to drive the post-50 slopes.
- The reverse test and the genome-wide correlation are reported; both are weak except in the compartment model.
- With technical covariates the forward set-level test is not significant by permutation (12 of 15, P = 0.14); it is
  significant only in the compartment model (14 of 15, P = 0.015), where the reverse direction also holds. Each named
  gene's own age t after 50 is a valid test (selected before 50): one-sided P 0.0006 to 0.003 with technical
  covariates.

## What this does not show

- Which cells carry the rise (bulk RNA), or whether it is per-cell change or a shift in composition.
- Anything beyond GTEx: one post-mortem cohort, ages in decades, 4 donors in their 70s, no hormone-therapy data.
