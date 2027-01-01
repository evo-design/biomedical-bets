# myh10-myh9: low *MYH10* may mark cancer cells that depend on its paralog *MYH9*

**Bet.** *MYH9* and *MYH10* encode the heavy chains of non-muscle myosin IIA and IIB. Cancer cells with low *MYH10*
RNA or protein depend more on *MYH9* in CRISPR knockout screens, and the residual *MYH10* level, more than loss of the
chromosome arm 17p that carries *MYH10*, marks these cells. In DepMap 24Q4, *MYH9* is the top dependency of 17,205
genes for association with *MYH10* RNA and of 17,100 genes for MYH10 protein; the association holds in 325 patients
held out from the analysis that proposed it, where 17p arm dosage and *MYH10* copy number carry almost none of it. It
replicates in 162 Sanger organoid CRISPR screens (none of them a DepMap line; one-sided primary test) and in
other studies' knockout screens in BioGRID ORCS. RNAi knockdown (DEMETER2) does not show it with MYH10 protein,
so the claim is about knockout.

Page: `content/bets/myh10-myh9.json`. Figures: `figures/fig1` (DepMap: specificity and 17p) and `figures/fig2`
(organoids, ORCS, protein controls and RNAi), copied to `site/assets/figures/myh10-myh9/`.

## Inputs

All inputs are public and open access. `fetch_data.sh` downloads every file (keeping existing ones); `CHECK_ONLY=1`
only checks that the URLs answer. Locations follow `shared/paths.py`: `PUBLIC` defaults to `data/public/`, and `DL`
means `DATA/myh10-myh9/dl/`.

| Input | Version | Source | Used for |
|---|---|---|---|
| CRISPRGeneEffect, OmicsExpressionProteinCodingGenesTPMLogp1, OmicsCNGene (relative copy number), Model, OmicsSignatures | DepMap Public 24Q4 | figshare 27993248 (`PUBLIC/data/depmap_24q4/`) | all DepMap analyses |
| CRISPRInferredModelGrowthRate, CRISPRScreenMap, Gene, AchillesCommonEssentialControls, AchillesNonessentialControls | DepMap Public 24Q4 | figshare 27993248 (`DL/depmap_24q4/`) | growth covariate, screen libraries, 17p genes, screen-strength covariate, ORCS quality control |
| ProCan-DepMapSanger averaged protein matrix (8,498 proteins) | Gonçalves et al. 2022 | figshare 19345397 (`DL/procan/`) | MYH10 protein |
| D2_combined_gene_dep_scores | DEMETER2 v6 | figshare 6025238 (`DL/demeter2/`) | RNAi check |
| Organoids_fitness_scores (fold changes), model_list, rnaseq_latest | Cell Model Passports, release 2026-07-23, list 2026-10-13, RNA-seq "latest" (md5 in `fetch_data.sh`) | cog.sanger.ac.uk/cmp/download (`DL/cmp/`) | held-out organoid test |
| Human screens | BioGRID ORCS 2.0.19 | downloads.thebiogrid.org (`PUBLIC/data/biogrid_orcs/screens/`) | other studies' knockout screens |

## Run order

```
bash analysis/myh10-myh9/run_all.sh all       # fetch (cached), one SLURM job (steps 01-03), numbers, figures
bash analysis/myh10-myh9/run_all.sh figures   # numbers.json and figures from existing results/
```

Set `BB_PYTHON` to choose the interpreter (default `python3`; the analysis used Python 3.12 with pandas 3, numpy,
scipy, matplotlib and pyarrow). The partition in the `.sbatch` file belongs to our cluster.

| Step | Script | Where | Resources | Output |
|---|---|---|---|---|
| 0 | `fetch_data.sh` | login | network, about 6 GB | `PUBLIC/...`, `DL/...` |
| 1 | `01_extract.py` | SLURM (`01_compute.sbatch`) | 2 CPUs, 32 GB, about 5 min | `DATA/myh10-myh9/extract/` (parquet matrices, `models.tsv`, `demeter2.parquet`, `cmp_rna_sel.tsv`, `meta.json`), and `results/extract_meta.json` (the same counts, read by step 04) |
| 2 | `02_depmap.py` | same job | under a minute | `results/depmap_lines.tsv`, `genomewide_rna.tsv`, `genomewide_protein.tsv`, `perm_max_r.tsv`, `protein_fits.tsv`, `numbers_02.json` |
| 3 | `03_external.py` | same job | about 3 min | `results/orcs_myh9_lines.tsv`, `organoids.tsv`, `organoid_genomewide.tsv`, `numbers_03.json` |
| 4 | `04_numbers.py` | login | seconds | `numbers.json` |
| 5 | `05_fig1.py`, `06_fig2.py` | login | seconds | `figures/fig1`, `figures/fig2`, site copies |

`common.py` holds the shared helpers (paths, least squares with HC3 errors, partial correlations, the protein model).

## Definitions

- DepMap RNA sample: models with CRISPR, RNA, copy-number and signature data, outside the Normal, Fibroblast and B
  lymphoblast lineages, one per patient (lowest ModelID): 1,060 lines.
- RNA design: partial correlation of *MYH10* log2(TPM+1) with the *MYH9* Chronos effect given indicators for every
  lineage, the line's median gene effect (screen strength), *MKI67* RNA (proliferation) and *MYH9* relative copy
  number. Held-out patients: SHA-256 digest of the patient ID, read as a fraction of 2^256, at least 0.7 (325
  patients; a deterministic split that depends only on the patient ID). Genome-wide scan: same covariates without
  *MYH9* copy number, genes with effects in at least 98% of lines (missing values set to the gene mean).
- 17p dosage: median relative copy number of the protein-coding 17p genes in the DepMap gene table (307 genes with
  copy-number data). Retained: at least 0.8. OmicsCNGene in 24Q4 is the copy ratio relative to ploidy (checked in
  step 01).
- Protein design: lines whose 17p is retained and with ProCan MYH10 protein (P35580). HC3 least squares of
  z(-*MYH9* effect) on z(MYH10 protein) with z-scored *MYH9* copy number, 17p dosage and *MKI67* RNA and lineage
  indicators, one line per patient, leaving out lines from lineages with fewer than 3 lines: 356 lines.
- Organoid test (primary test): one-sided Spearman correlation of
  *MYH10* RNA (log2 of mean Sanger TPM + 1) with the *MYH9* gene-level fold change. The Cell Model Passports
  `rsem_tpm` column already holds log2(TPM + 1) (step 01 checks that the TPM it implies sums to about 10^6 per
  profile), so it is converted back to TPM before profiles are averaged and the log is taken once.
- ORCS: negative-selection knockout proliferation screens without treatment, at least 15,000 genes, excluding
  DepMap Avana (Meyers 2017) and Project Score (Behan 2019); kept if scores separate DepMap common-essential from
  nonessential genes with AUROC at least 0.8; essentiality percentile per screen, median per line; lines mapped to
  DepMap by normalized name and kept if they have DepMap RNA. The DepMap group's earlier GeCKO screens (Aguirre 2016,
  31 of the 90 screens) are kept; the correlations are also given without them.

## Controls and checks

- Positive controls: *SMARCA4* RNA places *SMARCA2* first in the same DepMap scan; in organoids, *DDX3Y* RNA predicts
  *DDX3X* fold change. The *SMARCA4*-*SMARCA2* control is not informative in organoids (no organoid lacks *SMARCA4*
  RNA).
- Negative control: 1,000 within-lineage shuffles of *MYH10* RNA (seed 0); the largest correlation over all genes in
  each shuffle never reaches *MYH9*'s.
- Alternatives tested: 17p arm dosage and *MYH10* copy number as predictors and as covariates; screen strength (median
  gene effect; mean effect of common-essential genes; organoid common-essential fold change); cell state (*VIM*,
  *CDH1*, *EPCAM*, *MYH14*); primary-disease indicators; leave one lineage out; growth rate in place of *MKI67*;
  without KY-library screens; without the lowest protein tenth; one organoid per patient; tissue adjustment.
- What fails or is weak: DEMETER2 RNAi shows no association with MYH10 protein, even in lines where CRISPR does, and
  only a weak one with *MYH10* RNA that disappears in patients without CRISPR screens; the protein slope in 17p-lost
  lines is weaker and its interval reaches zero; without the DepMap group's GeCKO screens, the solid-tumor ORCS lines
  show little association; the organoid correlation is weaker than in cell lines (organoids
  express little *MYH10*) and is not significant in large-intestine organoids alone; most ORCS lines are also DepMap
  lines; all evidence is from cultured models.
