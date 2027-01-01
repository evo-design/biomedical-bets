# sasp-myeloid-aging

Bet: across human organs, part of the age-related rise in bulk expression of the SenMayo senescence gene set, which
includes many senescence-associated secretory phenotype (SASP) factors, may track myeloid content (macrophages and
monocytes), whereas the rises of *CDKN2A* and *CDKN1A* do not.

## Inputs

| Input | Version / date | Source | Used for |
|---|---|---|---|
| GTEx gene TPM (sample level), sample attributes, subject phenotypes | v8 (RNASeQC v1.1.9) | storage.googleapis.com/adult-gtex/ | age effects per tissue with and without myeloid adjustment |
| Tabula Sapiens, all cells (h5ad) | CELLxGENE dataset 53d208b0, version aad23e04 (September 5, 2023; 483,152 cells) | datasets.cellxgene.cziscience.com | share of SenMayo, *CDKN2A*, *CDKN1A*, and *GLB1* transcripts by cell compartment; myeloid share of each SenMayo gene |
| SenMayo gene set | Saul et al. 2022, Nature Communications, Supplementary Data 1 (MSigDB SAUL_SEN_MAYO, M45803) | listed in `common.py` | the senescence score |

`fetch_data.sh` downloads every data file to `data/sasp-myeloid-aging/dl/` (cached; `CHECK_ONLY=1` only checks that
each source answers). The extracted GTEx gene table goes to `data/sasp-myeloid-aging/work/`.

## Run order

`bash analysis/sasp-myeloid-aging/run_all.sh all` from the repository root. Steps 01-03 run in one SLURM job through
`run_step.sbatch` (`sbatch --wait`; a few minutes on a compute node, under 10 GB; `BB_LOCAL=1` runs them in the shell
instead). `run_all.sh figures` rebuilds `numbers.json` and the figure from existing `results/`.

1. `01_gtex_extract.py`: the 154 SenMayo, score, comparison, and control genes from the GTEx TPM file (first row per
   symbol; *CCL3L1* is read from the row named *CCL3L3*, after checking that it is the same Ensembl gene,
   ENSG00000276085).
2. `02_tabula_sapiens.py`: per cell, raw counts normalized to counts per million; summed by compartment (myeloid,
   lymphoid, stromal or endothelial, parenchymal or epithelial, from the cell-type name); share per tissue (at least
   1,500 cells); medians over solid organs. Cells labeled only "leukocyte" (no lineage) are kept in tissue totals but
   assigned to neither immune compartment, and a solid organ in which more than half of the immune cells carry that
   label (the tongue, whose 2,109 immune cells are all "leukocyte") is left out of the medians and Fig. 1C; the
   myeloid medians over all 19 solid organs, tongue included, are kept as `ts_sens_allsolid_*`. The step also computes
   the myeloid share of each SenMayo gene's transcripts in each of the 18 summarized organs and takes the median over
   the organs in which the gene is detected (`results/ts_senmayo_gene_myeloid_share.tsv`). A gene counts as
   myeloid-expressed when that median is at least 50% (`MYELOID_SHARE_MIN`); this flags 21 of the 125 genes.
3. `03_gtex_attenuation.py`: per tissue (detailed site, at least 40 samples and 3 age brackets, cell lines excluded),
   standardized expression or score regressed on age (decades, bracket midpoint), sex, RNA integrity, and ischemic
   time; then with the z-scored myeloid score added, and with myeloid and lymphoid scores. Attenuation =
   100 x (1 - b_adjusted / b_base), medians over tissues with base t > 1.5. Metrics: the SenMayo score (125 genes),
   the same without the myeloid-expressed genes of step 02 (104 genes), the two halves of the set split by each
   gene's median within-tissue Spearman correlation with the myeloid score (62 and 63 genes;
   `results/senmayo_myeloid_corr.tsv`), *CDKN2A*, *CDKN1A*, *GLB1*, macrophage controls (*LYZ*, *MRC1*, *MS4A7*), and
   *ALB*. Expression log2(TPM + 0.1), with log2(TPM + 1) as a sensitivity analysis, and a second sensitivity that
   adds the Hardy scale of death (DTHHRDY) and the collection center (SMCENTER) as indicator covariates for the
   SenMayo score, *CDKN2A*, and *CDKN1A* (`results/gtex_attenuation_death_center.tsv`).
4. `04_numbers.py`: merges the step outputs into `numbers.json` and adds the comparisons on matched tissues (where
   both metrics rose, for example the SenMayo score and *CDKN2A* in 20 tissues), since each metric's median otherwise
   covers its own rising tissues.
5. `05_fig1.py`: `figures/fig1.{pdf,png}`, copied to `site/assets/figures/sasp-myeloid-aging/fig1.png`.

## Gene sets

All gene lists are in `common.py`.

- Senescence score: the SenMayo gene set as published (125 human symbols). MSigDB SAUL_SEN_MAYO maps 124 of them
  and leaves *CCL3L1* unmapped; *CCL3L1* is kept, and GTEx v8 (GENCODE v26) names the same Ensembl gene *CCL3L3*.
  *PIGF* and *PGF* are both kept as published. Every symbol is found in GTEx v8 and in Tabula Sapiens. The score
  leaves out any SenMayo gene that is in the myeloid or lymphoid score or is *CDKN2A* or *CDKN1A*, so that the score
  shares no genes with the covariates or comparison genes; no SenMayo gene meets that rule, so all 125 are used.
- Myeloid score (12 genes): *CD68*, *CD163*, *C1QA*, *C1QB*, *C1QC*, *TYROBP*, *AIF1*, *CSF1R*, *FCER1G*, *ITGAM*,
  *CD14*, *ADGRE1*.
- Lymphoid score (10 genes): nine lymphocyte genes and the pan-leukocyte marker *PTPRC*.
- Myeloid-expressed SenMayo genes: computed from Tabula Sapiens in step 02 (no list is fixed by hand).

## Outputs

`results/gtex_attenuation_per_tissue.tsv` (every tissue, metric, and pseudocount: coefficients, t values, and
attenuation), `results/gtex_attenuation_death_center.tsv`, `results/senmayo_myeloid_corr.tsv` (split of the set, with
the myeloid-expressed flag), `results/ts_shares_by_tissue.tsv`, `results/ts_senmayo_gene_myeloid_share.tsv`,
`numbers.json`, `figures/fig1.{pdf,png}`. Numbers quoted from papers and identifiers are in `cited_numbers.tsv`;
references in `refs.tsv`.

## Controls and caveats

- Positive controls: macrophage genes outside SenMayo lose 60-76% of their age effect; negative control *ALB* 2%.
- Construction: genes expressed by macrophages correlate with the myeloid score, so part of the attenuation is
  expected. Dropping the myeloid-expressed genes (31.4%) or taking the half of the set least tied to the score
  (21.6%) gives the conservative estimates; neither is free of myeloid signal (*MMP12*, just under the threshold,
  holds 49.8% of its Tabula Sapiens transcripts in myeloid cells).
- The attenuation of the SenMayo score varies widely between tissues (interquartile range 5.8% to 57.1%).
- The adjustment shows association. It cannot separate myeloid cells that make senescence-gene transcripts from
  myeloid cells recruited by senescent cells, and a myeloid score mixes abundance with activation.
- Bulk *CDKN2A* combines p16INK4a and p14ARF transcripts and has a lymphoid component.
- Tabula Sapiens shows where transcripts are, not how they change with age. Summed transcripts weight the most highly
  expressed SenMayo genes most, whereas the GTEx score weights each gene equally.
