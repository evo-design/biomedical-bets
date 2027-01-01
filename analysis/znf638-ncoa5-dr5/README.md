# znf638-ncoa5-dr5: ZNF638 and NCOA5 against DR5-caspase-8 apoptosis

The bet: ZNF638 and NCOA5, nuclear proteins that bind SAFB, may restrain apoptosis through death receptor 5
(*TNFRSF10B*) and caspase-8. In DepMap CRISPR screens their knockout effects track each other and *CFLAR* (c-FLIP) and
run opposite to *TNFRSF10B* and *CASP8*; among all genes only *TNFSF10* (TRAIL) shares the full pattern, and the core
HUSH subunits *TASOR* and *MPHOSPH8* lack it. *ZNF638* knockdown raises *TNFRSF10B* RNA in K562 Perturb-seq. The HAP1
genetic-interaction map shows the ZNF638-NCOA5 partnership but no death-receptor pattern.

## Inputs (all public; `fetch_data.sh` downloads them)

| Input | Version | Used for |
|---|---|---|
| DepMap Public 24Q4 `CRISPRGeneEffect.csv`, `Model.csv`, `OmicsExpressionProteinCodingGenesTPMLogp1.csv` (figshare 27993248) | 24Q4 | knockout effects of 1,178 lines; lineage; RNA |
| BioGRID ORCS screens 2695 and 2698-2918 and index | 2.0.19 | qGI scores for the 222 HAP1 query genes of Billmann et al. 2026, one screen record per query gene |
| Replogle et al. 2022 `K562_gwps_normalized_bulk_01.h5ad` (figshare 20029387, file 35773217) | 2022 | K562 genome-wide CRISPRi Perturb-seq pseudobulk, z-normalised |
| CCLE proteomics `protein_quant_current_normalized.csv.gz` (Nusinow et al. 2020) | 2020 | protein co-variation |

## Run order (from the repository root)

    bash analysis/znf638-ncoa5-dr5/run_all.sh all       # fetch (cached), step 01 via SLURM, numbers, figures
    bash analysis/znf638-ncoa5-dr5/run_all.sh figures   # numbers.json and figures only

1. `fetch_data.sh`: downloads (skips files already present).
2. `01_compute.py` (`01_compute.sbatch`; 4 CPUs, 24 GB requested, about 5 minutes): all statistics, written to `results/`.
3. `02_numbers.py`: `numbers.json` (every number shown on the page).
4. `03_fig1.py`, `04_fig2.py`: figures in `figures/` and copies in `site/assets/figures/znf638-ncoa5-dr5/`.

## Methods

- Co-dependency: Pearson correlation of two genes' knockout effects across lines (pairwise complete), ranked among all
  17,915 other genes. Lineage-adjusted values subtract each lineage's mean (least squares on lineage indicators).
  CNS lines: lineage "CNS/Brain" or "Peripheral Nervous System" (134).
- Pattern count: genes scored in at least 90% of lines (17,205), missing values set to the gene's mean, z-scored; for
  each gene, the rank of *TNFRSF10B* and *CASP8* among its most negative partners and of *CFLAR* among its most
  positive. Genes with both in their five most negative and *CFLAR* in their ten most positive are counted;
  *TNFRSF10B*, *CASP8*, *CFLAR* and *FADD* themselves are left out. The ranks here differ slightly from the
  pairwise-complete ranks over 17,915 genes in `depmap_named.tsv` (Fig. 1B-D): *ZNF638* and *NCOA5* keep ranks 1
  and 2 in both, while for *TNFSF10* caspase-8 is 4th here and 6th there, so TRAIL sits at the edge of the rule.
- HAP1: each library gene's profile is its qGI scores across the 222 query-gene screen records (symbols listed twice in a screen are
  left out; FAM208A renamed TASOR); Pearson correlation between profiles.
- Proteomics: samples mapped to lineages through the CCLE name (all 378 map; the step stops if any does not); lineage
  means removed by least squares; pairwise-complete Pearson correlation. The 378 samples come from 375 lines; both
  samples of the three lines profiled twice are kept. DepMap lines must all have a lineage as well
  (`lineage_residuals` raises otherwise).
- Perturb-seq: the *TNFRSF10B* z-score after *ZNF638* or *NCOA5* knockdown, ranked among its z-scores after all
  10,672 gene knockdowns (9,865 genes), leaving out the *TNFRSF10B* knockdown itself and the 585 non-targeting
  control profiles of the pseudobulk file. Fig. 1F plots the same 10,672 knockdowns.

## Outputs

- `results/depmap_profile_{ZNF638,NCOA5}.tsv`: correlation and ranks of every gene (all lines).
- `results/depmap_named.tsv`: named pairs in all and CNS lines.
- `results/pattern_ranks.tsv`: the pattern ranks of every gene (all and CNS lines).
- `results/hap1_profile_ZNF638.tsv`, `results/proteomics_pairs.tsv`, `results/perturbseq_TNFRSF10B.tsv`.
- `results/compute.json`, `numbers.json`, `figures/fig1.*`, `figures/fig2.*`.

## Limits

- The pattern count is exploratory: the cut-offs of five and ten partners describe the pair's ranks and were not
  tested independently.
- HAP1 shows no death-receptor pattern; *PPHLN1* (HUSH) partly shares the DepMap pattern.
- The K562 knockdown also raises stress and interferon genes; the *NCOA5* knockdown is weak.
