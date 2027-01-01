# il18bp-attack-locus

The hypothesis: stem-cell-derived islets carrying a payload knocked in at the endogenous *IL18BP* gene (for example
*IL18BP*-2A-payload, keeping the IL-18BP coding sequence intact) may make that payload mainly while the graft meets
interferon gamma, because interferon gamma and immune attack switch *IL18BP* on inside human beta cells and stem-cell
beta (SC-beta) cells. The gene's own product, IL-18BP, is a secreted IL-18 decoy. This is a proposal for an engineered
cell product; no such cells have been made. The page states the limits: resting adult beta cells leak more *IL18BP* than
*GBP1* (the host gene of the companion page `gbp1-islet-switch`), the output under attack is about a ninth of *GBP1*'s,
a viral RNA mimic barely triggers it, the gene is induced in other endocrine cells too, the IL-18 ligand is nearly absent
in the graft model, and induction in type 1 diabetes is not claimed (one evaluable donor).

Everything below is computed from public data by the scripts in this folder.

## Inputs (all downloaded by `fetch_data.sh` into `data/il18bp-attack-locus/`)
| Input | Version / accession | Used for |
|---|---|---|
| Sintov et al. 2022, SC-islet grafts in mice carrying human immune cells | GEO GSE200083 (10x filtered matrices, series matrix) | graft test, per-cell rule, cell classes, ligand and receptor |
| Sintov et al. 2022, SC-islets with allogeneic PBMCs | GEO GSE200084 | co-culture |
| Stancill et al. 2024, islets with IL-1beta and/or IFN-gamma (6 h, 18 h, NMMA) | GEO GSE251730 (RAW tar, series matrix for titles) | adult beta cells, interferon gamma test |
| Maestas et al. 2024, islets with single stimuli (48 h) | GEO GSE237448 (patients 1-5) | IFN-gamma, TNF, IL-1beta, ER stress; *IL18BP* vs *GBP1* |
| Veronese-Paniagua et al. 2025, islets with poly(I:C) or CVB3 | GEO GSE274264 | viral-mimic test |
| Webster et al. 2025, islets with cytokines (20 donors) | GEO GSE310965 (batch-corrected normalised counts) | bulk induction |
| Benaglio et al. 2022, islets with cytokines (4 donors) | GEO GSE205853 (raw counts) | bulk induction |
| HPAP islets (Fasolino et al. 2022) | CELLxGENE h5ad b984e7ba | resting adult beta cells; type 1 diabetes donors |
| T2D48 islet beta cells (Bandesh et al. 2026) | CELLxGENE h5ad faacd98e | resting adult beta cells |

## Run order
From the repository root: `bash analysis/il18bp-attack-locus/run_all.sh all` (or `figures` to redraw from `results/`).
Set `BB_PYTHON` to an interpreter with pandas, scipy, anndata, openpyxl and matplotlib.

1. `fetch_data.sh`: downloads (cached; about 6 GB; files already fetched for `gbp1-islet-switch` are linked).
2. `compute.sbatch` (one SLURM job, 2 CPUs, 48 GB requested; the last run took under 3 min with 5.1 GB peak memory):
   - `01_grafts.py`: per-sample cell classes, SC-beta pseudobulks, graft test, per-cell rule, ambient expectation,
     read shares, co-culture, ligand and receptor in immune cells, looser-filter sensitivity;
   - `02_adult_cytokines.py`: GSE251730 beta and alpha pseudobulks, paired test;
   - `03_single_stimuli.py`: GSE237448 beta pseudobulks per donor and stimulus, folds for *IL18BP*, *GBP1*, *STAT1*, *HSPA5*;
   - `04_viral.py`: GSE274264 pairs and test;
   - `05_bulk.py`: bulk islet contrasts for *IL18BP*, *IL18*, *GBP1*, *IL18R1*, *STAT1*;
   - `06_adult_rest.py`: HPAP author-labelled beta cells per donor and pooled; gated resting beta cells per donor (HPAP, T2D48).
3. `07_numbers.py` writes `numbers.json`; `08_fig1.py` and `09_fig2.py` draw the figures and copy them to
   `site/assets/figures/il18bp-attack-locus/`.

## Methods in brief
- Cell filter: >= 1,000 UMIs, >= 500 genes, mitochondrial share < 25%. Beta (SC-beta) = *INS* >= 2% of UMIs, *INS* > *GCG*,
  *INS* > *SST*, no *PTPRC* or *CD3E* reads. Clean beta = also no reads of *CD52*, *CORO1A*, *LAPTM5*, *CCL5*, *NKG7*.
  Immune = *PTPRC* >= 2 and *INS* < 1%; stromal = *COL1A1* + *COL3A1* >= 3, no *PTPRC*, *INS* < 1%; other endocrine =
  (*GCG* + *SST* + *TTR*) >= 1% of UMIs among the rest; alpha (adult islets) = *GCG* >= 2% and dominant, no *PTPRC*.
- Pseudobulk = summed raw counts; CPM over all genes. Fold changes use a pseudocount of 1 CPM unless stated.
- Ambient expectation for SC-beta *IL18BP* = (share of the five immune markers in SC-beta UMIs / share in all QC UMIs) x
  all-cell *IL18BP* CPM.
- Graft per-cell rule: in >= 3 infiltrated grafts with >= 10 SC-beta cells, clean SC-beta CPM >= 10x the
  control median clean CPM (pseudocount 1), observed / ambient >= 5, and positive fraction >= 3% and >= 3x the pooled
  control fraction.
- Adult interferon test: IFN-gamma-containing arms without NMMA vs same-preparation untreated; pass if log2FC >= 1 in
  >= half the pairs and median treated CPM >= 5, with *GBP1* or *STAT1* log2FC >= 1 in >= half the pairs.
- Poly(I:C) test: same form over 7 donor-time pairs (patient 4's untimed control serves its treated samples).
- Bulk: paired differences per donor; GSE310965 values are the deposited variance-stabilized counts; GSE205853 uses
  log2(CPM + 1) of the two high-dose arms averaged minus untreated.
- Resting adult beta cells: donors with >= 20 gated beta cells (HPAP also requires the authors' beta label).

## Outputs
`results/graft_by_class.tsv`, `graft_beta_cells.tsv.gz`, `graft_tests.tsv`, `adult_cytokines_by_sample.tsv`,
`adult_cytokines_pairs.tsv`, `adult_cytokines_test.tsv`, `single_stimuli_beta.tsv`, `single_stimuli_folds.tsv`,
`viral_by_sample.tsv`, `viral_pairs.tsv`, `viral_test.tsv`, `bulk_islets.tsv`, `bulk_per_donor.tsv`,
`hpap_labelled_beta.tsv`, `adult_rest_by_donor.tsv`, `adult_rest_summary.tsv`; `numbers.json`;
`figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}`.

## Controls and what fails
Positive controls
- Interferon response: *GBP1* or *STAT1* rises at least twofold in 9 of 9 interferon pairs (GSE251730) and in 6 of 7
  poly(I:C) pairs (GSE274264); *STAT1* rises 15- to 28-fold with IFN-gamma in GSE237448.
- ER stress was applied: *HSPA5* rises 2.5- to 3.3-fold with thapsigargin and 17- to 25-fold with brefeldin A.
- Attack was present: graft immune cells carry *IFNG* (median 448 CPM), *CD8A* (168) and *GZMB* (684).

Negative controls and checks against artifacts
- Ambient RNA: expected spill-over into SC-beta cells is at most 0.05 CPM, and observed levels are 993-3,310 times that;
  clean SC-beta cells give the same result (15.5-77.9 CPM). Immune cells carry only 1.4-5.6 CPM (all 6 attacked grafts).
- Leave-one-out over attacked grafts: largest one-sided Mann-Whitney P = 0.012.
- SC-beta cells cultured alone: 0.95 and 1.18 CPM; control grafts median 0.584 CPM.
- Looser cell filter (>= 500 UMIs, >= 200 genes, as in `gbp1-islet-switch`): medians 0.575 and 65.2 CPM.

The claim fails if any of these holds (none does)
- Attacked grafts not above controls: P = 0.0048, ratio of medians 112 (41.8 with pseudocount 1).
- Ambient RNA or contamination: observed / ambient >= 993 in all 4 grafts; clean SC-beta >= 10.3x control.
- No IFN-gamma induction in adult beta cells: 9 of 9 pairs log2FC >= 1 (1.66-5.55).
- Rest as high as attack: control grafts 0.89% of the attacked median; cells alone at most 0.61% of the co-culture median.

What fails or is weak
- Poly(I:C) test fails: 3 of 7 pairs (all 48 h), median treated 1.63 CPM (< 5). CVB3 1 of 8 pairs.
- Leak at rest in adult beta cells: group medians 0.26-2.23 CPM, 44 of 65 donors without type 1 diabetes
  > 1 CPM, 16 of the 27 with no diabetes of either type (*GBP1*: 0-0.078, none > 1).
- Output under attack about a ninth of *GBP1* (65 vs 604 CPM in SC-beta cells of attacked grafts).
- Not beta-specific: other endocrine cells 30-116 CPM in the 4 attacked grafts with SC-beta cells; adult alpha cells 74-171 CPM at 18 h.
- Not specific to interferon gamma: IL-1beta alone raised beta-cell *IL18BP* at least twofold in 3 of 5 GSE251730
  donor-time pairs (at most 3.8-fold) and 2.0- to 2.9-fold in all 5 GSE237448 donors; TNF 4.2- to 24-fold.
- Bulk GSE310965: *IL18BP* rose by more than 1 unit in 18 of 20 donors; the other two (+0.002 and -1.31) are
  preparations in which *GBP1* also rose less than 1 unit.
- IL-18 ligand: *IL18* median 0.04 CPM in graft immune cells, 0 reads in attacked SC-beta cells.
- Type 1 diabetes: the pooled HPAP value (18.41 CPM) is 75 of 80 reads from one donor; not claimed.
- Only 4 attacked grafts keep SC-beta cells (12-40 each); the graft comparison is exploratory, with the adult-islet
  datasets as independent tests.
