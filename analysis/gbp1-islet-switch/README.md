# gbp1-islet-switch

The hypothesis: stem-cell-derived islets carrying a payload knocked in at the endogenous *GBP1* gene may make
tolerance payloads mainly while they are exposed to interferon. The proposed layout is payload-P2A-GBP1 (payload and
P2A in frame at the start of the *GBP1* coding sequence), because GBP1 is prenylated at a C-terminal CaaX motif that a
P2A tail left on GBP1 would likely block. *GBP1* is near zero in resting adult beta cells and in stem-cell-derived beta
(SC-beta) cells, it is the most strongly induced SC-beta gene in grafts attacked by human immune cells (a near tie with
*PSMB9* and *BST2*), and in adult beta cells interferon-gamma raises it a median 83-fold (17- to 245-fold) while the ER
stressors thapsigargin and brefeldin A change it at most 1.7- and 2.2-fold. TNF alone and a viral RNA mimic
(poly(I:C)) also raise it, so the gate is mainly, not only, interferon. The design is untested; the closest prior work
is a patent application (WO2023070019A1) claiming payloads inserted at the disrupted 3' UTR of the
interferon-inducible *CD274* (PD-L1) gene in stem cells and stem-cell beta cells.

Everything below is computed from public data by the scripts in this folder.

## Inputs (all downloaded by `fetch_data.sh` into `data/gbp1-islet-switch/`)
| Input | Version / accession | Used for |
|---|---|---|
| Sintov et al. 2022, SC-islet grafts in humanized mice | GEO GSE200083 (10x filtered matrices, series matrix) | graft test, genome-wide ranking |
| Sintov et al. 2022, SC-islets with allogeneic PBMCs | GEO GSE200084 | co-culture test |
| HPAP islets (Fasolino et al. 2022) | CELLxGENE dataset 37b21763 (h5ad version b984e7ba) | resting adult beta cells; type 1 diabetes donors |
| T2D48 islet beta cells (Bandesh et al. 2026) | CELLxGENE dataset 6d452161 (h5ad version faacd98e) | resting adult beta cells (no diabetes, prediabetes, type 2 diabetes) |
| Maestas et al. 2024, islets with single stimuli | GEO GSE237448 (patients 1-5) | interferon, TNF, IL-1beta, ER stress in beta cells |
| Veronese-Paniagua et al. 2025, islets with poly(I:C) or CVB3 | GEO GSE274264 | viral stimuli in beta cells |
| Webster et al. 2025, islets with cytokines (20 donors) | GEO GSE310965 (batch-corrected normalised counts) | bulk islet induction |
| Benaglio et al. 2022, islets with cytokines (4 donors) | GEO GSE205853 (raw counts) | bulk islet induction |
| Sokolowski et al. 2024, islets with thapsigargin or cytokines | GEO GSE251911 (raw counts) | bulk ER-stress and cytokine contrasts |
| gnomAD | v4.1 gene constraint table | loss-of-function tolerance (LOEUF) |

## Run order
From the repository root: `bash analysis/gbp1-islet-switch/run_all.sh all` (or `figures` to redraw from `results/`).

1. `fetch_data.sh`: downloads (cached; about 7 GB).
2. `compute.sbatch` (one SLURM job, 2 CPUs, 64 GB requested; the last run took 2 min 17 s with 4.4 GB peak memory) runs
   - `01_scislet.py`: SC-beta pseudobulks per graft or culture, graft test, ambient-RNA check, genome-wide ranking;
   - `02_adult_beta.py`: beta-cell pseudobulks per donor in HPAP and T2D48 (h5ad rows read per donor);
   - `03_maestas.py`: beta-cell pseudobulks per patient and stimulus;
   - `04_bulk_islets.py`: bulk islet contrasts;
   - `05_viral.py`: beta-cell pseudobulks after poly(I:C) or CVB3;
   - `06_select.py`: locus selection check.
3. `07_numbers.py` writes `numbers.json`; `08_fig1.py` and `09_fig2.py` draw the figures and copy them to
   `site/assets/figures/gbp1-islet-switch/`.

## Methods in brief
- Cell gate (all single-cell data): >= 500 UMIs, >= 200 genes, mitochondrial share < 25%; beta = *INS* >= 2% of the
  cell's UMIs, *INS* > *GCG*, *INS* > *SST*, no *PTPRC* or *CD3E* reads. HPAP cells must also carry the authors' beta
  label. Pseudobulk = summed raw counts; CPM over all genes. Donors or conditions need >= 20 gated beta cells
  (grafts >= 5).
- Graft test: one-sided exact (permutation) Mann-Whitney over grafts (infiltrated vs control), with leave-one-out. Genome-wide ranking:
  log2((median infiltrated CPM + 1) / (median control CPM + 1)) over genes with >= 10 CPM in either group.
- Ambient RNA: expected *GBP1* CPM in SC-beta cells = (share of *CD52*, *CORO1A*, *LAPTM5*, *CCL5*, *NKG7* reads in
  SC-beta cells / share in all cells) x all-cell *GBP1* CPM. *PTPRC* is excluded because the beta gate requires zero
  *PTPRC* reads.
- Fold changes in single-cell stimulus experiments: (CPM treated + 1) / (CPM control + 1), per donor (GSE237448);
  plain CPM ratios for poly(I:C) vs water at 48 h (GSE274264, the 3 patients with all three 48 h samples).
- Hashtag pools (GSE237448 patients 1-3): a cell goes to the hashtag with the most counts if that count is >= 10 and
  >= 3 times the second; hashtag names are read from the second column of the features file, which recovers
  patient 3. Results are also reported without patient 3 (`*_without_P3` in `numbers.json`).
- Bulk: paired log2 differences per donor; GSE310965 values are the deposited variance-stabilised counts.
- Locus selection: genes induced >= 32-fold in grafts and in co-culture, adult resting group medians <= 1 CPM in every
  group without type 1 diabetes, gnomAD v4.1 LOEUF >= 0.6; ranked by graft induction.

## Outputs
`results/scislet_by_sample.tsv`, `scislet_graft_test.tsv`, `scislet_genomewide.tsv`, `adult_beta_by_donor.tsv`,
`adult_beta_gene_summary.tsv`, `maestas_beta_by_condition.tsv`, `maestas_folds.tsv`, `bulk_islets.tsv`,
`bulk_gbp1_per_donor.tsv`, `viral_beta.tsv`, `locus_selection.tsv`; `numbers.json`; `figures/fig1.{pdf,png}`,
`figures/fig2.{pdf,png}`.

## Controls and what fails
Positive controls
- Interferon response: *STAT1* rises 15- to 28-fold with IFN-gamma in adult beta cells (GSE237448) and 8.3- to
  17-fold with poly(I:C) (GSE274264).
- ER stress was applied: *HSPA5* rises 2.5- to 3.3-fold with thapsigargin and 17- to 25-fold with brefeldin A in
  beta cells; *HSPA5* and *DDIT3* rise 5.6- and 5.8-fold with thapsigargin in whole islets (GSE251911).
- Gate purity: SC-beta cells in attacked grafts have 20-35% of their UMIs from *INS*.

Negative controls and checks against artefacts
- Ambient RNA: the expected spill-over of *GBP1* from immune-cell RNA into SC-beta cells, judged from five immune
  markers other than the gating marker *PTPRC*, is 0.20-0.72 CPM, at most 0.10% of the observed level; SC-beta cells with no immune-marker reads at all give the same result (399-938 CPM),
  and immune cells in the same grafts carry less *GBP1* (48-77 CPM) than the beta cells.
- Leave-one-out over attacked grafts: largest one-sided exact Mann-Whitney P = 0.012.
- SC-beta cells cultured alone: 0.03 and 0 CPM.

The claim fails if any of these holds (none does)
- SC-beta *GBP1* at rest (control grafts or cells cultured alone) at >= 10% of the attacked or co-culture
  median: control median is 0% of the attacked median; cells alone 0.03 and 0 CPM.
- Attacked grafts not higher than controls (P >= 0.05 and ratio of medians < 4): P = 0.0048, ratio 606.
- IFN-gamma < 8-fold in most donors, or thapsigargin, brefeldin A or IL-1beta >= 25% of the IFN-gamma level in
  most donors: IFN-gamma 17- to 245-fold in all 5 donors; thapsigargin at most 8.7%, brefeldin A at most 5.1%,
  IL-1beta at most 6.8% of the IFN-gamma level.
- Expected ambient RNA >= 20% of the observed SC-beta level in most grafts: at most 0.10%.
- TNF at >= 50% of the IFN-gamma level in most donors would make the gate a general inflammation sensor; TNF
  reaches 3.8-28%, and the TNF and viral responses are reported as limits of the gate.

What fails or is weak
- Only 4 attacked grafts keep >= 5 gated SC-beta cells (12-68 cells each); 2 infiltrated grafts have none.
- Only 1 donor with type 1 diabetes has >= 20 gated beta cells (HPAP020); HPAP021 has 2.
- TNF (1.9- to 70-fold) and poly(I:C) (3.9- to 10.4-fold) also raise *GBP1*, and thapsigargin raises it 3.1-fold in
  whole islets (4.3% of the mean cytokine level in the 10 donors of both experiments, against 0.84% with DMSO), so the
  gate is mainly, but not only, interferon.
- GSE310965 values are the deposited batch-corrected, variance-stabilised counts, so its log2 changes are approximate.
- *IFI27* (rank 4 in grafts) has no gnomAD LOEUF on a MANE Select transcript and fails the loss-of-function filter.
