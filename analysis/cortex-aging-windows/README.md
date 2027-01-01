# cortex-aging-windows

Developmental expression change in cortical cell types (developing-cortex single-nucleus data) against adult cortical
aging change (GTEx v8 frontal cortex and cortex), by age window, cell class, and excitatory-neuron layer group.

Run from the repository root:

    bash analysis/cortex-aging-windows/run_all.sh all

| Step | What it does | Output |
|---|---|---|
| `fetch_data.sh` | links or downloads the CELLxGENE h5ad (dataset 1a38e762, version 50671879), GTEx v8 TPM and annotations, GENCODE v46 | `data/cortex-aging-windows/raw/` |
| `01_compute.py` (SLURM, `01_compute.sbatch`) | GTEx aging t (BA9, cortex); marker-score cell calls; donor x class pseudobulks; correlations of window contrasts with the aging t (raw and spline-partial); child-to-teen leave-one-donor-out, label permutation (also stratified by cohort and chemistry), and L2/3 minus L5/6 bootstrap | `results/correlations.tsv`, `robustness.tsv`, `robustness_stratified.tsv`, `l23_l56_bootstrap.tsv`, `ex_gene_contrasts.tsv`, `pseudobulk_counts.tsv`, `donor_counts.tsv`, `stats.json`; intermediates in `data/cortex-aging-windows/work/` |
| `02_bootstrap.py` (same job) | donor bootstrap (200 resamples per cohort, class, and window) | `results/window_bootstrap.tsv` |
| `03_numbers.py` | collects every number shown on the page | `numbers.json` |
| `04_fig1.py` | Figure 1 | `figures/fig1.pdf`, `figures/fig1.png` (copied to `site/assets/figures/cortex-aging-windows/`) |

Notes
- Age bins: prenatal (gestational "LMP month" stages), infant (birth to under 3 years), child (3 to 12), teen (13 to
  20), adult (over 20). Pseudobulks need at least 20 nuclei. "All cohorts" excludes the 10x multiome donor (one
  prenatal Trevino donor). "Herring" means its 10x 3' v3 donors and "Velmeshev" its 10x 3' v2 donors; the three Herring
  10x v2 donors (1 child, 2 infant) enter only the all-cohort analyses.
- All tissues in the dataset are used. Besides cortex, it holds prenatal nuclei from the ganglionic eminences, nearly
  all of which are called inhibitory neurons, so prenatal inhibitory pseudobulks partly sample interneurons before
  they reach the cortex. The GTEx frontal cortex (BA9) and cortex samples share many donors.
- Donor bootstraps (window bootstrap and L2/3 minus L5/6) draw 200 resamples and discard those in which a bin has fewer
  than two distinct donors, so the Herring rows use 171 to 200 resamples (column `n_boot`).
- Label permutations: p = (k + 1) / (n + 1), with k of the n splits at least as large as the observed correlation. With
  all splits enumerated (Herring), the observed split is among the n, so this p is slightly conservative. For all
  cohorts, a second permutation (1,000 splits) shuffles the teen label only within each dataset and assay, keeping
  each stratum's teen count (`robustness_stratified.tsv`).
- The partial correlation removes cubic-spline fits (5 knots) on log10 gene span, mean developmental log2 CPM, and mean
  GTEx BA9 log2 TPM from the ranks of both variables; genes need median TPM >= 1 in both GTEx tissues and mean
  log2 CPM >= 1 in the two developmental bins.
- Random seeds: 179 (permutations when more than 1,000 label splits exist, and the L2/3 minus L5/6 bootstrap), 1791
  (stratified permutation), and 1792 (window bootstrap). Donor-level metadata stay in `data/` and are not written to `results/`.
- `cited_numbers.tsv` lists numbers on the page that come from references or are identifiers or parameters;
  `refs.tsv` lists the references for `shared/bibcheck.py`.
