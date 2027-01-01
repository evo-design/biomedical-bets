# A GMIP CRISPRi guide may silence MRPS33 by a seed match, making GMIP look like a mitoribosome gene

Public CRISPRi Perturb-seq screens record a mitochondrial ribosome-like profile for *GMIP*, a gene that K562 cells
barely express. This analysis shows that guide A of the *GMIP* guide pair matches the *MRPS33* promoter over its 11
PAM-proximal nucleotides, at the site used by *MRPS33*'s own guide; that *MRPS33* mRNA falls under the *GMIP* pair in
four screens (K562, RPE1, HEK293T, HCT116) but not under other small-subunit knockdowns; that an unrelated *PDLIM2*
guide pair seeding the same site reproduces the loss in K562 and HCT116 cells while a seed-free *PDLIM2* pair does
not; and that seed matches near start sites explain about 5% of phenotypic profiles in the K562 screen, 51 of them for
barely expressed targets.

## Inputs (all public; `fetch_data.sh` downloads them, skipping files already present)

| Input | Version / source | Used by |
|---|---|---|
| K562 genome-wide and RPE1 Perturb-seq pseudobulk (z-normalized), Replogle et al. 2022 | figshare 20029387 (files 35773217, 35775512) | 01, 06 |
| Table S3 (perturbation clusters), Replogle et al. 2022 Cell | Elsevier supplementary mmc3.xlsx | 05 |
| K562 dual-guide library (`sgrna_replogle.csv`) | github.com/AustinHartman/perturb_seed, commit acf4ccf | 04, 06 |
| hCRISPRi-v2 activity scores, Horlbeck et al. 2016 | eLife 19760 supplementary file 1 | 05 |
| K562 CRISPRi growth phenotypes, Replogle et al. 2022 eLife | eLife 81856 supplementary file 2 | 05 |
| Published seed off-target candidates, K562 (Hartman et al. 2026) | github.com/AustinHartman/perturb_seed_reproduce, commit db5d481 | 05, 06 |
| X-Atlas/Orion differential-expression tables (PIE), HCT116 and HEK293T | huggingface arcinstitute/PIE_x_atlas_orion, commit abfa3da | 02 |
| X-Atlas/Orion HCT116 single cells, 109 parquet files (46.6 GB) | huggingface Xaira-Therapeutics/X-Atlas-Orion, commit 53a5bc9 | 03 |
| DepMap Public 26Q1 Chronos gene effects | figshare 31660582 (file 67214582) | 05 |
| hg38 (UCSC) and MANE Select v1.5 summary | UCSC; NCBI RefSeq FTP | 04, 06 |

## Run order

`bash analysis/gmip-guide-mrps33/run_all.sh all` from the repository root (set `BB_PYTHON` to a Python with pandas,
numpy, pyarrow, anndata, openpyxl, pyfaidx and matplotlib). `run_all.sh figures` rebuilds numbers.json and the
figures from existing `results/`.

| Step | What it does | Where, resources |
|---|---|---|
| `fetch_data.sh` | downloads the inputs (about 52 GB) | login node |
| `01_k562_rpe1.py` | GMIP profile, MRPS33 mRNA under every K562 and RPE1 knockdown, PDLIM2 pairs, resemblance to MRPS knockdowns | login, 1 min, 2.3 GB |
| `04_seed_sites.py` | guide matches at the MRPS33, ARL2, ELF3 and GMIP start sites | login, seconds |
| `05_tables.py` | guide activity, growth phenotypes, DepMap, Table S3, published candidate table | login, 1 min |
| `compute.sbatch` | `02_orion.py` (DE rows for eight genes), `06_scope_scan.py` (whole-library seed scan and tests), `03_xaira_pairs.py` (HCT116 UMIs per guide pair) | SLURM, 4 CPUs, 64 GB, about 25 min |
| `07_orion_xaira_summary.py` | ranks in the DE tables; HCT116 same-site test | login, seconds |
| `10_numbers.py`, `11_fig1.py`, `12_fig2.py` | numbers.json and figures (copied to `site/assets/figures/gmip-guide-mrps33/`) | login |

## Outputs

`results/`: `k562_summary.json`, `k562_mrps33_by_perturbation.tsv`, `k562_mean_r_to_mrps.tsv`, `rpe1_summary.json`,
`rpe1_mrps33_by_perturbation.tsv`, `seed_sites.tsv`, `tables_summary.json`, `orion_{hct116,hek293t}_focus.tsv.gz`,
`orion_summary.json`, `xaira_pairs_L.tsv.gz`, `xaira_summary.json`, `scope_tuples.tsv.gz`, `scope_proximal_hits.tsv`,
`scope_summary.json`. `numbers.json` holds every number on the page; `cited_numbers.tsv` lists parameters and
identifiers. Figures: `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}`.

## Controls and tests

- Specificity (primary test): *MRPS33* mRNA must fall under the *GMIP* pair (bottom 1%)
  but not under the other 32 small-subunit knockdowns (median above −0.3), with *MRPS33*'s own pair as the positive
  control. Result: −0.80 (3rd of 9,866), others median −0.005, own pair −0.86.
- Same-site guide, HCT116 (primary test): *PDLIM2* P2 at or below −0.5 and in the bottom 1%, *PDLIM2* P1
  above −0.2, control *MRPS33* pair at or below −0.5. Result: −1.13, −0.01, −1.57 (support).
- Whole-library scan: distal matches (1 to 3 kb from the start site) give the chance rate; the *GMIP* to *MRPS33*
  case is the calibration case (recovered).
- Exploratory: the RPE1, HEK293T and HCT116 replications of the *GMIP* pair, the K562 *PDLIM2* comparison, the growth
  phenotypes and the count of mitochondrial ribosome cases.

## Limitations

Every *GMIP* line uses one guide pair, delivered as a single construct; none of the public screens we examined pairs a
seed-free *GMIP* guide with an *MRPS33* readout, so the off-target is inferred, not shown by a seed-mutant guide or by dCas9 binding.
*MRPS33*'s own guide also seeds the *ARL2* promoter, so the *MRPS33* reference knockdown removes *ARL2* too. The
*PDLIM2* guides are also delivered as pairs, so the *PDLIM2* P2 seed guide has not been tested alone.
