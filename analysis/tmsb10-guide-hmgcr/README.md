# A TMSB10 CRISPRi guide pair may silence HMGCR through a promoter seed match

In several public CRISPR interference (CRISPRi) Perturb-seq datasets, the perturbation labelled *TMSB10* lowers
*HMGCR*, the statin target, nearly as much as *HMGCR*'s own guides. All of these datasets use one dual-guide reagent
for *TMSB10*. One of its two guides (guide A, GGCCCTGGGACCGAGAAGAG) matches the *HMGCR* promoter over its 12
PAM-proximal nucleotides next to a GGG PAM, 107 bp downstream of the *HMGCR* transcription start site. This analysis
checks that observation in each dataset, tests it against *TMSB10* guides that lack the seed match and against
guides for unrelated genes that seed the same site, and asks how often promoter seed matches of this kind come with
knockdown of the matched gene across two genome-wide screens. Every number on the page is produced here.

## Inputs

All inputs are public. `fetch_data.sh` downloads them (cached; local copies may be placed first);
`01_remote_extract.py` reads two further files by HTTP range requests.

| Input | Source | Version | Used by |
|---|---|---|---|
| H1 embryonic stem cells, differential-expression tables (Virtual Cell Challenge 2025) | Hugging Face arcinstitute/PIE_arc_vcc_25 | revision c743ddc | 02 |
| K562, RPE1, HepG2 essential-gene screens, differential-expression tables | Hugging Face arcinstitute/PIE_replogle_nadig_essential | revision 5119439 | 02 |
| K562 genome-wide Perturb-seq, raw and normalized pseudobulk | figshare 20029387 (files 35774443, 35773217) | 2022 release | 04, 06 |
| Jurkat essential-gene screen, raw single cells | Hugging Face arcinstitute/Replogle-Nadig-Preprint (GSE264667) | revision 833d2be | 01, 13 |
| Primary CD4 T cells, genome-scale CRISPRi pseudobulk and guide metadata | S3 genome-scale-tcell-perturb-seq/marson2025_data | accessed 2026-12-24 | 01, 03, 12 |
| hiPSC genome-scale CRISPRi, per-guide log2 fold changes | figshare 26819743 (file 49291672) | accessed 2026-12-24 | 11 |
| VIPerturb-seq K562 genome-wide objects (binA, binB) | Zenodo 18460279 | accessed 2026-12-24 | 09, 10 |
| X-Atlas/Orion HCT116 single cells (109 parquet files) and gene metadata | Hugging Face Xaira-Therapeutics/X-Atlas-Orion | revision 53a5bc9 | 07, 08 |
| X-Atlas/Orion guide library | figshare+ 29190726 (file 57368587) | accessed 2026-12-24 | 05 |
| hCRISPRi-v2 library table | github.com/mhorlbeck/ScreenProcessing | master | 03 |
| K562 genome-wide dual-guide pairs; VIPerturb-seq guides | github.com/AustinHartman/perturb_seed | commit acf4ccf | 03, 05, 06 |
| Seed off-target candidate tables (K562 genome-wide, HCT116, CD4 T cells, VIPerturb-seq K562) and K562 seed hits | github.com/AustinHartman/perturb_seed_reproduce | commit db5d481 | 06, 14 |
| MANE Select | NCBI RefSeq MANE | v1.5 | 03, 05, 06 |
| hg38 reference | UCSC | hg38 | 03, 05 |
| *HMGCR* transcript starts (promoter-region bounds, typed into `03_seed_hmgcr.py`; not downloaded) | GENCODE | v44 | 03 |

The hCRISPRi-v2 table (ScreenProcessing master), the CD4 h5ad, and the CD4 sgRNA library table on S3 are not
version-pinned. `fetch_data.sh` checks the two downloaded tables against the SHA-256 sums below and stops on a
mismatch; the cached remote reads are listed for comparison. SHA-256 of the copies used here: `CRISPRi_v2_human_librarytable.txt`
71d1689171f51cd6b7381830bef9ad1601ff24d46e4c3c90c6aedf262f9ca2c7; `cd4_sgrna_library_metadata.suppl_table.csv`
00a1bec2afc2082fc79765531696d7e22672a8ba904ea54c035858f425a657a8;
cached remote reads (`DATA/tmsb10-guide-hmgcr/remote/`) `cd4_rows.tsv`
b49f704a31f6196865e0f099e57c10d1bdbf0084e2b6fb548fe5866ce90b35c0, `jurkat_rows.tsv`
5aaee42ac2ab28537b8d99feeff7fae77cb593e13956a73bf9cc10a09c11a6f3, `obs_labels.tsv`
5850cc61b8e321a51c5b9ad113a887a6f547a55ca6f6efa3bd7b8f8f7deb4153.

## Run order

`bash analysis/tmsb10-guide-hmgcr/run_all.sh all` from the repository root (about 75 minutes of wall time, plus
downloads on a first run). `run_all.sh figures` rebuilds `numbers.json` and the figures from `results/`.

| Step | What it does | Where | Resources |
|---|---|---|---|
| `fetch_data.sh` | downloads (about 60 GB; cached) | login | network |
| `remote.sbatch` → `01_remote_extract.py` | CD4 pseudobulk rows and Jurkat cells by range requests (cached) | SLURM | 1 core, 8 GB, about 10 min |
| `02_pie.py` | *HMGCR* and sterol genes under every target in the four published tables | login | under 1 min, 2.5 GB |
| `03_seed_hmgcr.py` | seed matches at the *HMGCR* promoter; library calibration; the +106 to +110 site; CD4 and VIPerturb-seq guides examined | login | under 1 min |
| `04_gwps_site.py` | K562 genome-wide: *HMGCR* change by seed group | login | under 1 min, 1.3 GB |
| `12_cd4.py`, `13_jurkat.py` | CD4 T cells and Jurkat statistics with non-targeting nulls | login | a few minutes |
| `compute.sbatch` | `05_seed_scan_all.py` (promoter seed scan of 64,368 spacers against every MANE TSS, about 17 min), `09_bradu_extract.R`, `10_bradu.py`, `07_xaira_pseudobulk.py`, `08_xaira_test.py`, `06_generalise.py k562` and `hct116`, `11_feng.py` | SLURM | 4 cores, 64 GB, about 45 min |
| `14_guideA_seeds.py` | other promoters seeded by guide A; *CSDE1* seeds and values of the other +106 to +110 pairs; published candidate tables | login | about 2 min, 1.5 GB |
| `20_numbers.py`, `21_fig1.py`, `22_fig2.py` | `numbers.json`, Figures 1 and 2 | login | seconds |

Interpreters: `BB_PYTHON` (pandas 3, scipy, pyarrow, anndata, h5py, fsspec, pyfaidx, matplotlib) and `BB_RSCRIPT`
(R with SeuratObject and Matrix). Scripts are run with `python3 -I`.

## Outputs (`results/`)

- `pie_hmgcr_all.tsv`, `pie_focus.tsv`, `pie_sterol_median.tsv`: published tables (log2 fold changes, ranks).
- `seed_hmgcr_tmsb10.tsv`, `seed_hmgcr_k562gw_pairs.tsv`, `seed_hmgcr_calibration.tsv`, `seed_hmgcr_site.tsv`,
  `seed_hmgcr_cd4.tsv` (CD4 and VIPerturb-seq guides examined).
- `gwps_hmgcr.tsv`, `gwps_site_summary.tsv`: K562 genome-wide *HMGCR* change and seed groups.
- `feng_focus.tsv`, `feng_hmgcr_null.tsv` (hiPSC); `cd4_focus.tsv` (CD4 T cells); `bradu_focus.tsv` (second K562
  screen); `jurkat_focus.tsv`; `xaira_focus.tsv` (HCT116).
- `gen_k562_*`, `gen_hct116_*`: genome-wide test (summary, strata by seed length and position, window pairs),
  `gen_k562_robustness.tsv`.
- `guideA_seeds.tsv`: other promoters seeded by guide A, with values under the TMSB10 label; `csde1_site_pairs.tsv`:
  *CSDE1* seeds of the K562 pairs that seed the *HMGCR* +106 to +110 site and *CSDE1* change under them; `hartman_check.tsv`:
  whether the four published seed off-target candidate tables and the K562 seed-hit table list TMSB10 to *HMGCR*.
- `reagent_labels.tsv`: guide-pair identifiers of the TMSB10, HMGCR and AAR2 perturbations in the single-cell files.
- `numbers.json`; `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}` (copied to `site/assets/figures/tmsb10-guide-hmgcr/`).

## Statistics

- Published tables: the authors' log2 fold changes and adjusted p values; rank 1 = most negative among targets.
- K562 genome-wide (raw): log2((mean UMIs + 0.001) / (mean of 585 non-targeting pseudobulks + 0.001)); percentile among
  10,673 perturbations. Normalized table (genome-wide test): the authors' z-scores.
- Single-cell and pseudobulk data (Jurkat, CD4, HCT116, second K562 screen): log2((observed + 0.5) / (expected + 0.5)),
  expected from the gene's share of UMIs in non-targeting cells; nulls from non-targeting cells or pseudobulks drawn
  to the same size. Statistics differ between sources, so values are compared within a dataset, not across datasets.
- Seeds: contiguous exact matches counted from the PAM-proximal end of the 20-nt spacer; NGG or NAG PAM; PAM
  position = the N of NGG, relative to the MANE Select TSS in the gene's direction.
- *HMGCR* promoter region (site controls, Fig. 2A): chr5:75,335,329-75,338,348, 1 kb either side of the cluster of
  GENCODE v44 *HMGCR* transcript starts from ENST00000511206.5 (75,336,329) to ENST00000681271.1 (75,337,348), which
  contains the MANE Select start (ENST00000287936, 75,337,220). The bounds are typed into `03_seed_hmgcr.py`; the next
  start (ENST00000681410.1, 75,338,133) and the internal starts further downstream are left out.
- Null sizes: CD4 T cells, 60 random non-targeting pseudobulks per donor and condition as the reference and 1,000
  draws; Jurkat, 1,500 random non-targeting cells and 500 draws; second K562 screen, all non-targeting cells of each
  object and 1,000 draws.

## Controls

- Positive controls: *HMGCR*'s own guides in each dataset (where measurable); the published library guides for
  *HMGCR* map at its promoter with 19-20 matching positions (`seed_hmgcr_k562gw_pairs.tsv`, `seed_hmgcr_cd4.tsv`).
- Reagent controls: seed-free *TMSB10* guides in three screens (hiPSC, CD4 T cells, second K562 screen).
- Site controls: guides for unrelated genes that seed the same site (PAM at +106 to +110), against guides seeding
  elsewhere in the promoter region.
- Genome-wide test: the same seed rule 1-3 kb from the TSS (distal control), NAG against NGG PAMs, seed-length
  gradient, perturbations with weak global effects only, and a within-perturbation comparison.
- SREBP-pathway guides in the second K562 screen (SREBF2, MBTPS1, MBTPS2, SCAP) to calibrate a program-level dip.

## What does not hold

- In HCT116 (X-Atlas/Orion) the same guide pair does not lower *HMGCR*, and its on-target *TMSB10* knockdown is weak;
  of the four other pairs that seed the +106 to +110 site with an NGG PAM, only AAR2 falls below the 1st percentile there.
- In the second K562 screen, seed-free *TMSB10* guides give a small dip in *HMGCR* together with *HMGCS1* (the sterol
  median does not move), unlike the seed pair, under which *HMGCS1* rises; a small contribution of TMSB10 biology in
  K562 is not excluded.
- In Jurkat the *HMGCR* fall under the seed pair is small and imprecise (31 cells), although the sterol feedback genes
  rise strongly.
- Guide A has never been tested alone in these data; both guides are always delivered together.
