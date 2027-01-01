# Senescent fibroblasts may lower PAFAH1B3 relative to PAFAH1B2

Hypothesis: when human fibroblasts become senescent they lower the catalytic subunit PAFAH1B3 (α1) of PAF
acetylhydrolase Ib relative to its sister subunit PAFAH1B2 (α2), in RNA, ribosome footprints, and protein per cell, and
part of this shift accompanies growth arrest and cell enlargement. This folder recomputes every number and the figure
on the page `content/bets/pafah-subunit-switch.json` from public data.

## Inputs

All inputs are downloaded by `fetch_data.sh` into `data/pafah-subunit-switch/dl/` (about 160 MB).

| Input | Version / file | Used for |
|---|---|---|
| GEO GSE130727 (Casella et al. 2019) | `GSE130727_RAW.tar` gene counts, two series matrices | 7 fibroblast and 2 endothelial senescence comparisons |
| GEO GSE63577 (Marthandan et al. 2016) | `GSE63577_counts_rpkm_exvivo_jenage_data.xls.gz`, sheet `counts` | 5 strains, replicative senescence |
| GEO GSE268487 | `GSE268487_pro_qui_sen_ft_counts.txt.gz` (HTSeq) | LF1 proliferating, quiescent, senescent |
| GEO GSE227766 | `GSE227766_RAW.tar` (STAR gene counts; GSM7107921-43 only) | IMR-90 RNA and ribosome footprints against quiescent controls |
| GEO GSE56293, GSE61130, GSE19018 + GPL570 annotation | count tar, FPKM workbook, series matrix | three further series |
| GEO GSE226189 (Tsitsipatis et al. 2023) | `GSE226189_RAW.tar` gene counts | RNA of the 82 donor fibroblast lines |
| Da Silva Fernandes et al. 2026, Nat Commun | Supplementary Data 1 (`MOESM3`) and 2 (`MOESM4`) from PMC13582980 | IMR-90 per-cell (equal cell number) and total-protein proteomes, FPKM |
| Tsitsipatis et al. 2022, Aging Cell | Table S2 (`ACEL-21-e13609-s002.xlsx`) from PMC9124301 | 82-donor fibroblast proteome |
| Lanz et al. 2022, Mol Cell | `mmc2.xlsx` (Table S1) and `mmc10.xlsx` | protein slopes against G1 volume (HLF, RPE-1, fixed ploidy) |
| xlrd 2.0.1 wheel (PyPI) | pinned by sha256 | reading the Excel 97 file of GSE63577 |

## Run order

`bash analysis/pafah-subunit-switch/run_all.sh all` from the repository root (about 10 minutes on one core, under 2 GB;
no SLURM steps). `run_all.sh figures` rebuilds `numbers.json` and the figure from `results/`.

1. `fetch_data.sh`: downloads (cached; supplements checked by sha256).
2. `01_rna_contrasts.py`: log2(CPM + 0.2) group-mean contrasts for 27 comparisons (19 fibroblast senescence, 2
   endothelial, 2 quiescence, 3 footprint, 1 old non-senescent) -> `results/rna_contrasts.tsv`,
   `results/footprint_counts.tsv`, `results/gse19018_probes.tsv`. The GSE19018 series-matrix values are centered on
   each probe's median, so a gene's value is the mean of all GPL570 probes annotated to it alone (one for *PAFAH1B3*,
   three for *PAFAH1B2*), and each probe's contrast is written out. The script is shared with the bet
   `igip-fibroblast-arrest` (the folder name sets the data path), and this copy uses the same probe rule as that one.
3. `02_protein_size.py`: size slopes, donor-age models (protein: age, sex, BMI, and race, with and without size
   scores; RNA: age and sex) and a 1,000-shuffle control, the IMR-90 per-cell proteome with size predictions (also applied to
   the total-protein proteome), and the same-donor RNA -> `results/size_slopes.tsv`, `results/donor_age.tsv`, `results/imr90_protein.tsv`,
   `results/donor_rna.tsv`.
4. `03_numbers.py` -> `numbers.json`.
5. `04_fig1.py` -> `figures/fig1.{pdf,png}` and `site/assets/figures/pafah-subunit-switch/fig1.png`.

## Controls and checks

- Endothelial comparisons in the same study (opposite direction) and old non-senescent IMR-90 cells (no fall).
- Quiescent controls in two studies separate growth arrest from senescence.
- Three further series, each from a separate study. In GSE19018 the ratio change ranges from 0.22 to
  0.43 across the three *PAFAH1B2* probes (the reported value, 0.33, averages them).
- Ploidy slopes as a control axis for the size score; 1,000 shuffles of the size slopes (seed 909).
- Size prediction with and without correction for noise in the size slopes (Spearman-Brown reliability of replicates).

## What fails or is limited

- In LF1 cells quiescence alone gives 67% of the senescent change.
- The donor-age protein slope loses significance once a size score (an exploratory proxy; donor cell volumes were not
  measured) is added; the RNA slope in the same donors is null, and RNA and protein ratios are uncorrelated. No
  donor-age claim is made.
- The per-cell protein result is one study (4 against 4); the size prediction depends on transferring slopes from
  growing cells. The same study's separate total-protein proteome (3 against 3) shows a smaller ratio change (0.11),
  and the same size regression predicts 69% to 94% of it (noise-corrected), against 20% to 25% in the equal-cell data.
  A ratio of two proteins in one sample does not depend on the normalization, so the gap reflects the two experiments
  (isobaric labels for the total-protein proteome, label-free for the equal-cell one).
- Native complexes, enzyme activity, and lipid consequences were not measured.
