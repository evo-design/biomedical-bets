# Quiescent and senescent fibroblasts may raise IGIP RNA

Hypothesis: when human fibroblasts leave the cell cycle, whether they become quiescent or senescent, they raise RNA of
*IGIP*, a gene for a short IgA-inducing peptide; whether the peptide is made is unknown. This folder recomputes every
number and the figure on the page `content/bets/igip-fibroblast-arrest.json` from public data.

## Inputs

All inputs are downloaded by `fetch_data.sh` into `data/igip-fibroblast-arrest/dl/` (about 165 MB).

| Input | Version / file | Used for |
|---|---|---|
| GEO GSE130727 (Casella et al. 2019) | `GSE130727_RAW.tar` gene counts, two series matrices | 7 fibroblast and 2 endothelial senescence comparisons |
| GEO GSE63577 (Marthandan et al. 2016) | `GSE63577_counts_rpkm_exvivo_jenage_data.xls.gz`, sheet `counts` | 5 strains, replicative senescence |
| GEO GSE268487 | `GSE268487_pro_qui_sen_ft_counts.txt.gz` (HTSeq) | LF1 proliferating, quiescent, senescent |
| GEO GSE227766 | `GSE227766_RAW.tar` (STAR gene counts; GSM7107921-43 only) | IMR-90 RNA and ribosome footprints, reads per library |
| GEO GSE56293, GSE61130, GSE19018 + GPL570 annotation | count tar, FPKM workbook, series matrix | three held-out series |
| GEO GSE226189 (Tsitsipatis et al. 2023, Aging Cell) | `GSE226189_RAW.tar` gene counts | IGIP RNA in 82 donor fibroblast lines |
| Da Silva Fernandes et al. 2026, Nat Commun | Supplementary Data 1 (`MOESM3`) and 2 (`MOESM4`) from PMC13582980 | IMR-90 FPKM at four stages; proteome search |
| Tsitsipatis et al. 2022, Aging Cell | Table S2 (`ACEL-21-e13609-s002.xlsx`) from PMC9124301 | 82-donor proteome search |
| GTEx v8 | `GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz` | median TPM per tissue |
| UniProt A6NJ69, Human Protein Atlas ENSG00000182700 | JSON entries (no checksum; updated over time) | protein existence, length, function evidence |
| xlrd 2.0.1 wheel (PyPI) | pinned by sha256 | reading the Excel 97 file of GSE63577 |

## Run order

`bash analysis/igip-fibroblast-arrest/run_all.sh all` from the repository root (about 8 minutes on one core, under
2 GB; no SLURM steps). `run_all.sh figures` rebuilds `numbers.json` and the figure from `results/`.

1. `fetch_data.sh`: downloads (cached; supplements checked by sha256).
2. `01_rna_contrasts.py`: log2(CPM + 0.2) group-mean contrasts for 27 comparisons (19 fibroblast senescence, 2
   endothelial, 2 quiescence, 3 footprint, 1 old non-senescent) -> `results/rna_contrasts.tsv`,
   `results/footprint_counts.tsv`, `results/gse19018_probes.tsv`. The script was shared with the bet
   `pafah-subunit-switch` (the folder name sets the data path), whose copy uses the same GSE19018 probe rule below. The columns used here are `IGIP` and `MKI67`. CPM uses gene rows only (HTSeq and
   STAR summary rows dropped), which matters for a single gene. GSE227766 libraries are strand-specific, so their
   counts come from the stranded STAR column (reverse for RNA-seq, forward for ribosome footprints). The GSE19018 series-matrix values are centered on each
   probe's median across the 12 arrays, so they carry no information on probe brightness; a gene's value is the mean of
   all GPL570 probes annotated to that gene alone (two for IGIP, four for MKI67), and each probe's own contrast is
   written to `results/gse19018_probes.tsv` (IGIP probes: +0.49 and +0.12 at senescence; mean +0.30).
3. `02_support.py`: IMR-90 FPKM by stage, proteome search for IGIP, the 82-donor RNA age slope (age and sex, HC3),
   GTEx medians, and database annotation -> `results/imr90_stages.tsv`, `results/proteome_presence.tsv`,
   `results/donor_rna.tsv`, `results/donor_rna_points.tsv`, `results/gtex.tsv`, `results/annotation.tsv`.
4. `03_numbers.py` -> `numbers.json` (including the Spearman correlation of IGIP and MKI67 changes over the 21
   arrest comparisons).
5. `04_fig1.py` -> `figures/fig1.{pdf,png}` and `site/assets/figures/igip-fibroblast-arrest/fig1.png`.

## Controls and checks

- Quiescent controls in two studies separate growth arrest from senescence; old IMR-90 cells that had not senesced
  control for time in culture.
- Three held-out series that played no part in choosing the gene.
- An independent donor cohort (82 lines) tests for a donor-age association.

## What fails or is limited

- No proteome detects IGIP, and ribosome profiling captures 1 to 13 IGIP footprint reads per library, so peptide
  output and translation are unmeasured.
- In LF1 cells quiescence gives 91% of the rise at senescence.
- The independent 82-donor cohort shows no age trend; no donor-age claim is made.
- IGIP is weakly expressed in fibroblasts (GTEx median 9.4 TPM; about 1 FPKM in IMR-90 cells).
