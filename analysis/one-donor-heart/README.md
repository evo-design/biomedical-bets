# A one-donor cardiac signal in Tabula Sapiens (one-donor-heart)

Tabula Sapiens is one of the most used references of normal human tissue at single-cell resolution, and screens for
the on-target, off-tumour risk of CAR-T cells, antibody-drug conjugates and T-cell engagers read it. In its current
release one donor, TSP12, supplies almost all of the heart's cardiomyocytes, and about two thirds of those cells
carry *CLDN6* RNA. This analysis checks that signal against Tabula Sapiens' own other heart donors, four other adult
heart datasets, bulk heart RNA (GTEx) with matched calibration genes, fetal heart cells, and tests for ambient RNA,
and it measures the fetal and adult troponin I isoforms in each donor's cardiomyocytes. The bet is that the Tabula
Sapiens cardiac signal for *CLDN6*, *AFP*, *SALL4*, *DLL3* and *GPC2* comes from one fetal-like sample, not from
adult heart muscle, so that reference-based safety screens for therapies against these targets should set that sample
aside. Whether the sample was contaminated or reflects the donor's own biology cannot be settled from the data. The
web page text is `content/bets/one-donor-heart.json`.

## Inputs

All inputs are public and open access. `fetch_data.sh` downloads them (run it from the repository root;
`CHECK_ONLY=1` only checks that each URL answers; `CXG_SNAPSHOT=<dir>` links local copies of matching size).
`DL` below means `DATA/one-donor-heart/` (`shared/paths.py`).

| Input | Version used | Location |
|---|---|---|
| Tabula Sapiens - Heart (CELLxGENE Discover dataset e6a11140, collection e5f58829) | dataset version 82197577 (collection revised 2026-06-11; current when accessed on 2026-12-24) | `DL/cellxgene/ts_heart_82197577.h5ad` |
| Tabula Sapiens - All Cells, release 1 (53d208b0; donor TSP12 only is read) | CELLxGENE Census 2023-12-15 source h5ad | `DL/cellxgene/` |
| Cells of the adult human heart, Litviňuková et al. 2020 (d4e69e01) | Census 2023-12-15 source h5ad | `DL/cellxgene/` |
| Heart Global, single cells and nuclei, Kanemaru et al. 2023 (d567b692) | Census 2023-12-15 source h5ad | `DL/cellxgene/` |
| DCM/ACM heart cell atlas, Reichart et al. 2022 (65badd7a) | Census 2023-12-15 source h5ad | `DL/cellxgene/` |
| Single-nucleus cross-tissue reference, Eraslan et al. 2022 (4ed927e9; heart samples) | Census 2023-12-15 source h5ad | `DL/cellxgene/` |
| Integrated adult and foetal hearts, Knight-Schrijver et al. 2022 (5500c673; fetal whole cells) | Census 2023-12-15 source h5ad | `DL/cellxgene/` |
| GTEx v8 gene median TPM by tissue | `GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz` | `DL/gtex/` |

## Run order

`bash analysis/one-donor-heart/run_all.sh all` runs everything (downloads are cached; the compute step is submitted
with `sbatch --wait`). `bash analysis/one-donor-heart/run_all.sh figures` rebuilds `numbers.json` and the figures
from `results/`. `python3 tools/check_repro.py one-donor-heart` deletes the outputs, re-runs the pipeline, and checks
that `numbers.json` and every figure come out identical. Set `BB_PYTHON` for the Python interpreter (default
`python3`); `BB_CHUNK` sets the rows read per step in `01_extract.py` (default 20,000; 2,000 keeps memory under 1 GB).
The partition named in the `.sbatch` file belongs to our cluster. The analysis used Python 3.12 with pandas 3.0,
numpy 2.3, scipy 1.16, h5py 3.14 and matplotlib 3.10.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads the inputs above | network, about 30 GB |
| `01_extract.py` | streams the raw counts of each file with h5py; per selected cell, the total count and the counts of 32 panel genes; gene-wide detection and CP10K for named groups (TSP12 10x cardiomyocytes in the current release; TSP12 10x cardiomyocytes, hepatocyte-like cells and endothelial cells in release 1; adult normal cardiomyocytes in Litviňuková and Kanemaru) | SLURM (`01_extract.sbatch`), 7 CPUs, 64 GB, about 10 minutes |
| `02_summarize.py` | per-donor and per-stage tables, the reference datasets, the release 1 checks (Smart-seq2, libraries, ambient test), GTEx calibration, the five targets | same job (under a minute) |
| `03_numbers.py` | collects the numbers shown on the page into `numbers.json` and evaluates the five failure checks | interactive |
| `04_fig1.py`, `05_fig2.py` | Figures 1 and 2 | interactive |

## Definitions

- Counts are `raw/X` (raw counts before ambient correction) when present, else `X`. A cell is positive for a gene
  with at least one count. CP10K: a cell's count divided by its total count, times 10,000; group values are means
  over cells. Intervals are Clopper-Pearson 95%.
- Cardiomyocytes: `cell_type` matching "cardiac muscle", "cardiomyocyte" or "cardiac myocyte". Donor-level values
  use donors with at least 50 cardiomyocytes.
- Reference datasets: primary data (`is_primary_data`), disease "normal", adult (18 years or more, or a decade stage
  from the third decade on), cardiomyocytes; Eraslan restricted to heart tissues.
- Each reference donor counts once. Litviňuková 2020 and Kanemaru 2023 are two releases of the Heart Cell Atlas and
  share 14 donors (same donor IDs; `person` in `reference_cm_by_donor.tsv`), so the 45 donor profiles with at least 50
  cardiomyocytes come from 31 donors. Donor counts use persons, each at its highest value; cardiomyocyte totals are
  reported per dataset and not pooled.
- Fetal control: whole-cell (`suspension_type` "cell") cardiomyocytes at post-fertilization week stages, 50 or more
  per stage.
- Troponin ratio: mean TNNI1 CP10K divided by mean TNNI3 CP10K over a donor's cardiomyocytes. Fetal cardiomyocytes
  express troponin I1 (*TNNI1*) and switch to troponin I3 (*TNNI3*) after birth.
- GTEx calibration (for each target): the 10 genes whose detection fraction in first-release TSP12 10x
  cardiomyocytes is nearest the target's and whose mean CP10K lies within 0.5 to 2 times the target's, among genes
  with a symbol (letters, digits and hyphens; Ensembl IDs used as names are excluded) present in GTEx; the bulk test is valid if at least 8 of them reach
  1 TPM in left ventricle or atrial appendage. `gtex_calibration_current.tsv` repeats the matching in the current
  release as a sensitivity check (there the *AFP* calibration fails, 5 of 10, because genes matched to *AFP*'s level
  in these cells are often absent from adult heart).
- Reichart et al. troponin comparison: primary cardiomyocytes only, by disease, donors with at least 50 cells, of
  all ages (6 of the 51 dilated cardiomyopathy donors are labeled infant, child, or adolescent, that is, under 19; `adult`
  column in the results table).
- Ambient test (release 1, 10x cells of TSP12): source genes are the 50 genes with the highest mean CP10K in the
  hepatocyte-like cells (free annotation "Hepatocyte", relabeled "native cell" in 2023) among genes detected in
  under 2% of adult normal cardiomyocytes of both Litviňuková and Kanemaru. For each gene, mean CP10K in
  cardiomyocytes and in endothelial cells is divided by the source level. Ambient RNA gives similar small ratios for
  all source genes in both cell types. The 15 transcripts of secreted liver and hepatoblast proteins marked in
  Figure 2B (`HEP` in `02_summarize.py`) are an exploratory, hand-chosen grouping. *AFP*, one of the five targets, is
  one of them (2.6% of its source level in cardiomyocytes), so its signal in TSP12 cardiomyocytes may be ambient.

## Controls

- Positive control for the donor rule: TSP12 itself in the current release (expected to stay at 30% or more).
- Positive control for detection: fetal whole-cell cardiomyocytes (9, 10 and 12 weeks), in which *CLDN6* RNA is
  detectable, and for the troponin ratio, the same fetal cells.
- Whole cells versus nuclei: Kanemaru whole-cell cardiomyocytes, because most reference datasets are single-nucleus
  and Tabula Sapiens heart is whole-cell.
- Bulk calibration: matched genes must reach 1 TPM in GTEx heart for a low *CLDN6* value to count.
- Ambient RNA: source-normalized ratios in cardiomyocytes and endothelium; plate-based Smart-seq2 cells, which have
  no shared droplet pool (cardiomyocytes, other cells, and the 49 hepatocyte-like cells counted separately); two 10x libraries captured separately (atria and ventricle).
- Adult heart disease: troponin ratio in dilated cardiomyopathy hearts (Reichart).
- Classic cancer-testis antigens (*MAGEA1*, *MAGEA4*, *MAGEC2*, *CTAG1B*, *CT83*, *PRAME*) as negative controls
  in TSP12 cardiomyocytes.

## Outputs

- `results/*.tsv`: per-donor tables (current release, reference datasets, Reichart by disease), fetal stages,
  release 1 summary, ambient source genes and summary, GTEx calibration, the five targets.
- `numbers.json`: every number shown on the page, and the outcome of five failure checks, each true when the claim
  fails it: `kill_K1_fires` (another current-release donor with 50 or more cardiomyocytes has 30% or more
  *CLDN6*-positive cardiomyocytes, or three such donors have 10% or more), `kill_K2_fires` (the same rule across
  the reference datasets), `kill_K3_fires` (GTEx *CLDN6* reaches 1 TPM in left ventricle or atrial appendage with a
  valid calibration), `kill_K4_fires` (the TSP12 troponin ratio is below 10 times the highest ratio among the other
  current-release donors and the Kanemaru donors), and `kill_K5_fires` (the *CLDN6* cardiomyocyte ratio of the
  ambient test is no higher than the highest ratio among the liver-class source genes).
- `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}`; the PNGs are copied to `site/assets/figures/one-donor-heart/`.
- `cited_numbers.tsv`, `refs.tsv`: numbers from papers or parameters, and the reference list.

## Limitations

- RNA only. No protein measurement of TSP12 heart exists, and the sample cannot be re-examined from public data.
- Contamination of the sample and the donor's own tissue cannot be told apart, because TSP12 gave only heart.
- Most reference cardiomyocytes are nuclei; the whole-cell comparison rests on the Kanemaru whole-cell subset.
- GTEx medians would not move for one unusual donor; they speak to adult heart in general.
- The ambient gene classes in Figure 2B are an exploratory, hand-chosen grouping.
