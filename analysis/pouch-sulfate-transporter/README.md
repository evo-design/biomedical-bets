# pouch-sulfate-transporter

**Hypothesis.** In ileal pouches without inflammation, RNA of the sodium–sulfate cotransporter gene *SLC13A1* (NaS1)
may fall far more than RNA of the ileal bile-acid transporter gene *SLC10A2* (ASBT), compared with the prepouch ileum
of the same person. The evidence is RNA only; the consequence to test is reduced sulfate absorption in the pouch.

## Inputs (all public, fetched by `fetch_data.sh` into `${BB_DATA:-data}/pouch-sulfate-transporter/`)
| Input | Version / file | Used for |
|---|---|---|
| GEO GSE65270 | series matrix (Affymetrix HuGene 1.0 ST, GPL6244; deposited log2 values), downloaded 25 Dec 2026 | paired pouch and prepouch biopsies, 68 people; diagnosis and batch |
| GPL6244 annotation | `GPL6244.annot.gz` from GEO | transcript cluster to gene symbol; unannotated clusters as background |
| GEO GSE81266 | series matrix and `GSE81266_Pouch.combat.txt.gz` (released ComBat log2 matrix) | RNA sequencing replication, 18 UC and 2 FAP patients |
| GEO GSE75214 | series matrix (GPL6244) | 11 control ileum and 11 control colon biopsies: healthy ileum-minus-colon differences |
| GEO GSE242086 | series matrix and `GSE242086_RAW.tar` (per-sample 10x matrices) | single-cell pouch and prepouch, 6 donors without pouchitis |
| GEO GSE246987 | series matrix and `GSE246987_RAW.tar` (per-sample files; only the RNA matrices are read) | single-cell pouch and ileum, 5 controls and 6 with Crohn's-like disease |
| GTEx v8 | `GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz` | tissue medians for context |
| Wieck et al. 2017 | PMC5403975 full text (NCBI E-utilities), Table 3 | genes changed in diverted (unfed) ileum, exploratory comparison |

GSE246987's merged matrix (`GSE246987_counts.txt.gz`) is not used: its block labelled pouch_cdp_1 repeats participant
cdp_1's ileum block (see the pouch-ileum-copy analysis in this repository). The per-sample RNA libraries are distinct,
so cdp_1 is kept; the results without cdp_1 are in `results/n02.json` (`without_cdp_1`).

## Run order
From the repository root: `bash analysis/pouch-sulfate-transporter/run_all.sh all` (or `figures` to redo only
`numbers.json` and the figures from existing `results/`).
1. `fetch_data.sh`: downloads (about 2.7 GB, almost all the two single-cell archives; cached).
2. `01_bulk.py` (SLURM, about 2 minutes, 1 GB): GSE65270 paired changes, subsets, fixed-effects models, background,
   transcriptome-wide ranks; GSE75214 ileum-minus-colon differences, share of the difference lost, ranks among
   ileum-enriched genes; GSE81266 paired changes; GTEx medians; exploratory comparison with genes that rise in unfed ileum.
3. `02_singlecell.py` (same SLURM job, 4 CPUs, under 16 GB, a few minutes): pseudobulk of absorptive epithelial cells
   per sample in GSE242086 and GSE246987.
4. `03_numbers.py`: merges `results/n01.json` and `results/n02.json` into `numbers.json` with derived values.
5. `04_fig1.py`, `05_fig2.py`: figures (`figures/fig1.*`, `figures/fig2.*`, copied to `site/assets/figures/pouch-sulfate-transporter/`).

`run_step.sbatch` runs steps 2 and 3 in one job (`--partition=cpu,cpu_preemptible`; change the partition for another
cluster). Python 3 with numpy, pandas, scipy, statsmodels and matplotlib (`BB_PYTHON`).

## Definitions
- Change: pouch minus prepouch ileum log2 value per person (GSE65270: one biopsy per site; GSE81266: replicate
  libraries averaged, per visit, then averaged over visits per patient).
- Relative change: change in *SLC13A1* minus change in *SLC10A2*.
- Uninflamed pouches: diagnosis FAP or NP (UC without pouchitis); inflamed: AP, CP, CDL (acute pouchitis, chronic
  pouchitis, Crohn's-like disease of the pouch).
- Share of range lost: minus the mean change divided by the healthy ileum-minus-colon difference (GSE75214 controls).
  Primary threshold for the *SLC13A1*/*SLC10A2* ratio: 1.5 (all pairs). 95% intervals for the ratio come from 10,000
  resamplings of people (`03_numbers.py`, seed 2026), with the control differences held fixed.
- Single cell: absorptive epithelial cells have at least 2 of *EPCAM*, *KRT8*, *KRT18*, *KRT19*, *CDH1*, *CDH17* and at
  least 2 of *SI*, *ALPI*, *ANPEP*, *VIL1*, *DPP4*, *SLC5A1* detected, and no *PTPRC* count; donors need at least
  100 such cells per sample; relative change = log2((*SLC13A1* + 0.5)/(*SLC10A2* + 0.5)), pouch minus prepouch.

## Outputs
- `results/gse65270_pairs.tsv`, `results/gse81266_pairs.tsv`, `results/gse81266_visits.tsv`: per-person (per-visit) changes.
- `results/ileum_enriched.tsv`: 488 ileum-enriched genes with ileum-minus-colon difference, mean changes and ranks.
- `results/p1_fraction.tsv`: share of the ileum-minus-colon difference lost by subset.
- `results/sc_samples.tsv`, `results/sc_donors.tsv`: single-cell pseudobulk per sample and per donor.
- `numbers.json`: every number on the page; `cited_numbers.tsv`: numbers from papers, parameters and identifiers.

## Controls and what fails
- Batch: person and batch fixed effects leave the relative change at −0.904 (P = 2.2 × 10⁻⁸). The 18 same-batch
  pairs show a smaller effect (−0.43, interval including zero); 9 of them are Crohn's-like pouches.
- Proportional shift toward colon: the primary ratio over all pairs is 1.49 against a threshold of 1.5, a
  narrow miss (95% interval 1.23 to 1.93). Uninflamed pouches give 4.41 (lower limit 2.3; the upper limit is unstable because *SLC10A2*
  barely falls) and inflamed 1.09 (0.93 to 1.29) (exploratory split).
- Enterocyte content: relative to *VIL1*, *SLC13A1* falls 1.31 log2 units in uninflamed pouches and *SLC10A2* 0.07.
- Background: *SLC13A1* prepouch median 11.2 log2 against 5.9 for unannotated clusters.
- Single cell: GSE246987 participant cdp_1 reverses (*SLC10A2* also lost), cdp_6 has almost no counts, ctrl_2 has
  too few absorptive cells.
- The FAP result rests on GSE65270 alone; GSE81266's two FAP patients split.
