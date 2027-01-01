# fignl1-nbn-mouse

Mouse cancer cells may need *FIGNL1* and *NBN* far more than human cancer cells do, so mouse models of their loss
could mislead. This folder places mouse and human CRISPR knockout screens on a common Achilles-control scale, tests
*FIGNL1*, *NBN*, *RAD50*, *MRE11*, RNase H subunits, and Ku (*XRCC5*) on platform-matched TKO/BAGEL screens, checks
five human CRISPR platforms and 3D organoids, and evaluates six independent mouse screens beyond the Lawson mTKO
collection.

## Inputs (all public; `fetch_data.sh` downloads them into `data/fignl1-nbn-mouse/`)

| Input | Source | Used for |
|---|---|---|
| DepMap Public 24Q4 | figshare 27993248 | Chronos gene effect, dependency probability, model lineages, *TP53* mutation matrices, Achilles control genes, Cas12a Humagne 2D guide map and LFCs |
| DepMap Public 26Q1 Chronos | figshare 31660582 | Calibrated Chronos gene effects across 1,208 human models |
| DepMap NextGen 2026 | figshare 29472362 | Organoid-versus-2D gene dependency comparison (94 organoids vs 433 adherent models) |
| Sanger Project Score | cog.sanger.ac.uk (`essentiality_matrices.zip`; MD5 of `02a_BayesianFactors.tsv` checked) | BAGEL Bayes factors for 325 human cancer lines |
| BioGRID ORCS 2.0.19 | downloads.thebiogrid.org (mouse and human archives) | 6 mouse mTKO cancer lines (1259–1270), 6 independent mouse lines (81–84, 345, 578–579, 1483, 2477, 2488), and 28 human TKO/BAGEL screens (24 unique lines) |
| MGI homology classes | informatics.jax.org (`HOM_MouseHumanSequence.rpt`, release of December 21, 2026; MD5 checked) | 18,781 one-to-one human-mouse ortholog pairs |

## Run

`fetch_data.sh` checks the MD5 of the Sanger Bayes factor table and of the MGI report. MGI replaces the report in place
with each release; if the download no longer matches the December 21, 2026 release, the script stops (set
`ALLOW_NEW_MGI=1` to continue with a newer release, which may change the ortholog counts and ranks).

    bash analysis/fignl1-nbn-mouse/run_all.sh all       # cached inputs, screen scaling (~1 min), numbers, figure
    bash analysis/fignl1-nbn-mouse/run_all.sh figures   # numbers.json and figure from existing results/

Scripts: `01_screens.py` extracts required BioGRID ORCS screens, maps orthologs, scales every screen, and writes
sorted tables into `results/`; `02_numbers.py` writes `numbers.json`; `03_figures.py` writes `figures/fig1.{pdf,png}`
and copies `fig1.png` to `site/assets/figures/fignl1-nbn-mouse/`.

## Definitions

- **Scaled score**: per screen or line, `(score - median(REF-N)) / (median(REF-E) - median(REF-N))`, where `REF-E`
  and `REF-N` are the DepMap Achilles common-essential and nonessential control gene sets (mapped one to one to mouse
  Entrez IDs via MGI). A score of 0 marks a typical nonessential gene, 1 marks a typical common-essential gene, and
  0.5 or above defines dependency.
- **Platform-matched TKO/BAGEL comparison**: last time points of the 6 Lawson mTKO mouse lines (with the two-time-point
  mean reported as a sensitivity check) compared with 24 unique human TKO lines using two-sided Fisher's exact tests at
  0.5. Five HEK293-derived screens (four HEK293A screens from Feng et al. 2022 and one HEK293-ACE2-TMPRSS2 screen from
  Chan et al. 2023) are collapsed by median into one HEK293 line; RPE1 and HEK293 form the two-line non-cancer group.
- **Controls**: *XRCC5* and *AFG3L2* serve as opposite-direction human-biased controls on the identical TKO screens
  (the other Ku subunit, *XRCC6*, depletes both species alike);
  *RNASEH2A* and *RNASEH1* serve as library-confounded controls whose apparent DepMap-versus-mTKO gap vanishes on
  platform-matched TKO screens; for *RNASEH2B* and *RNASEH2C* the gap narrows (10 of 24 human lines vs 5 of 6 mouse,
  p = 0.17) but their median gaps (+0.51 and +0.55) are as large as that of *NBN* (+0.49).
- **Humagne**: 61 Cas12a screens of 40 cell lines (screen ID SC-xxxxxx = model ACH-xxxxxx); construct scores are
  scaled per screen, and replicates and time points of a line are combined by median (`humagne2d_per_line.tsv`).
- **Human TKO screen quality** (`human_tko_qc.tsv`): 5.0% to 24.6% of nonessential control genes reach 0.5 in the 12
  glioblastoma stem-cell screens, against 0.3% to 9.9% in the other 16 screens.

## Outputs (`results/`)

`depmap24q4_summary.tsv`, `depmap24q4_neg_chronos.tsv`, `depmap26q1_calibrated.tsv`, `sanger_summary.tsv`,
`humagne2d_summary.tsv`, `humagne2d_per_screen.tsv`, `humagne2d_per_line.tsv`, `nextgen_organoids_vs_2d.tsv`, `mouse_scaled_scores.tsv`,
`mouse_screen_qc.tsv`, `mouse_lawson_last.tsv`, `mouse_lawson_mean2tp.tsv`, `mouse_independent_lines.tsv`,
`human_tko_screens.tsv`, `human_tko_lines.tsv`, `human_tko_qc.tsv`, `tko_mouse_vs_human.tsv`,
`tko_genomewide_medians.tsv`, `orthology_summary.tsv`.

## Limitations and negative controls

- Mouse cancer evidence relies heavily on six lines screened in one laboratory (Lawson et al. 2020); YUMM1.7 mouse
  melanoma (CRISPR-StAR) tolerates *Fignl1* (0.13) and *Nbn* (0.39) loss.
- Independent mouse screens support *Fignl1* (5 of 6 cell types at or above 0.5) more than *Nbn* (3 of 6).
- *RAD50* and *MRE11* show large human library jumps in Cas12a Humagne (35.0% and 40.0% of lines) and NextGen 3D
  organoids; *NBN* also shifts in organoids (FDR 2.2e-8), though modestly.
- The apparent *RNASEH2A* species gap does not survive platform-matched TKO testing (15 of 24 human vs 5 of 6 mouse,
  p = 0.63); *RNASEH2B* and *RNASEH2C* keep median gaps as large as that of *NBN*.
- FIGNL1's partner *FIRRM* does not mirror *FIGNL1*: 1 of 6 mouse mTKO lines (median 0.47) against 2 of 24 human TKO
  lines (p = 0.50), and 24 of 40 Humagne lines (60.0%) call human *FIRRM* a dependency.
