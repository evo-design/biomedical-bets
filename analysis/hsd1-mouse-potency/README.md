# hsd1-mouse-potency

**Hypothesis.** Within a medicinal chemistry series, inhibitor potency on mouse 11β-HSD1 tracks potency on the human
enzyme more loosely than mouse potency does for other targets (within-series SD of log10(mouse / human IC50) 0.598
against 0.375 in BindingDB; 0.575 against 0.463 in ChEMBL 37), more loosely than two human assays agree (0.332), so
series compressed into a narrow potency range (under 50-fold) can lose their rank order between the species.

## Inputs

| Input | Version | Source | Used for |
|---|---|---|---|
| BindingDB_All.zip | Zenodo record 14224599 (member BindingDB_All.tsv dated 2023-12-19; md5 92249877c504b531b473a747e4e96ff8) | https://zenodo.org/records/14224599 | within-paper human-rodent series |
| ChEMBL SQLite | release 37 | https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_37/ | re-analysis of human-mouse IC50 series; 11β-HSD1 assays |

`fetch_data.sh` downloads both into `data/hsd1-mouse-potency/` (existing files are kept; cached copies can be linked
with `BINDINGDB_LOCAL` and `CHEMBL_LOCAL`).

## Run order

```
bash analysis/hsd1-mouse-potency/run_all.sh all       # fetch (cached), SLURM step, numbers.json, figure
bash analysis/hsd1-mouse-potency/run_all.sh figures   # numbers.json and figure from results/
```

1. `01_extract.py` (SLURM, `01_extract.sbatch`, 2 CPUs, 24 GB, about 6 minutes): BindingDB slim table (single-chain
   human, mouse, and rat targets); ChEMBL 37 exact Ki and IC50 values for human, rat, and mouse single-protein
   targets as medians per parent compound, document, gene symbol, species, and type; all human (P28845) and mouse
   (P50172) 11β-HSD1 activities with assays and documents.
2. `02_analyze.py` (same job): BindingDB series (at least 12 compounds and 4 distinct values per species), scatter
   SD, Spearman ρ, ranges, best-case penalty; comparisons of 11β-HSD1 mouse IC50 series with other targets;
   narrow-range series (against all other series and against mouse IC50 series of other targets, and in ChEMBL); the
   example series; ChEMBL human-mouse IC50 series by target; overlap with BindingDB papers; within-human two-assay
   comparisons for 11β-HSD1 (also without the papers shared with the mouse-human set); assay descriptions of the
   discordant series.
3. `03_numbers.py`: `numbers.json`.
4. `04_fig1.py`: `figures/fig1.{pdf,png}`, copied to `site/assets/figures/hsd1-mouse-potency/`.

## Outputs (results/)

`bindingdb_panels.tsv`, `hsd_discordant_panels.tsv`, `example_panel.tsv`, `chembl_mouse_ic50_panels.tsv`,
`chembl_targets_ge4_panels.tsv`, `chembl_hsd_human_crossassay.tsv`, `discordant_assays.tsv`, `summary.json`.

## Controls and what fails

- Matched comparison: 11β-HSD1 mouse IC50 series against mouse IC50 series of other targets (and against all
  other-target series). Series-level tests treat series as independent, although several targets contribute more
  than one; counting each other target once (its median series) gives p = 0.003 (22 targets) and 0.0009 (56 targets).
- Assay-noise control: two human assays in the same paper (ChEMBL) scatter less (median 0.332).
- Re-analysis in ChEMBL 37 agrees, but 24 of 31 ChEMBL series share papers with BindingDB; the 7 others are
  inconclusive (median 0.514, p = 0.27). 11β-HSD1 ranks second of 8 targets with at least 4 series (not unique).
- The rate of discordant series (ρ < 0.10) is not above other targets (3 of 26 against 8 of 168, p = 0.17).
- Of the three discordant series, one compares human liver microsomes with mouse enzyme in HEK293 cells, and one
  comes from a program that co-optimized human and murine potency.
