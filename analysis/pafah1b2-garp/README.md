# PAFAH1B2 loss as a suppressor of GARP deficiency (pafah1b2-garp)

GARP (VPS51, VPS52, VPS53, VPS54) tethers vesicles returning from endosomes at the trans-Golgi network; its loss causes
childhood neurodegeneration (VPS53, VPS51) and motor neuron disease in the wobbler (Vps54) mouse. This analysis re-reads
the public HAP1 genetic-interaction screens of Billmann et al. 2026 (Cell), in which 222 query genes were knocked out one
at a time and each knockout line was screened with a genome-wide CRISPR library, scoring for every second gene whether
the double mutant grew better or worse than expected (qGI score). Knockout of *PAFAH1B2*, a catalytic subunit of the
phospholipase PAFAH Ib, scores qGI +1.72 with *VPS52* loss (FDR 7.6e-10; 12th of 17,718 genes), is positive in all five
*VPS52* screens, and brings the double mutant to about wild-type growth (suppression score 1.04). With *VPS54* the effect
is partial (qGI +0.524; score 0.28). *PAFAH1B2* has no other interaction at FDR < 0.05 in the 222 screens. Across the 72 replicate screens of non-GARP queries that Data S4 holds outside the 222, it has one
(*FASN*, 1 of 4 screens in minimal medium, qGI +0.457, FDR 0.032). The paper's
text and figures do not mention it. The web page text is `content/bets/pafah1b2-garp.json`.

## Inputs

All inputs are public and open access. `fetch_data.sh` downloads them; run it from the repository root
(`CHECK_ONLY=1` only checks that each URL answers). Locations follow `shared/paths.py`: `DATA` defaults to `data/`,
`PUBLIC` to `data/public/`, and `DL` below means `DATA/pafah1b2-garp/dl/`.

| Input | Version used | Location |
|---|---|---|
| BioGRID ORCS screens of Billmann et al. 2026 (PubMed 42049019): the release index and the 222 query-knockout screens (IDs 2695 and 2698-2918) | release 2.0.19 | `PUBLIC/data/biogrid_orcs/screens/` |
| Billmann et al. 2026 Data S1 (query screens), S4 (qGI scores, FDRs, log2 fold changes of all screens and wild-type screens), S5 (VPS52 replicate consensus), S17 (single-mutant fitness and suppression scores) | authors' supplement site (mirror of Mendeley Data bpcpfns6vb.1); sha256 in `fetch_data.sh` (a mismatch stops the download step) | `DL/billmann/` |
| DepMap Chronos CRISPR gene effects | DepMap Public 24Q4 (figshare 27993248) | `PUBLIC/data/depmap_24q4/` |

## Run order

`bash analysis/pafah1b2-garp/run_all.sh all` runs everything (downloads are cached; the SLURM step is submitted with
`sbatch --wait`). `bash analysis/pafah1b2-garp/run_all.sh figures` rebuilds only `numbers.json` and the figures from
`results/`. `python3 tools/check_repro.py pafah1b2-garp` deletes the outputs, re-runs the pipeline, and checks that
`numbers.json` and both figures come out identical.

Set `BB_PYTHON` to choose the Python interpreter (default `python3`). The partition named in the `.sbatch` file belongs
to our cluster. The analysis used Python 3.12 with pandas 3.0, numpy 2.3, scipy 1.16, matplotlib 3.10, openpyxl 3.1, and
pyarrow 21.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads the inputs above | network, about 1.6 GB |
| `01_extract.py` | converts the 222 ORCS screens into one long table and streams the four wide matrices of Data S4 and the tables of Data S1, S5, and S17 into `DATA/pafah1b2-garp/extract/` | SLURM (`01_compute.sbatch`, with step 02), 2 CPUs, 24 GB requested, about 2 minutes |
| `02_analysis.py` | all analyses: PAFAH1B2 across the 222 screens, ranks, hit counts, paralog and trans-Golgi controls, the specificity background, the mapping of every ORCS screen to its Data S4 column, the five VPS52 screens, PAFAH1B2 in the replicate screens outside the 222, double-mutant fitness and suppression scores, the positive control with the suppressors the paper names, the slow-growth check, lipid genes, and DepMap co-dependency | same job, about 5 minutes, under 2 GB |
| `03_numbers.py` | merges `results/numbers_02.json` into `numbers.json` and adds derived values | interactive |
| `04_fig1.py`, `05_fig2.py` | Figures 1 and 2 | interactive |

Definitions (from the source paper): standard interaction, qGI > 0.3 or < −0.3 with FDR < 0.1; double-mutant fitness
DMF = SMF(library) + SMF(query) + qGI; suppression score S = (DMF − SMFmin)/|SMFmin| when SMFmin < −0.9 and SMFmin < DMF,
else 0, with S > 0.5 called suppression. Single-mutant fitness (SMF) values are the authors' (Data S17): they are not a
plain mean of the deposited wild-type log2 fold changes, so we do not recompute them. Significant interactions across
screens are counted at FDR < 0.05. Six gene symbols listed twice in every ORCS screen are averaged (17,718 genes).

## Outputs

- `numbers.json`: every number quoted in the web text, keyed by the script that produced it.
- `results/`: `pafah1b2_profile.tsv` (PAFAH1B2 qGI, FDR, and query fitness in all 222 screens, with the matching Data S4
  column), `orcs_controls.tsv` (PAFAH1B2, paralogs, and lipid genes with VPS52 and VPS54; PAFAH1B2 with RIC1, RGP1,
  ARL1), `garp_screens_s4.tsv` (selected genes in the five VPS52 screens and the VPS54 screen: qGI, FDR, log2 fold change,
  rank, DMF, suppression score), `vps52_screen_ranked.tsv` (all genes in the main VPS52 screen with their number of
  significant non-GARP interactions), `strong_vps52_suppressors.tsv` (the 82 genes with qGI ≥ 1 and FDR < 0.05),
  `named_suppressors.tsv` (the suppressors the source paper shows for VPS52 and VPS54), `depmap_codependency.tsv`.
- Figures: `figures/fig1.{pdf,png}` and `figures/fig2.{pdf,png}`, copied to `site/assets/figures/pafah1b2-garp/`.

## Controls

- Data integrity: each of the 222 ORCS screens matches one Data S4 column exactly (maximum absolute difference 0), and
  the 222 are the authors' non-redundant set; our suppression scores reproduce all 41,881 rows of Data S17, and the
  table holds 1,843 pairs above 0.5, the number the paper reports.
- Positive control: 12 of the 13 suppressors the paper shows for VPS52 (cholesterol synthesis, PITPNB, DEGS1, CERK,
  ORMDL1) are positive at FDR < 0.05 and 12 score above 0.5; all 7 shown for VPS54 are positive and 6 score above 0.5.
- Replication: the five VPS52 screens (same clone) and the authors' Bayesian consensus (positive probability 1.0).
- Raw growth: PAFAH1B2 log2 fold change within VPS52-null cultures (+0.76 to +1.45) against wild-type cultures (−0.59 to
  +0.13 over 18 rich-medium screens).
- Negative controls: the paralog PAFAH1B3 and LIS1 (PAFAH1B1) with VPS52; PAFAH1B2 with three other trans-Golgi queries
  (RIC1, RGP1, ARL1).
- Generic slow-growth artefact: PAFAH1B2 qGI against query fitness across the 220 non-GARP screens (Spearman
  ρ = −0.003), and its maximum among the 49 non-GARP queries at least as sick as VPS54 (0.402).
- Specificity background: of 82 strong VPS52 suppressors, 73 interact in at least one non-GARP screen; PAFAH1B2 has the
  highest score of the nine that do not.

## What did not hold up or stays open

- The VPS54 interaction is significant but partial (suppression score 0.28, below the 0.5 cut-off and below all seven
  VPS54 suppressors the paper names). There is a single VPS54 screen.
- The five VPS52 screens used one knockout clone in one laboratory; the VPS52 screen is the most interaction-rich of the
  222 (1,637 standard interactions against a median of 342).
- Knockout of serine palmitoyltransferase (SPTLC1, SPTLC2), the target of myriocin, which rescues GARP-deficient cells
  and wobbler mice, is strongly synthetic sick with GARP loss in these screens: HAP1 growth interactions need not
  predict rescue in disease.
- The phosphatidylethanolamine (positive) versus phosphatidylcholine (negative) pattern with VPS52 is an exploratory
  observation and is absent with VPS54; it is reported as a lead.
- DepMap shows no co-dependency of PAFAH1B2 with GARP genes (|r| ≤ 0.055). Of the 11 genes ranked above PAFAH1B2 in
  the main VPS52 screen (the DepMap comparators), 5 (AP1M1, PITPNB, ARF1, TBC1D23, and MSMO1) correlate with at least
  one GARP gene at r = 0.15 to 0.22, and the other 6, including SQLE, do not (|r| ≤ 0.083). The analysis is
  exploratory and weak either way.
- VPS51, VPS53, and VPS50 were not screened. No neuronal or animal data exist.
