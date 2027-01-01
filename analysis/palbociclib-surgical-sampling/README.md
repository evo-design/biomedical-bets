# Late NF-κB pathway RNA rises in palbociclib-treated breast tumors may partly reflect surgical sampling

In the NeoPalAna trial (GEO GSE93204), breast tumors were biopsied at baseline, after four weeks of anastrozole (C1D1),
and after two weeks of added palbociclib (C1D15), and sampled again at surgery. The Hallmark TNF-α/NF-κB score rises
clearly only in the surgical sample. This analysis asks whether that rise looks like what surgical sampling does to untreated
tumors or like what palbociclib does to breast cancer cells, and finds that

- in POETIC (GSE105777), the TNF-α/NF-κB score rose between diagnostic core and core at surgery as much in 56 untreated
  patients as in 157 patients given an aromatase inhibitor for two weeks (difference +0.0105, bootstrap 95% interval
  -0.043 to 0.064, Mann-Whitney P 0.85), while the E2F score separated the arms (-0.198, P 8.0e-12);
- in the Edinburgh core-versus-excision series (GSE76728) it rose in 28 of 37 untreated tumors;
- in NeoPalAna it changed little between biopsies on palbociclib (+0.051, P 0.29) and rose at surgery in 13 of 15 patients
  (+0.381, P 3.1e-4);
- over 125 pathway genes, the NeoPalAna surgical change correlates with untreated POETIC (Spearman 0.566) and
  Edinburgh (0.425) changes and barely with MCF7 cells after 21 days of palbociclib (GSE295260; 0.096);
- in standard deviations of the earlier sample, the NeoPalAna rise (1.91) is 2.6 to 4.3 times the untreated effect
  (0.75 POETIC, 0.44 Edinburgh), so a drug or handling contribution is not excluded.

## Inputs

| File | Source | Version |
|---|---|---|
| `GSE105777_series_matrix.txt.gz` | GEO (POETIC, Illumina HT-12, GPL10558) | sha256 5b8c839a...; pulled 2026-12-25 |
| `GSE76728_series_matrix.txt.gz` | GEO (Edinburgh core and excision, GPL10558) | sha256 d038aabb... |
| `GSE93204_series_matrix.txt.gz` | GEO (NeoPalAna, Agilent GPL6480) | sha256 158c0789... |
| `GPL10558.annot.gz`, `GPL6480.annot.gz` | GEO platform annotation files | sha256 c914fdbe..., aacec81b... |
| 12 MCF7 STAR gene count files (`*_ReadsPerGene.out.tab.gz`) | GEO GSE295260 supplementary files, named in its `filelist.txt` | sha256 of each in 01_scores.py |
| `h.all.v2025.1.Hs.symbols.gmt` | MSigDB hallmark collection v2025.1 | sha256 f22066af... |
| `hgnc_complete_set_2026-12-04.txt` | HGNC complete set, dated monthly archive of 2026-12-04 | sha256 e6f1e245... |

`fetch_data.sh` downloads every file into `${BB_DATA:-data}/palbociclib-surgical-sampling/` and keeps existing copies.
`01_scores.py` checks the SHA-256 of each input before computing.

## Run order (repository root)

```
bash analysis/palbociclib-surgical-sampling/run_all.sh all       # fetch (cached), 01, 02, 03; about 3 minutes, < 1 GB
bash analysis/palbociclib-surgical-sampling/run_all.sh figures   # 02_numbers.py and 03_figures.py only
```

1. `01_scores.py`: collapses probes to genes by the median, keeps hallmark genes measured in every sample of a series,
   scores each sample as the mean of the TNF-α/NF-κB or E2F genes (also a fixed list of 28 immediate-early genes, IL6
   and IL1B, and the pathway genes outside the immediate-early and 14 secreted-factor lists), forms within-patient
   pairs (POETIC baseline to surgery per arm; Edinburgh core to excision; NeoPalAna baseline to C1D1, C1D1 to C1D15,
   C1D15 to surgery), and computes paired changes, Wilcoxon signed-rank P values, Mann-Whitney P and bootstrap interval
   for the POETIC arm difference, standardized changes (mean change / SD of earlier-sample score, patient bootstrap,
   2,000 resamples, seed 263), the MCF7 log2(1 + CPM) profiles (Ensembl genes mapped to symbols through HGNC), and
   gene-level Spearman correlations of the NeoPalAna surgical change with six reference profiles over the 125 genes
   present in all of them (and over the 100 left after removing immediate-early and secreted genes), with a
   patient-resampling bootstrap of the POETIC-minus-MCF7 difference. Writes `results/*.tsv`.
2. `02_numbers.py`: writes `numbers.json`, every value the page shows.
3. `03_figures.py`: Figure 1 (sampling designs; POETIC TNF and E2F changes by arm; NeoPalAna trajectories;
   standardized changes) and Figure 2 (gene-level scatters and correlation summary), saved to `figures/` and copied
   to `site/assets/figures/palbociclib-surgical-sampling/`.

`refs.tsv` lists the references (checked with `python3 shared/bibcheck.py`), and `cited_numbers.tsv` traces numbers
on the page that come from cited papers or are parameters and identifiers (checked with `python3
tools/check_numbers.py palbociclib-surgical-sampling`).

## Notes

- NeoPalAna scores use the 84 TNF-α/NF-κB genes (83 E2F) measured in every array of GSE93204. Scores built on genes
  complete within each contrast instead give a slightly larger standardized surgical change; the conclusion does
  not depend on the choice.
- The standardized changes and the analysis with immediate-early and secreted genes removed are exploratory.
- POETIC gave an aromatase inhibitor, not palbociclib; it measures the sampling effect only.
