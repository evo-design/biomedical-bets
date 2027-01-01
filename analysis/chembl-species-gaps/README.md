# chembl-species-gaps

**Bet.** Apparent differences in compound potency between human proteins and their mouse or rat orthologs, as mined
from ChEMBL, may largely follow which species a paper tested on more compounds, consistent with papers passing only
their most potent compounds on to the second species. In ChEMBL 37, the median same-paper gap is +0.27 log units
(human more potent) in 1,641 papers that tested more compounds on human targets and -0.11 in 401 papers that tested
more on rodent targets; compounds sent on to the second species were a median 0.56 log units more potent on the first
(848 of 1,066 paper-target pairs positive); and in papers that tested the same compounds on both species, the typical
target-level gap is 0.00 (mouse) and +0.10 (rat). Some large gaps are real: 17 of 18 tenfold target-level gaps favor
human, and signed gaps replicate between periods.

## Inputs

| Input | Version / accession | Source | Used by |
|---|---|---|---|
| ChEMBL SQLite database | release 37 (`chembl_37_sqlite.tar.gz`) | https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_37/ | 01 |

`fetch_data.sh` downloads and unpacks the database into `$BB_DATA/chembl-species-gaps/chembl/` (default
`data/chembl-species-gaps/chembl/`; about 5 GB to download, 30 GB unpacked), or links a local copy given in
`CHEMBL_LOCAL`, and keeps an existing file.

## Run order

```
bash analysis/chembl-species-gaps/run_all.sh all       # fetch (cached), steps 01-02 in one SLURM job, numbers, figure
bash analysis/chembl-species-gaps/run_all.sh figures   # 03 and 04 only
```

| Step | What it does | Resources |
|---|---|---|
| `01_extract.py` | human, mouse, and rat single-protein targets, all their activities with a pChEMBL value, and their activities reported only as a bound ('>', '>=', '<', '<='), as parquet files under `$BB_DATA/chembl-species-gaps/extract/` | 1 CPU, about 10 GB, under 1 min |
| `02_analysis.py` | ortholog pairs, same-paper gaps, tenfold target-level scan and human-human nulls, period replication, testing order, balanced papers, selection check | 1 CPU, about 10 GB, about 2 min |
| `03_numbers.py` | `numbers.json` from `results/analysis.json` | seconds |
| `04_fig1.py` | `figures/fig1.{pdf,png}`, copied to `site/assets/figures/chembl-species-gaps/` | seconds |

Python: pandas, pyarrow, numpy, scipy, statsmodels, biopython, matplotlib (set `BB_PYTHON`).

## Outputs

- `results/pairs.tsv` (ortholog pairs), `results/species_targets.tsv` and `results/null_<name>.tsv` (target-level
  tables), `results/replication_species.tsv`
- `results/doc_level.tsv`, `results/pairdoc_table.tsv` (testing order), `results/target_medians.tsv` (all and
  balanced papers), `results/selection.tsv` (selection check)
- `results/analysis.json`, `numbers.json`, `figures/fig1.png`

## Method notes

- **Activities.** Relation '=', no data-validity flag (or 'Manually validated'), standard type other than 'Potency',
  binding or functional assays, confidence score 9, not a potential duplicate, no variant protein; parent compounds
  from the molecule hierarchy.
- **Ortholog pairs.** A mouse or rat single-protein target that shares a ChEMBL gene-symbol synonym with a human target,
  with global identity of at least 0.5 (BLOSUM62, gap open -10, extend -0.5; identical residues over human length):
  739 mouse and 678 rat pairs.
- **Gap.** Human minus rodent median pChEMBL for one parent compound in one paper and standard type (log units;
  positive = more potent at human). The tenfold scan also requires the same assay type and BAO format.
- **Papers.** A paper is a ChEMBL document: in the testing-order comparison, 2,274 of 2,364 are journal articles, 65
  patents, and 25 deposited data sets (`doc_types` in `numbers.json`).
- **Testing order (exploratory).** A paper is human-major if it tested more distinct compounds on its human targets (of the pairs)
  than on its rodent targets, rodent-major if the reverse. Paper-level gap = median compound gap; the paper-target
  version counts compounds on each target pair. One-sided Mann-Whitney tests.
- **Selection check.** In each paper-target pair with a main species, median main-species pChEMBL of compounds also
  tested on the second species minus that of compounds not tested (at least two of each); main-species pChEMBL is
  pooled over standard types within the paper. Sign test across pairs, and across papers using each paper's median
  difference (pairs from one paper share compounds).
- **Censored values.** Values reported only as a bound have no pChEMBL, so the main analyses treat a compound measured
  only that way on a target as untested there. A check (same activity filters) counts such records as tests: the
  selection check with these compounds moved to the tested group, and the paper-level testing order with them added
  to each paper's compound counts (`censored` in `results/analysis.json`).
- **Balanced papers.** The human and rodent targets were tested on identical compound sets in that paper (over all
  standard types); papers are counted if they contribute to a target that passes the three-compound rule;
  target-level medians are taken over all compound-paper gaps of a human target (a compound in several papers counts
  once per paper) and use targets with at least three compounds; sign tests.
- **Hit direction.** The share of tenfold hits favoring human is tested against the share of eligible pairs with a
  nonzero median gap that favor human (one-sided binomial), over target pairs and over distinct human targets (a human
  target with hits in both mouse and rat counts once).
- **Tenfold scan.** Target pairs with at least five compounds and two papers, |median gap| of at least 1 log unit,
  Benjamini-Hochberg q below 0.05 (Wilcoxon), and at least two papers with a same-sign paper median of at least 0.5.
  Human-human nulls apply the same rule to two assays of one human target in one paper: first two assays per compound
  by identifier with random orientation (seed 1); one random assay pair per paper, target, standard type, assay type, and format (seed 253); and the
  latter restricted to pairs with the same cell type and description word-set Jaccard of at least 0.8 (digits are
  removed before comparing). A cross-paper null applies the same rule to one compound's values on one human target
  in two different papers (same standard type, assay type, and format; the first two papers by identifier, random
  orientation per paper pair, seed 7), with the paper pair as the unit of the agreement rule (`results/null_xpaper.tsv`).
- **Period replication.** Signed target-level medians (at least three compounds) in papers up to 2010 against papers
  from 2011 on (Spearman); for the human-human null, absolute medians.
