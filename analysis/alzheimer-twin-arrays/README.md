# Alzheimer validations on copies of the training arrays (alzheimer-twin-arrays)

GSE33000 (624 prefrontal cortex microarrays) and GSE44770 (230 prefrontal cortex microarrays) are two public Gene
Expression Omnibus (GEO) series from one brain collection, deposited for two different studies. Both records note that
227 samples are reused in the other. Many Alzheimer's disease biomarker papers select genes or train a classifier on
GSE33000 and then report an "external" or "independent" validation on GSE44770. This analysis checks, from today's
GEO files, that 227 of the 230 GSE44770 arrays are identical copies of GSE33000 arrays; checks against today's full
texts how 28 papers used the two series; shows that a validation of this design passes signatures chosen on random
labels; and refits four published gene lists without the copies to see how much of their accuracy remains. The bet is
that more than ten published external validations may be re-tests on copies of the training data. The signals are
mostly real; the claim is that the validations are not independent evidence. A follow-up checks the value
orientation of a systemic sclerosis skin series (GSE76885) against its raw scanner files. The web page text is
`content/bets/alzheimer-twin-arrays.json`.

## Inputs

All inputs are public and open access. `fetch_data.sh` downloads them (run it from the repository root;
`CHECK_ONLY=1` only checks that each URL answers). `DL` below means `DATA/alzheimer-twin-arrays/` (`shared/paths.py`).
GEO series matrices are not versioned; the dates below are the record dates written into `results/geo_records.tsv` and
`results/ssc_summary.json` by the pipeline.

| Input | Version used | Location |
|---|---|---|
| GEO series matrix GSE33000 (624 arrays, GPL4372) | downloaded 24 December 2026; record last updated 11 November 2026 | `DL/geo/` |
| GEO series matrix GSE44770 (230 arrays, GPL4372) | downloaded 24 December 2026; record last updated 11 November 2026 | `DL/geo/` |
| GPL4372 and GPL6480 annotation files (`.annot.gz`) | downloaded 24 December 2026 | `DL/geo/` |
| GEO series matrix GSE76885 (194 two-colour skin arrays, GPL6480) | downloaded 24 December 2026; record last updated 16 October 2026 | `DL/geo/` |
| GSE76885 sample record GSM2039774 (full text, holds the VALUE definition) and 13 raw scanner files (12 GenePix `.gpr`, 1 Stanford Microarray Database export) | downloaded 24 December 2026 | `DL/gse76885/` |
| PubMed Central full-text XML (NCBI efetch) of the 26 PMC papers in `propagation_curated.tsv`; Europe PMC records of the 3 papers without PMC full text | downloaded 24-25 December 2026 | `DL/papers/` |
| Europe PMC search for "GSE44770" (all records) | run 24 December 2026 | `DL/epmc/` |

Curated inputs kept in this folder:

- `propagation_curated.tsv`: the reading record. Each paper that names GSE44770 and uses it together with GSE33000,
  with its DOI, a class (A, B, C or aware; defined in `02_papers.py`), whether a category-A paper states its GSE33000
  training outright or it follows from the methods, and verbatim passages that support the class. The papers were
  found by a full-text search of Europe PMC for "GSE44770" (78 records, 72 with PMC full text) and read and classed
  from their methods and results by a large language model (Claude Opus 5.5, Anthropic), which also chose the quoted
  passages. A second session of the same model, which knew the first reading, re-read the methods of all 13 class-A
  papers and agreed with each; classes B, C and aware rest on the first reading and the verbatim quote check
  (`02_papers.py`), which is the only computational part of the reading. Three class-A papers derive their genes from
  pooled series that include GSE33000 (Dong et al. 2025, six brain and three neuron data sets; Ma et al. 2022, three
  batch-corrected series; Du et al. 2025, four series, read from the abstract), so for them the copies are only part
  of the training data.
- `paper_models.tsv`: the gene lists and model classes of four category-A papers that are refitted in step 3, read
  from the papers by the same language model; `02_papers.py` checks that every gene and reported AUC appears in the
  paper's text.

## Run order

`bash analysis/alzheimer-twin-arrays/run_all.sh all` runs everything (downloads are cached; the SLURM step is
submitted with `sbatch --wait`). `bash analysis/alzheimer-twin-arrays/run_all.sh figures` rebuilds `numbers.json` and
the figures from `results/`. `python3 tools/check_repro.py alzheimer-twin-arrays` deletes the outputs, re-runs the
pipeline and checks that `numbers.json` and every figure come out identical. Set `BB_PYTHON` for the interpreter
(default `python3`). The partition named in `compute.sbatch` belongs to our cluster. The analysis used Python 3.12 with
pandas 3.0, numpy 2.3, scikit-learn 1.7 and matplotlib 3.10.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads the inputs above | network, about 270 MB |
| `01_overlap.py` | correlation of every GSE44770 array with every GSE33000 array over the 38,734 probes without missing values; best and next-best match, mutual best match, largest absolute difference; an array is a copy (twin) when its best match differs by less than 0.000001 everywhere; diagnosis, sex and age of each pair; the reuse notes and dates of both records | SLURM (`compute.sbatch`), 1 GB, 3 minutes |
| `02_papers.py` | checks that every quoted passage in `propagation_curated.tsv` occurs verbatim in today's full text (reference list removed) or abstract, that each refitted gene list and reported AUC appears in its paper, and counts the classes and the Europe PMC records | interactive, seconds |
| `03_validation.py` | gene-level matrices (one probe per gene, chosen by mean level in GSE33000 without labels); refits of four published gene lists with and without the twins, size-matched random training sets and 70% splits; real-label pipeline; random-label test (200 permutations) | same SLURM job, 1 GB, about 15 minutes |
| `04_ssc_header.py` | GSE76885: deposited VALUE against raw log2(Cy3/Cy5) per raw file; epidermal-marker values per sample; seven genes reported to rise in SSc skin, baseline SSc against controls | interactive, 2 minutes |
| `05_numbers.py` | collects the numbers shown on the page into `numbers.json` | interactive |
| `06_fig1.py`, `07_fig2.py` | Figures 1 and 2 | interactive |

`common.py` holds the GEO readers and the paper-text reader shared by the steps.

## Definitions

- Twin: a GSE44770 array whose best-matching GSE33000 array has a largest absolute difference below 0.000001 over all
  38,734 probes (all 227 also have correlation 1 and are mutual best matches).
- Training set: the 467 GSE33000 arrays from Alzheimer's disease (310) and non-demented control (157) brains; the
  157 Huntington's disease arrays are not used. "Without twins": the 240 of these that have no copy in GSE44770.
- Test set: all 230 GSE44770 arrays (129 Alzheimer's, 101 controls). AUC is the area under the receiver operating
  characteristic curve.
- Pipeline: top k genes by absolute Welch t on the training set, standardised, L2 logistic regression with C = 1,
  scored on GSE44770; k = 5, 20 and 50.
- Random-label test: diagnoses permuted across the 467 training arrays; each GSE44770
  twin takes the permuted label of its copy and the 3 arrays without a copy get random labels; 200 permutations;
  seed 20261224, one generator used in the order of the script.
- Paper classes: A, a model or gene set derived in GSE33000 tested on GSE44770 as external, independent or test
  validation; B, derived elsewhere and validated on both series as separate cohorts; C, the two pooled or
  meta-analysed as separate data sets; aware, GSE44770 set aside because it shares samples with GSE33000.

## Controls

- Identity: the next-best match of each array and the nearest other array within GSE44770 give the correlation of
  different brains (medians 0.69 and 0.67), far below the copies.
- Metadata: diagnosis, sex and age agree for every twin pair.
- Random-label test with the twins removed from training is the negative control for leakage through anything other
  than the copies (the claim fails if its median AUC is above 0.60 at k = 20).
- Size-matched random training sets (50 draws of 240 arrays) separate the effect of training-set size from that of the
  copies; 70% random splits score separately the GSE44770 arrays whose twin was and was not in training.
- GSE76885: epidermal keratin and cornified-envelope genes (*KRT1*, *KRT10*, *KRT2*, *LOR*, *FLG*, *KRT14*, *KRT5*)
  are a positive control for which channel holds the skin biopsy.

## Outputs

- `results/overlap_pairs.tsv`, `results/overlap_summary.json`, `results/geo_records.tsv`: array matching and records.
- `results/propagation_checked.tsv`, `results/propagation_summary.json`, `results/paper_models_checked.tsv`: papers.
- `results/refits.tsv`, `results/real_label_pipeline.tsv`, `results/permutation_aucs.tsv`,
  `results/permutation_summary.tsv`, `results/gene_presence.tsv`: validation tests.
- `results/ssc_raw_vs_value.tsv`, `results/ssc_samples.tsv`, `results/ssc_direction.tsv`, `results/ssc_summary.json`.
- `numbers.json`, `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}` (copied to `site/assets/figures/alzheimer-twin-arrays/`).

## Limitations

- GEO holds no donor identifiers for these brains, so identity rests on identical values and matching metadata.
  Donor overlap with arrays that are not identical (for example, other brain regions of the same collection) is not
  tested.
- Papers were classed from their text by a large language model (Claude Opus 5.5); a second, unblinded reading by the
  same model covered only the 13 class-A papers. Two class-A assignments are inferred from the methods, and three
  class-A papers trained on pooled series that include GSE33000.
  One class-A paper was read from its abstract only. The papers' pipelines were not re-run. The refits did not
  reproduce the necroptosis paper's reported GSE44770 AUC (0.925). The m7G paper's 0.968 is the AUC of a classifier
  of two Alzheimer's subtypes (its model was trained on 218 of the 310 GSE33000 Alzheimer's arrays with the m7G
  clusters as the response), so it is not comparable with our Alzheimer's-versus-control refit of its genes. The
  inflation in any one paper is unknown.
- The random-label test emulates a common pipeline, not any one paper.
- For GSE76885, whether any published analysis read disease direction backwards was not checked.
