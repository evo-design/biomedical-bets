# neurodegeneration-primate-constraint

**Hypothesis.** Fine-mapped risk variants for Alzheimer's disease (AD) and Parkinson's disease (PD) may sit on bases
that are constrained in primates but not across mammals two to four times less often than the risk variants of
other traits. Across Open Targets credible sets, AD and PD place about 0.2% of their fine-mapping probability (PIP)
on such primate-specific constrained bases, the lowest of 33 trait classes, against 0.5% to 0.7% for height and body
mass index, cardiometabolic, immune, and psychiatric traits. Web copy: `content/bets/neurodegeneration-primate-constraint.json`.

Every number on the page is regenerated from public data by the scripts below and stored in `numbers.json`; analysis
parameters, identifiers, and literature values are listed in `cited_numbers.tsv`. References are checked with
`python3 shared/bibcheck.py analysis/neurodegeneration-primate-constraint/refs.tsv`.

## Inputs (all public; `fetch_data.sh` downloads them)

| Input | Version / access | Used for |
|---|---|---|
| Open Targets Platform (Buniello et al. 2025) | release 26.12 bulk parquet: `study`, `credible_set`, `credible_set_variant` (about 4.5 GB; EBI FTP over HTTP) | GWAS Catalog and FinnGen R12 studies, their credible sets, and per-variant posterior inclusion probabilities |
| UCSC phyloP, 447-way Cactus alignment (Kuderna et al. 2024) | `hg38.phyloP447way.bw` (mammal-wide) and `hg38.phyloP447wayPrimates.bw` (primate subtree), checked against UCSC `md5sum.txt` (about 19 GB) | base-level constraint scores |

The Open Targets datasets may be symbolic links to an existing complete copy of the same release; `fetch_data.sh`
only checks them.

## Run order (from the repository root)

```
bash analysis/neurodegeneration-primate-constraint/run_all.sh all       # everything (cached downloads; steps 1-2 on SLURM)
bash analysis/neurodegeneration-primate-constraint/run_all.sh figures   # numbers.json and figures from existing results/
```

| Step | Script | Resources | Output |
|---|---|---|---|
| 0 | `fetch_data.sh` | network; md5 check of the bigWigs once | `DATA/neurodegeneration-primate-constraint/dl/` |
| 1 | `01_extract.py` (in `compute.sbatch`) | SLURM, about 12 minutes, under 40 GB | `DATA/.../work/csv.parquet`, `bin_bg.parquet`, `studies.tsv`; `results/thresholds.tsv`, `background_hist.tsv`, `study_counts.tsv` |
| 2 | `02_analyze.py` (in `compute.sbatch`) | SLURM, about 10 minutes, under 64 GB | `results/class_rates.tsv`, `ratios.tsv`, `strata.tsv`, `ad_subgroups.tsv`, `pip_control.tsv` |
| 3 | `03_numbers.py` | seconds | `numbers.json` |
| 4 | `04_fig1.py` | seconds | `figures/fig1.{pdf,png}`, copy in `site/assets/figures/neurodegeneration-primate-constraint/` |
| 5 | `05_fig2.py` | seconds | `figures/fig2.{pdf,png}`, copy in the same site folder |

## Methods in brief

- **Trait classes.** GWAS studies (Open Targets `studyType` = gwas) are assigned to classes by regular expressions on
  the lower-cased `traitFromSource`, first match wins (`common.py`): eleven named classes (AD, PD, ALS, multiple
  sclerosis, epilepsy, stroke and aneurysm, migraine, psychiatric, cardiometabolic, immune, height and body mass
  index), then 22 further classes among the remaining studies. FinnGen R12 studies are kept separate from GWAS
  Catalog studies. Of the 44,803 GWAS Catalog studies assigned to a class (`results/study_counts.tsv`), 18,139 have
  credible sets with scored SNVs (`results/class_rates.tsv`); the page quotes the second count.
- **Primate-specific constraint (psc).** A base is psc when its primate phyloP is at or above the genome 95th
  percentile and its mammal phyloP is below the genome median. Percentiles come from the 936,717 of 1,000,000
  random autosomal positions that have both scores (seed 2026).
- **Rates.** For each class, the PIP-weighted share of credible-set SNVs (autosomal, both scores present) that sit on
  psc bases. 95% intervals resample credible-set loci (the 1-Mb bin of each set's highest-PIP variant) 1,000 times;
  rate ratios divide independent draws of the two classes.
- **Regional background.** For every autosomal 1-Mb bin, the share of all bases with both scores that are psc; a
  class's expected rate is the PIP-weighted mean of the bin shares of its variants.
- **Strata.** GWAS Catalog sets of the named classes split by fine-mapping method (PICS against SuSiE-inf, the only other method among GWAS Catalog sets),
  minor allele frequency, and study size; with HLA (chr6:25-34 Mb) and APOE (chr19:44-46 Mb) removed; with each
  credible-set locus weighted equally; the top-PIP variant of each set; and comparator rates standardized to the
  AD (or PD) PIP-by-MAF distribution. SNVs without a reported effect-allele frequency (397 scored GWAS Catalog SNVs of
  the named classes, none of them AD and one of them a PD variant with PIP 1) are left out of the MAF strata and the
  MAF-standardized rates and kept in every other rate. AD studies are split by trait text and the study's sample
  description into case-control studies of diagnosed AD (clinical diagnosis), studies that count family-history,
  parental, or other proxy cases (family-history proxy), and biomarker, APOE-stratified, age-of-onset, progression,
  polygenic-score, multi-trait, pleiotropy, and self-reported dementia analyses (biomarker or other);
  `results/ad_studies.tsv` lists the assignment of every AD study.

## Controls and what fails

- Method check: within credible sets of 31 of 33 classes (all but ALS and personality and mood), the PIP-weighted mean
  mammal phyloP exceeds the unweighted mean, so fine-mapping probability concentrates on conserved bases, as expected
  for causal variants.
- Regional background: AD and PD sit in 1-Mb regions with slightly lower psc density (the two lowest of 33 classes,
  0.78% and 0.84% against 0.87% to 0.92% for the comparators), so most of the depletion is at the variant level.
- The gap shrinks among common SNVs, the top variant of PD sets is not depleted, AD biomarker, stratified, and
  multi-trait analyses are not depleted (case-control studies of diagnosed AD and studies with proxy cases are), and
  FinnGen re-fine-maps largely the same loci. ALS, epilepsy, migraine,
  multiple sclerosis, and stroke are not depleted. These are listed on the page as caveats.
