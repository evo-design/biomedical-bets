# WDR6 loss of function, height, lean mass and IGF-1

The bet: heterozygous loss of function of *WDR6* may lower adult height, lean mass and serum IGF-1. The two variants
that FinnGen lists as *WDR6* loss-of-function alleles, which seem to contradict this, do not truncate the main
(MANE Select) transcript. This folder reproduces every number and the figure on the page from public data.

## Inputs

| Input | Version / date | Source | Used for |
|---|---|---|---|
| Genebass gene-burden PheWAS (pLoF, missense\|LC, synonymous), per-variant QC, per-variant results for height (field 50) and trunk fat-free mass (23129) | Genebass browser API, UK Biobank 394,841 exomes; fetched 25 Dec 2026 | https://main.genebass.org/api | burden tests, allelic series |
| FinnGen R12 height (HEIGHT_IRN), WDR6 region | release 12 | `finngen-public-data-r12` bucket via https://storage.googleapis.com (remote tabix) | FinnGen effects |
| FinnGen R12 loss-of-function variant list | release 12 | same bucket, `lof/data/finngen_R12_lof_variants.txt` | which variants FinnGen calls LoF |
| Ensembl gene lookup and VEP (all transcripts, MANE flagged) | Ensembl REST, release 116 (the release served from June 2026 through at least December 28, 2026; responses cached December 25, 2026) | https://rest.ensembl.org | transcript structures; consequences on the main transcript |
| IMPC statistical results | fetched 25 Dec 2026 | https://www.ebi.ac.uk/mi/impc/solr/statistical-result | *Wdr6* knockout lean mass |

Cached under `${BB_DATA:-data}/wdr6-height/dl/` (about 6 MB); `fetch_data.sh` keeps existing files.

## Run order

```
bash analysis/wdr6-height/run_all.sh all       # fetch (cached), 01-02, numbers, figure
bash analysis/wdr6-height/run_all.sh figures   # numbers.json and the figure from results/
```

All steps run in seconds on one core (no SLURM). Python 3 with numpy, pandas, scipy, matplotlib; `tabix` (htslib).

| Step | What it does | Output |
|---|---|---|
| `fetch_data.sh`, `00_fetch_api.py` | FinnGen region and LoF list; Genebass, Ensembl and IMPC API calls | `dl/` |
| `01_genebass.py` | burden rows for body-size traits; allelic series for height and trunk fat-free mass (IVW, top-variant share, leave-top-out); rare synonymous and missense pooling | `results/burden_rows.tsv`, `plof_variants.tsv`, `allelic_series.json` |
| `02_transcripts.py` | MANE consequences of UK Biobank pLoF variants and IVW restricted to main-transcript truncating ones; FinnGen LoF-list variants on every transcript; FinnGen pooling; transcript structures; the analysed IMPC size results | `results/ukb_plof_mane.tsv`, `finngen_lof.tsv`, `finngen_variants.tsv`, `transcripts.json`, `transcript_structure.json`, `impc_size.json` |
| `08_numbers.py` | every number shown on the page (reads `results/` only) | `numbers.json` |
| `09_fig1.py` | Figure 1 | `figures/fig1.{pdf,png}`, site copy |

## Methods in brief

- Rare: allele frequency below 1%. pLoF: LOFTEE high-confidence calls as annotated by Genebass (on ENST00000395474).
- Per-variant standard errors from effect and two-sided P; pooling by inverse-variance weighting.
- Top-variant share: its chi-square over the summed chi-square, over all variants and over variants with AC >= 3;
  also the largest single-variant share of the inverse-variance weight (9.9% of all 65, 13.0% among AC >= 3).
- Main-transcript truncation: VEP consequence on ENST00000608424 (MANE Select) includes stop_gained, frameshift,
  splice donor or splice acceptor.
- FinnGen expected z: UK Biobank pooled per-allele effect (negative) divided by the standard error of FinnGen's pooled
  estimate for its two listed variants. The pooling treats the two variants as independent (their linkage was not
  checked), so `08_numbers.py` also gives the expected z for each variant alone (−13.8 and −14.2).

## Controls and checks

- Rare synonymous variants (negative control) pool to zero for height; the synonymous burden test is null.
- Fat mass, body fat percentage and BMI show no pLoF burden effect.
- Leave-top-out and the restriction to main-transcript truncating variants leave the effect unchanged.
- Limitations reported on the page: one cohort for our own estimate, lean mass tracking body size, FinnGen silent
  (no main-transcript truncating variant in its public results), knockout mice without a lean-mass change.
