# Fibronectin EDB in healthy organs (fibronectin-edb)

EDB is a 91-residue domain of fibronectin, encoded by exon 25 of the *FN1* MANE transcript, that cells add by
alternative splicing. It is treated as a tumor marker and is the target of antibody–cytokine fusions, antibody–drug
conjugates, CAR T cells, and an MRI contrast agent. This analysis counts RNA-sequencing reads on the three junctions
around EDB (exon 24 to EDB, EDB to exon 26, and exon 24 to exon 26) in GTEx v8 and TCGA and measures the EDB share of
fibronectin RNA in each sample. Healthy prostate, transverse colon, and stomach include EDB in 33.3%, 34.2%, and 32.1%
of these reads, against 18.5% for 4,322 tumors of ten solid tumor types, and each organ is above the median of 27 of 33
TCGA tumor types. The result holds in donors kept on a ventilator, across ischemic times, in the GTEx consortium's own
alignment, in TCGA normal tissue next to tumors, and in a small Human Protein Atlas cohort. Within TCGA patients,
prostate, colon, and stomach tumors include EDB no more often than the normal tissue beside them, whereas breast, liver,
head and neck, clear cell kidney, lung adenocarcinoma, and thyroid tumors include it more often and make several-fold
more EDB RNA. The bet is that EDB inclusion cannot separate tumor from normal in these three organs. All measurements are
RNA; protein is not measured. The web page text is `content/bets/fibronectin-edb.json`.

## Inputs

All inputs are public and open access. `fetch_data.sh` downloads the files; `01_fetch_junctions.py` queries the
Snaptron web API and caches the responses. Run both from the repository root (`CHECK_ONLY=1` only checks that each URL
answers). Locations follow `shared/paths.py`: `DATA` defaults to `data/`, `PUBLIC` to `data/public/`, and `OWN` below
means `DATA/fibronectin-edb/`.

| Input | Version used | Location |
|---|---|---|
| GENCODE gene annotation (MANE Select exons of *FN1*) | release 44 (GRCh38) | `PUBLIC/raw/gencode_v44_annotation.gtf.gz` |
| Snaptron sample tables for GTEx v8 (`gtexv2`) and TCGA (`tcgav2`) | recount3 metadata as served by Snaptron | `OWN/snaptron/` |
| Snaptron sample table for the Sequence Read Archive (`srav3h`; only study ERP003613 is used) | recount3 metadata | `OWN/snaptron/` |
| Junction read counts for the three *FN1* junctions in `gtexv2`, `tcgav2`, and the ERP003613 runs of `srav3h` | recount3 alignments via the Snaptron API | `OWN/snaptron/fn1_*.tsv.gz` |
| GTEx portal junction read counts (consortium STAR 2-pass alignment) | GTEx v8, `GTEx_Analysis_2017-06-05_v8_STARv2.5.3a_junctions.gct.gz` | `OWN/gtex_portal/` |

The Snaptron tables are not versioned; the files used were downloaded on 23 and 24 December 2026.

## Run order

`bash analysis/fibronectin-edb/run_all.sh all` runs everything (downloads are cached; the compute steps are submitted
to SLURM with `sbatch --wait`). `bash analysis/fibronectin-edb/run_all.sh figures` rebuilds `numbers.json` and the
figures from `results/`. `python3 tools/check_repro.py fibronectin-edb` deletes the outputs, re-runs the pipeline, and
checks that `numbers.json` and both figures come out identical. Set `BB_PYTHON` to choose the interpreter (default
`python3`). The partition named in `run_step.sbatch` belongs to our cluster. The analysis used Python 3.12 with pandas
3.0, numpy 2.3, scipy 1.16, and matplotlib 3.10.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads the inputs above | network, about 5.5 GB |
| `01_fetch_junctions.py` | extracts the ERP003613 rows of the `srav3h` sample table; fetches the three junctions from Snaptron for GTEx, TCGA, and the ERP003613 runs | network, under a minute |
| `02_shares.py` | checks the junction coordinates against GENCODE v44 MANE; per-sample EDB share and amount; medians with bootstrap CIs per GTEx tissue, TCGA tumor type, TCGA adjacent normal type, and Human Protein Atlas tissue; ranks; paired tumor and adjacent normal comparisons of share and amount; GTEx strata by Hardy scale and ischemic-time quartile | SLURM, 2 CPUs, 16 GB, about a minute |
| `03_arteries.py` | GTEx arteries split by noted plaque in the pathology notes (exploratory) | SLURM (same job), seconds |
| `04_gtex_portal.py` | the same share from the GTEx consortium's junction table, compared per sample and per tissue with recount3 | SLURM (same job), about 3 minutes (streams 4.2 GB) |
| `05_numbers.py` | merges the step outputs into `numbers.json` and adds derived values | interactive |
| `06_fig1.py`, `07_fig2.py` | Figures 1 and 2 (copied to `site/assets/figures/fibronectin-edb/`) | interactive |

## Method in brief

- Junctions (GRCh38, 1-based intron coordinates, minus strand): inclusion 1 = chr2:215393204-215394527 (exon 24 to EDB),
  inclusion 2 = chr2:215391815-215392930 (EDB to exon 26), skip = chr2:215391815-215394527 (exon 24 to exon 26).
- Share = mean(inclusion 1, inclusion 2) / (mean inclusion + skip). A sample is informative when mean inclusion + skip
  is at least 20 reads. Amount = mean inclusion reads per million junction reads of the sample (RPM), all samples.
- TCGA: one sample per case and sample kind (vial A first, then the most input reads). GTEx: all tissue samples except
  cultured cells and the leukemia cell line. Groups are ranked when they have at least 10 informative samples.
- Pooled tumor reference: primary tumors of SKCM, LUAD, LUSC, KIRC, PAAD, BRCA, HNSC, OV, SARC, and PRAD.
- Medians carry percentile bootstrap 95% CIs (2,000 resamples, seed 0, data sorted first).
- Paired comparisons: TCGA cases with an informative primary tumor and an informative adjacent normal sample; within-pair
  differences in share and log2 ratios of amount (0.1 RPM added to each, summarized as the median fold); two-sided
  Wilcoxon signed-rank tests of the paired shares and of the paired amounts (RPM, without the pseudocount).
- Post-mortem checks: GTEx Hardy scale groups (0; 1 or 2; 3 or 4) and ischemic-time quartiles within each organ.
- Arteries (exploratory): plaque noted when the GTEx pathology notes match atheroscl, plaque, or atheroma without a negation;
  Mann–Whitney test of RPM.

## Controls

- Negative: liver (2.8%) and lung (6.6%) have low shares, so the measure does not read high everywhere.
- Positive: the six tumor types with tumor-preferred EDB inclusion in a published matched analysis (LIHC, BRCA, LUAD,
  KIRC, HNSC, THCA) all show tumor above adjacent normal here, in share (5.6 to 17.1 points) and amount (6.5- to 53-fold).
- Alignment: the GTEx consortium's alignment gives 31.1%, 32.2%, and 29.8% for the three organs (per-sample Spearman
  0.92 to 0.96 against recount3).
- Post-mortem: ventilator cases give 33.3%, 35.7%, and 32.0%; no Hardy or ischemic-time group falls below 29.8%.

## What this analysis cannot show

Junction reads measure RNA; EDB-fibronectin protein is not measured. Short reads could misestimate inclusion if the
inclusion and skip junctions align with different efficiency, and no long-read or PCR measurement in these organs is
used. The share can move with the mix of cells in a sample. TCGA adjacent normal tissue comes from organs with cancer,
and the Human Protein Atlas groups have 4 to 7 samples. GTEx and TCGA libraries differ, so amounts compared across the
two cohorts are approximate.

## Outputs

- `numbers.json`: every number quoted in the web text, keyed by step (`shares`, `arteries`, `gtex_portal`, `derived`).
- `results/`: `sample_shares.tsv.gz` (per-sample counts, share, and amount), `gtex_by_tissue.tsv`,
  `tcga_primary_by_type.tsv`, `tcga_adjacent_by_type.tsv`, `paired_by_type.tsv`, `postmortem_strata.tsv`,
  `hpa_by_tissue.tsv`, `artery_plaque.tsv`, `portal_vs_recount3.tsv`, and the per-step JSON files.
- `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}`.
- `cited_numbers.tsv`, `refs.tsv`.
