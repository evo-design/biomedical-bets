# RAS-MAPK pathway inhibitors and complement factor B RNA in cancer cell lines (cfb-ras-inhibitors)

This analysis asks whether drugs that block the RAS-RAF-MEK-ERK pathway raise the RNA of complement factor B (*CFB*)
in cancer cells. Factor B is the zymogen of the alternative complement pathway: cleaved by factor D, its Bb fragment
forms the C3 convertase. The main data set is Tahoe-100M, a single-cell screen of 50 cancer cell lines (pooled in each
well) treated with 379 drugs at three doses on 14 plates, read here from the raw single-cell counts. Three bulk RNA-seq
experiments of KRAS-mutant lines treated with trametinib or KRAS inhibitors, and the pooled single-cell MIX-Seq screen,
test the result outside Tahoe. A scan of every Tahoe drug well asks how specific the rise is. The web page text is
`content/bets/cfb-ras-inhibitors.json`.

## Inputs

All inputs are public and open access. `fetch_data.sh` downloads them and checks each new file against a recorded
SHA-256 (`CHECK_ONLY=1` only checks that each URL answers; `VERIFY=1` re-checks the hashes of files already present).
Locations follow `shared/paths.py`; `DL` below means `DATA/cfb-ras-inhibitors/dl/`.

| Input | Version used | Location |
|---|---|---|
| Tahoe-100M single-cell counts, 3,388 parquet shards (Zhang et al. 2026) | HuggingFace `tahoebio/Tahoe-100M`, revision `349e2a55f5538a3e73b32a06c6bdd8e9e87011e8`, CC0 | streamed by `01_tahoe_stream.py`; reductions in `DATA/cfb-ras-inhibitors/tahoe_reduced/` |
| Tahoe-100M sample, cell-line, drug and gene metadata | same revision | `DL/tahoe/` |
| GSE110397 FPKM tables and series matrix (Ruscetti et al. 2018): 3 pancreatic and 3 lung KRAS-mutant lines, 8 days of trametinib 25 nM, palbociclib 500 nM, both, or vehicle | GEO | `DL/geo/` |
| GSE201412 read counts and series matrix (Hallin et al. 2022): 5 KRAS-G12D lines, MRTX1133 100 nM for 3 h or 24 h, or DMSO | GEO | `DL/geo/` |
| GSE303051 per-sample gene counts and series matrix (Bulle et al. 2026): 5 pancreatic cancer lines, 2 weeks of a KRAS-G12D or G12C inhibitor, or vehicle | GEO | `DL/gse303051/` |
| MIX-Seq experiments 1, 3 and 10: trametinib, dabrafenib and DMSO (McFarland et al. 2020) | figshare 10298696 (file ids in `fetch_data.sh`) | `DL/mixseq/` |

## Run order

`bash analysis/cfb-ras-inhibitors/run_all.sh all` runs everything from the repository root (downloads are cached; the
compute steps run in one SLURM job submitted with `sbatch --wait`). `bash analysis/cfb-ras-inhibitors/run_all.sh
figures` rebuilds only `numbers.json` and the figures from `results/`. `python3 tools/check_repro.py cfb-ras-inhibitors`
deletes the outputs, re-runs the pipeline, and checks that `numbers.json` and both figures come out identical. Set
`BB_PYTHON` to choose the interpreter (default `python3`). The partitions named in the `.sbatch` file belong to our
cluster. The analysis used Python 3.12 with pandas 3.0, numpy 2.3, pyarrow 21, requests 2.34, scipy 1.16,
statsmodels 0.14, and matplotlib 3.10.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads the inputs above except the Tahoe cell shards | network, about 0.8 GB |
| `01_tahoe_stream.py` (`01_compute.sbatch`) | downloads each Tahoe-100M shard at the pinned revision, checks size and SHA-256 against the repository listing, sums UMIs per (well, cell line) for total counts and an 84-gene panel (complement, MAPK output, interferon, proliferation and housekeeping genes), writes one small table per shard, and deletes the shard. Shards already reduced are skipped | SLURM, 24 CPUs, 96 GB, about 30 minutes and 320 GB of transfer the first time; minutes when cached |
| `02_tahoe.py` (same job) | sums the shard tables; per-line log2 fold changes of every drug well against the pooled DMSO wells of its plate; plate-8 headline (trametinib, cobimetinib, adagrasib), controls and subsets; every RAS-MAPK pathway drug at every dose; scan of all drug wells; the growth-arrest models | single thread, a few minutes |
| `03_geo.py` (same job) | GSE110397, GSE201412 and GSE303051 | seconds |
| `04_mixseq.py` (same job) | MIX-Seq per-line pseudobulk, the primary test, and the exploratory count-based test | single thread, about 10 minutes |
| `05_numbers.py` | merges the step outputs into `numbers.json` with derived values | interactive |
| `06_fig1.py`, `07_fig2.py` | Figures 1 and 2 | interactive |

## Outputs

- `numbers.json`: every number quoted on the web page.
- `results/`: plate-8 per-line table (`tahoe_plate8_perline.tsv`), adagrasib in KRAS-G12C lines
  (`tahoe_adagrasib_g12c.tsv`), DMSO-against-DMSO shifts on each plate (`tahoe_dmso_null.tsv`), every drug well
  (`tahoe_wells.tsv`) and the RAS-MAPK and CDK4/6 subset (`tahoe_focus_drugs.tsv`); GEO tables (`geo_*.tsv`); MIX-Seq
  tables (`mixseq_*.tsv`); per-step number files.
- Figures: `figures/fig1.{pdf,png}` and `figures/fig2.{pdf,png}`, copied to `site/assets/figures/cfb-ras-inhibitors/`.
- Intermediates in `DATA/cfb-ras-inhibitors/`: shard reductions, the summed pseudobulk table and the per-(well, line)
  fold changes (`tahoe_lfc_all.tsv.gz`).

## Controls and checks

- DMSO against DMSO: on each plate one DMSO well is compared with the other (`tahoe_dmso_null.tsv`). The *CFB* shift
  is -0.08 log2 units on plate 8 and at most 0.21 in absolute value on any plate, against +1.21 for trametinib.
- Each DMSO well alone as the reference gives medians of 1.28 and 1.19 for the plate-8 trametinib well.
- Pseudocount: 0.01, 0.05 (main) and 0.2 counts per 10,000 give 1.37, 1.21 and 0.78.
- Pathway readout: *DUSP6* falls in all 49 lines with trametinib. RAF and ERK inhibitors, which barely lower *DUSP6*
  in these cells, do not raise *CFB*; this is the within-screen negative control for the pathway.
- Growth arrest: none of the 22 wells in which proliferation genes (*MKI67*, *TOP2A*, *CCNB1*) fall by at least 0.5
  raises *CFB* by 0.5; palbociclib at 0.5 uM lowers proliferation genes by 0.71 without raising *CFB*.
- Specificity: a scan of all 1,303 drug wells with at least 20 lines (`tahoe_wells.tsv`).
- Well identity: the plate-8 headline wells are named by sample ID in `02_tahoe.py`, and the script stops unless the
  sample metadata give the expected plate, drug, and dose for each (trametinib and cobimetinib at 0.5 uM, adagrasib at
  0.5 and 0.05 uM); the plate-8 DMSO wells are selected from the metadata and checked to be the two expected wells.
- MIX-Seq line counts: "lines with any reads" counts lines with at least one *CFB* UMI in either arm
  (`lines_with_reads`); the sign test drops lines whose change is exactly 0 (`lines_nonzero`). The two counts agree in
  every comparison here, and `04_mixseq.py` warns if they ever differ.
- Outside Tahoe: three bulk RNA-seq studies (13 of 16 line comparisons above +0.2) and MIX-Seq.

## What did not hold up or remains open

- The rise is not specific to RAS-MAPK drugs: 38 of the 60 wells with a median *CFB* rise of at least 0.5 hold other
  drugs (among them ATR, MET, PI3K-mTOR and DNA-PK inhibitors), and palbociclib raised *CFB* in all six lines of the
  8-day bulk experiment.
- The immortalized pancreatic duct line hTERT-HPNE rises too (+0.64 with trametinib).
- TAK-733, a MEK inhibitor, raised *CFB* little (at most 0.35) even where it lowered *DUSP6* by 1.65.
- MIX-Seq: the primary test failed because *CFB* is rarely detected (no reads in 42 of 90 lines of experiment 3).
  The sign test among lines with reads (36 of 48 up) and the count test are exploratory. The count test keeps every
  line with at least 5 *CFB* UMIs in the two arms without the 25-cell minimum (one line, HEP3B217, has fewer than 25
  cells in an arm), and the pooled per-10,000 ratio sums all cells.
- Tahoe well-level tests (the *DUSP6* tail Fisher test and the well regression) treat the 1,303 wells as independent,
  although most drugs fill three or more wells at different doses.
- The two ERK inhibitors in Tahoe did not lower *DUSP6*, so the screen cannot say whether blocking ERK suffices.
- Only RNA was measured. Whether secreted factor B rises, and what it does in a treated tumour, is untested.
- Metadata notes on GSE303051 (series matrix downloaded 24 December 2026; GEO last-update date 6 May 2026). They do
  not change any number here. The data-processing field of each sample names a mouse assembly (Ensembl release 76,
  GRCm38), while the deposited count files carry human Ensembl gene IDs. The overall-design text describes ulixertinib
  against DMSO in four lines, while the samples are vehicle and KRAS-inhibitor arms of five lines. Sample
  `pa01c_g12di_3` carries the genotype "Pa03C (KRASG12D)", while its title and its *CFB* and *DUSP6* counts match the
  other treated Pa01C samples. These look like ordinary metadata slips, for example text carried over from a related
  series of the same study, which also deposited ulixertinib data. `03_geo.py` assigns samples to lines by the
  source-name field and to arms by the treatment characteristic (the genotype field is not used); for all 30 samples
  both agree with the sample titles, from which only the drug label is read.
