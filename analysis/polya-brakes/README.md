# Alternative last exons in haploinsufficient genes (polya-brakes)

In some genes that cause disease when one copy is lost, part of the pre-mRNA splices from a canonical exon into an
alternative last exon (ALE) inside the next intron and is cleaved and polyadenylated there. The short mRNA has no exon
junction downstream of its stop codon, so nonsense-mediated decay (NMD) does not remove it, and screens that look for
NMD-sensitive isoforms cannot find it. The bet is that an antisense oligonucleotide (ASO) against the 3' splice site
or poly(A) signal of such an exon can send those transcripts back to the full-length mRNA and raise protein from the
healthy allele. This directory surveys ALEs in the 428 ClinGen haploinsufficient genes, tests whether they respond to
NMD inhibition, corrects their usage for a post-mortem artefact in GTEx, and evaluates the two leads, *PKP2* intron 1
(heart) and *NIPBL* intron 11 (brain).

## Inputs

All inputs are public. `fetch_data.sh` downloads the files; the Snaptron junction counts are fetched by the scripts.

| Input | Version | Used for |
|---|---|---|
| ClinGen gene curation list (GRCh38) | file dated 22 Dec 2026 | 430 genes with haploinsufficiency score 3 |
| GENCODE comprehensive annotation | release 44 | gene models, truncating 3'-end isoforms, poison exons |
| PolyASite atlas | 2.0, GRCh38.96 | mapped cleavage sites |
| PolyA_DB | v3.2, human (hg19, lifted to hg38 with UCSC liftOver) | mapped cleavage sites |
| UCSC RepeatMasker track and hg38 genome | hg38 | Alu filter; sequence for translation |
| GTEx junctions via Snaptron `gtexv2` | GTEx v8 | entry, exit and canonical junction reads per sample |
| Snaptron `gtexv2` sample metadata | | tissue, ischemic time (SMTSISCH), RNA integrity (SMRIN) |
| Sequence Read Archive junctions via Snaptron `srav3h` | | NMD-inhibition experiments and living-tissue cohorts |

The NMD-inhibition experiments are listed with their Snaptron run identifiers in `nmd_design.json` (DRP000622,
SRP045065, SRP063462, SRP074494, SRP083135, SRP090916, SRP107780, SRP120604, SRP135716), each with how NMD was
inhibited as stated in the srav3h sample metadata (knockdown of UPF1 or of SMG6 and SMG7; in SRP135716, cycloheximide
plus emetine). SRP129007 is listed as
excluded because its junction counts are identical to SRP120604. The living-tissue cohorts are chosen in
`07_living_tissue.py` from study-title searches of srav3h sample metadata: surgical left ventricle (ERP009437,
SRP151309, SRP162743, SRP186138), temporal lobe (neocortex and hippocampus) resected for epilepsy (SRP216012,
SRP187565, SRP108851), stem-cell-derived
cardiomyocytes (SRP148659, SRP100634, SRP182965, SRP154009, SRP144316), and stem-cell-derived neurons (ERP109789,
SRP131174, SRP022028). The run identifiers of each cohort are written to `results/living_cohorts.json`; because the
searches run against Snaptron's index, a later change in that index could change the cohorts, and that file records
the runs behind the published numbers.

## Running

Paths come from `shared/paths.py`: downloads and intermediates go to `$BB_DATA/polya-brakes/` (default
`data/polya-brakes/`) and shared resources to `$BB_PUBLIC` (default `data/public/`). Python 3 with numpy, pandas,
scipy, pyfaidx, and matplotlib is needed, plus curl and unzip. Run everything from the repository root.

```
bash analysis/polya-brakes/fetch_data.sh
sbatch --job-name=bb_polya-brakes_01 analysis/polya-brakes/run_step.sbatch 01_gene_models.py
...
```

To run everything in order, use `bash analysis/polya-brakes/run_all.sh all` (downloads are cached; SLURM steps are
submitted with `sbatch --wait`). `bash analysis/polya-brakes/run_all.sh figures` rebuilds only `numbers.json` and the
figures from `results/`. `python3 tools/check_repro.py polya-brakes` deletes the outputs, re-runs the pipeline, and checks
that `numbers.json` and every figure come out identical.

`run_step.sbatch` runs one script under SLURM (2 CPUs, 16 GB by default; set `BB_PYTHON` to choose the interpreter).
Every step can also be run directly with `python3 analysis/polya-brakes/<script>`. Timings are from our cluster.

| Step | What it does | Resources |
|---|---|---|
| `01_gene_models.py` | Parses GENCODE v44 into per-gene models (`DATA/polya-brakes/gene_models.pkl`) and lists the ClinGen HI=3 genes (`results/hi3_genes.tsv`). | 1 min, 16 GB |
| `02_fetch_snaptron.py` | Queries Snaptron for all junctions in each HI=3 gene and 15 control genes, in gtexv2 and in the NMD-design runs of srav3h. | 35 min, network |
| `03_gencode_census.py` | Annotated truncating 3'-end isoforms and poison exons, poly(A) site support against random intronic positions, hexamer base rate, and known intronic polyadenylation events (*KCNH2*, *CSTF3*, *PCF11*, *FLT1*). | 1 min |
| `04_junction_census.py` | Entry junctions into each eligible intron, exit reads, usage per GTEx tissue, poly(A) site, Alu, ischemia and RNA-integrity checks. | 5 min, 32 GB (`--mem=32G`) |
| `06_census_filters.py` | Filters F1 to F6 and calibration on annotated last exons and poison exons. Run before step 05. | seconds |
| `05_nmd_test.py` | Usage change on NMD inhibition for one-sided last exons and poison exons, with SR-protein poison exons as positive controls; same-gene comparison, a 100-read coverage sensitivity, and a sensitivity requiring at least 5 inclusion reads per experiment. | seconds |
| `07_living_tissue.py` | Fetches junctions of the census genes in the living-tissue cohorts and computes pooled usage. `07_living_tissue.py fetch i n` fetches shard i of n; `07_living_tissue.py analyze` only analyses cached files. | 10 min, network |
| `07b_concordance.py` | GTEx against living-tissue usage for census last exons and for poison exons of the same genes, with gene-level and equal-usage checks of the comparison. | seconds |
| `08_leads.py` | Lead evidence: truncated reading frame, disease-tissue usage with ischemia and RNA-integrity checks, the tissue in which each lead passed the post-mortem filter, usage per living-tissue study, and (for each lead's main living cohort) leave-one-study-out usage, library selection, and usage by disease group from the run annotations. | seconds |
| `10_numbers.py` | Merges the per-step numbers into `numbers.json` and adds derived values (fold changes, redirection ceilings). | seconds |
| `09_figures.py` | Figure 1 and Figure S1, from `results/` and `numbers.json` only (per-sample GTEx values for Fig. S1E come from `results/lead_gtex_samples.tsv`, written by step 08). Run after step 10. | seconds |

## Outputs

- `numbers.json`: every number quoted on the website that the analysis computes. `cited_numbers.tsv` lists the other
  numbers on the page (analysis parameters, identifiers, and one value from a cited paper), and `refs.tsv` lists the
  references for `shared/bibcheck.py`.
- `results/`: per-step tables, including `junction_candidates_filtered.tsv` (all entry junctions with filter flags),
  `final_events.tsv` (the 107 events that pass all filters), `nmd_events.tsv`, `living_psi.tsv`, `concordance.tsv`,
  and `leads.json`.
- `analysis/polya-brakes/figures/fig1.{pdf,png}` and `figS1.{pdf,png}`; `fig1.png` is also copied to
  `site/assets/figures/polya-brakes/`.

## Controls

- Junction rule: annotated alternative last exons are one-sided (at least ten entry reads per exit read) in 44.7% of
  cases, annotated poison-exon acceptors in 4.9%.
- Poly(A) sites: annotated truncated ends lie within 200 nt of a PolyASite cluster in 39.1% of cases, random intronic
  positions in 9.81%. The AATAAA/ATTAAA hexamer was not used, because it occurs within 3 kb downstream of 85.8% of
  random intronic positions.
- Known event: the *KCNH2* intron 9 intronic poly(A) site blocked by morpholinos in published work ends at a PolyASite
  cluster seen by four protocols. It is a composite event (no new splice junction), so the junction census cannot see
  it by design.
- NMD: an experiment counts only if SR-protein poison exons rise at least 2-fold; 7 of 12 pass.
- Post-mortem bias: poison exons of the same genes serve as the comparator when GTEx and living-tissue usage are
  compared, because their entry junction lies next to the canonical junction in both isoforms. This comparison uses the 143 one-sided
  last exons with at least 5% usage in a GTEx tissue (filter F4), before the Alu and post-mortem filters, leaving out
  the 6 whose acceptor starts an annotated poison exon so that the two classes share no junction (the NMD test does
  the same). The downstream-length correlation is reported per tissue pair (heart rho 0.29, n = 121; brain rho 0.21,
  n = 123), because 110 events are measured in both pairs and a pooled test would count them twice.
- NMD, within genes: in the 72 genes where both a one-sided last exon and a poison exon are measurable, the gene-level
  median is 0.94-fold for last exons and 1.57-fold for poison exons (Wilcoxon p = 1.1e-11). With at least 100 reads
  per arm, 0.96-fold (265 events) against 1.83-fold (212). Most last exons (77.5%) have fewer than 5 inclusion reads
  in every passing experiment; with at least 5 inclusion reads per experiment, 1.15-fold (94 events) against
  2.93-fold (183).
- Post-mortem bias, robustness: one value per gene in the genes with both kinds gives 1.59-fold against 1.03-fold in
  heart (28 genes, Wilcoxon p = 1.8e-5) and 1.88-fold against 1.11-fold in brain (30 genes, p = 1.0e-7); limiting both
  kinds to events whose mean usage over GTEx and living tissue is at least 1%, so that neither is selected on its GTEx
  value alone, gives 1.73 against 1.11 and 2.55 against 1.16.

## What did not hold up

- Usage measured in GTEx is inflated for alternative last exons, by a median of 1.57-fold in heart and 2.07-fold in
  brain relative to living tissue, and the excess grows with the length of mRNA downstream of the canonical junction.
  Filters within GTEx (low-ischemia and high-RNA-integrity quartiles) do not catch a bias shared by all samples of a
  tissue. *NIPBL* is the clearest case: 46.8% in GTEx cortex (68.6% in frontal cortex) against 6.4% in resected temporal lobe.
- After this correction the possible gain is modest: full redirection would raise output from one *PKP2* allele about
  1.17-fold in ventricle (1.08-fold without ERP009437), and from *NIPBL* 1.07-fold in resected temporal lobe and
  1.24-fold in stem-cell-derived cardiomyocytes. Only 13 autosomal genes have an event used by at least 10% of
  transcripts in living tissue.
- *PKP2* usage in GTEx heart rises with ischemic time; the event passes filter F6 because F6 is evaluated in the tissue
  with the highest usage (whole blood, where only 2 samples have at least 10 reads, so no correlation is computed).
  For 52 of the 107 F6 events no correlation could be computed in the top tissue, and only the quartile tests applied.
  An event is also removed at F6 when its lowest-ischemia or highest-RNA-integrity quartile in the top tissue has fewer
  than 100 entry plus canonical reads, because no quartile usage can then be computed.
  The heart-specific checks are in `results/leads.json`.
- The pooled *PKP2* usage in surgical left ventricle (14.2%) rests mostly on one study: ERP009437 (384 runs, dilated
  cardiomyopathy, oligo-dT libraries) gives 72.4% of all reads and 86.2% of the entry reads, at 16.9%. The other three studies pool to 7.1%
  (ceiling 1.08-fold), and the eight healthy hearts of SRP186138 give 4.6%. Per-study and per-group values are in
  `results/leads.json` and `numbers.json` (`lead_PKP2_sens_*`).
- Composite intronic polyadenylation, which creates no new junction, is outside the junction census.
