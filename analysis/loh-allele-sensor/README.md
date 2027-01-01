# How many genes are allelically quiet enough for an allele-subtracting LOH sensor (loh-allele-sensor)

A tumor cell that has lost one copy of a chromosome arm (loss of heterozygosity, LOH) carries only one allele at the
heterozygous SNPs on that arm, while normal cells carry both. A pair of RNA sensors, one for each allele of a SNP in an
expressed gene, whose outputs are subtracted (for example by molecular titration), would in principle switch a payload
on only in cells that express one allele. The sensor is untested. This analysis tests one necessary premise in public
data: in normal heterozygous cells, the per-cell allele ratio of the gene the sensor reads must rarely pass 2:1,
otherwise normal cells would trigger it. The web page text is `content/bets/loh-allele-sensor.json`.

Result: of 259 candidate genes (highly expressed and allelically balanced in humans, evaluable in 682 F1 hybrid mouse
fibroblasts), 26 keep at most 1% of cells beyond 2:1 in a snapshot, 9 after adding the molecule-counting noise of a
human cell (all ribosomal-protein genes), 14 when ratios are averaged over 6 h (10 ribosomal-protein genes; 4 of the
237 other genes) and 56 when averaged over 24 h. Every gene quiet at 6 h is expressed at 401 TPM or more in its
tenth-highest human tissue. Raw ratios in deeply sequenced cells rank the genes the same way (median 1.0% of cells
beyond 2:1 for the 14 genes, 6.3% for 73 others) but show tails about 16 times larger than the fit for the quiet genes.
The list replicates in same-protocol fibroblasts (11 of 14) but not in two older, shallower datasets (1 of 5, 2 of 7).

## Method

- Data: allele-resolved UMI counts (C57BL/6J and CAST/EiJ alleles) from Smart-seq3 of F1 hybrid mouse cells, the only
  public single-cell allele-resolved UMI tables found. D1 is the main dataset (male fibroblasts); D2 and D3 (an
  earlier Smart-seq3 protocol, female fibroblasts and male embryonic stem cells) and D4 (control-siRNA fibroblasts,
  same protocol as D1) are replication sets.
- Candidate genes: mouse genes with a one-to-one human ortholog (MGI) that are highly expressed in humans (at least
  50 TPM in at least 10 of 28 GTEx tissues, as redistributed by the Human Protein Atlas v26) and allelically balanced
  across people (lead-eQTL allelic fold change at most 1.3 in every GTEx v8 tissue where the gene is an eGene),
  autosomal, not one of 15 known imprinted genes, and evaluable in the dataset (at least 200 cells with at least 5
  allele-informative UMIs in D1, lowered to 60, 50 and 77 in D2, D3 and D4; 77 is in proportion to the number of
  cells (200 × 263/682), while 60 and 50 were set for the older datasets and are not proportional (strict
  proportion would give 66 and 28); mean at least 10 UMIs per cell).
- Per gene: maximum-likelihood beta-binomial fit of the C57 allele count given the total allele-informative count in
  each cell. The Beta distribution is the distribution of the true per-cell allele fraction once binomial sampling is
  removed.
- Four estimates of the fraction of cells beyond 2:1 around the gene's median ratio:
  - Snapshot: from the fitted Beta distribution directly.
  - Snapshot plus molecules: adds Poisson noise for a human cell holding TPM x 2 x 10^5 / 10^6 molecules of the gene
    (variance 4/N on the log ratio), using the gene's 10th-highest GTEx tissue TPM.
  - 6 h and 24 h averages: the log-ratio variance after a first-order filter with time constant 6 h or 24 h (a sensor
    that integrates over hours). The kept fraction of transcriptional variance follows the telegraph model with the
    published burst kinetics of the same cells (for an allele without kinetics, 57 of the 259 candidates in D1,
    and for all stem-cell genes, the fast-switching share g/(1+g) is used), and of molecule noise g/(1+g), with g the mRNA lifetime (measured
    half-lives in the same fibroblasts; SLAM-seq half-lives in stem cells) divided by the filter time. This assumes
    that all allele-specific variation is transient.
- A gene qualifies ("quiet") when at most 1% of cells lie beyond 2:1.
- Model-free check: in cells with at least 100 (or 50) allele-informative UMIs of a gene, the observed fraction of
  cells whose log2 ratio lies more than 1 from the gene's median, counting cells with zero UMIs from one allele as
  beyond; compared with the exact binomial expectation at the same depths.

## Inputs

All inputs are public. `fetch_data.sh` downloads them (or links a local mirror) and checks MD5 sums of fixed-release
files; run it from the repository root (`CHECK_ONLY=1` only checks that each URL answers). `DL` below means
`DATA/loh-allele-sensor/dl/`.

| Input | Version used | Location |
|---|---|---|
| D1 allele-split UMI counts, 682 F1 fibroblasts (Johnsson et al. 2022), `ss3_n682_fibs_umiCounts{C57,Cast}.csv` | sandberg-lab/lncRNAs_bursting, branch main (MD5 in fetch_data.sh), fetched 2026-12-23 | `DL/lncRNAs_bursting/` |
| D4 siRNA-screen allele-split UMIs and metadata (Johnsson et al. 2022), `.rds` read with pyreadr | same repository | `DL/lncRNAs_bursting/` |
| mRNA half-lives (actinomycin D, same fibroblasts) and mouse gene annotation GRCm38.p6 | same repository | `DL/lncRNAs_bursting/` |
| D2 and D3 allele UMI counts (Larsson et al. 2019) and mESC SLAM-seq half-lives | sandberg-lab/txburst, branch master (corrected C57 mESC file) | `DL/txburst/` |
| Burst kinetics of the D1 cells (Larsson et al. 2021) | sandberg-lab/aRME_and_bursting, branch main | `DL/aRME_and_bursting/` |
| GTEx v8 tissue TPM as redistributed by the Human Protein Atlas | HPA release 26, `rna_tissue_gtex.tsv.zip` | `DL/hpa_v26/` |
| GTEx v8 single-tissue eGene tables (49 tissues; lead-eQTL log2 aFC) | GTEx_Analysis_v8_eQTL.tar | `DL/gtex_v8_egenes/` |
| MGI mouse-human homology (HOM_MouseHumanSequence.rpt) | file of 2026-12-21 (live file) | `DL/mgi/` |
| HGNC complete set (Ensembl IDs, cytogenetic locations) | file of 2026-12-18 (live file) | `DL/hgnc/` |
| TCGA PanCanAtlas arm-level copy-number calls (Taylor et al. 2018) | PANCAN_ArmCallsAndAneuploidyScore_092817.txt | `DL/tcga_arms/` |

## Run order

`bash analysis/loh-allele-sensor/run_all.sh all` runs everything (downloads are cached; the compute steps run in one
SLURM job with `sbatch --wait`). `bash analysis/loh-allele-sensor/run_all.sh figures` rebuilds `numbers.json` and the
figures from `results/`. `python3 tools/check_repro.py loh-allele-sensor` deletes the outputs, re-runs the pipeline and
checks that `numbers.json` and every figure come out identical. Set `BB_PYTHON` to choose the interpreter (default
`python3`; it needs pandas, numpy, scipy, pyreadr and matplotlib). The analysis used Python 3.12 with pandas 3.0, scipy
1.16 and pyreadr.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads or links the inputs and checks MD5 sums | network, about 0.3 GB (GTEx tar 1.6 GB if no mirror) |
| `common.py` | shared estimators (imported) | |
| `01_gene_table.py` | human expression and balance filters, orthologs, imprinted and ribosomal-protein flags, half-lives, kinetics | in the SLURM job, 1 CPU, about 1 GB |
| `02_fit.py` | beta-binomial fit of every gene with at least 30 cells with 5 or more allele UMIs in D1 to D4; observed against expected tails and logit-normal fits for the human-filtered genes | in the SLURM job, 8 CPUs, about 1.3 GB, about 1 minute (one BLAS thread per process; without that pin it took 45 minutes) |
| `03_decide.py` | the four estimates, counts, sensitivities, model-free check, imprinted controls, simulation controls, replication, chromosome arms and TCGA arm loss | in the SLURM job, about 1 minute with 8 CPUs |
| `02_compute.sbatch` | runs steps 01 to 03 | SLURM |
| `04_numbers.py` | merges the number files into `numbers.json` and adds rounded values | interactive |
| `05_fig1.py`, `06_fig2.py` | Figures 1 and 2 | interactive |

## Outputs

- `numbers.json`: every number quoted in the web text, keyed by the script that produced it.
- `results/`: `candidates_D1.tsv` (all D1 candidate genes with fits and estimates), `rawcheck_D1.tsv`,
  `sensitivity.tsv`, `replication.tsv`, `controls_imprinted.tsv`, `simulation_D1.tsv`, `arms.tsv`,
  `gene_filters.json`, `decide.json`.
- Figures: `figures/fig1.{pdf,png}` and `figures/fig2.{pdf,png}`, copied to `site/assets/figures/loh-allele-sensor/`.

## Controls

- Positive control, imprinted genes: 7 of 8 imprinted genes with enough cells to fit (at least 30 cells with 5 or
  more allele-informative UMIs) in the main dataset lie beyond 2:1 in at least
  90% of cells (maternal genes from C57, paternal from CAST); in the reciprocal-cross control-siRNA fibroblasts, 6 of 6,
  with the strains reversed. (In the older female fibroblast set the imprinted fits are bimodal, with fitted means of
  0.34 to 0.64; they pass the 90% rule but the direction call there is not used.)
- Negative control, binomial null (exploratory): simulating each candidate's own per-cell depths with no extra variance, no gene is
  called noisy (largest fitted tail 0.018%).
- Planted tails (exploratory): true tails of 0.5% and 2% are recovered with medians of 0.49% and 1.91%; 220 and 225 of 259 genes are
  classified on the correct side of 1%, so calls near the threshold are uncertain.
- Model choice: a logit-normal mixing distribution agrees with the beta-binomial on all 259 snapshot calls.
- Pooled tail check: among 125,814 candidate cell-gene pairs with at least 20 UMIs, 34,229 cells lie beyond 2:1,
  against 37,625 expected from the fit and 8,564 from binomial sampling alone.
- Sensitivity: the 6 h count is 12 and 22 at 1 and 5 x 10^5 mRNAs per cell, 12 and 11 with fixed 9 h and 13 h
  half-lives, and 14 without burst kinetics. None of the 14 genes that qualify at 6 h has published kinetics for both
  alleles (12 have none), so their averaged estimates already use the fast-switching share, which is optimistic if
  these genes burst slowly; the no-kinetics sensitivity therefore tests only the other genes.

## What did not hold up or remains open

- The 6 h count (14) misses the 20 genes taken as the minimum for a broad design space; the 24 h count (56)
  is far above the 5 genes below which the premise would fail outright. The page reports the result as intermediate: few genes, mostly ribosomal.
- Replication failed in the two older-protocol datasets (1 of 5 and 2 of 7 evaluable quiet genes), which are about half
  as deep and noisier.
- The fitted snapshot tails of the 14 quiet genes (median 0.063%) are about 16 times smaller than the observed raw tails
  (median 1.0%), so the counts are optimistic for the quietest genes.
- Thirty candidates (5 ribosomal-protein genes) have very overdispersed fits. In the 27 with cells of at least 50 UMIs,
  a median of 71% of those cells are monoallelic (more than half of them for 21 genes), with the allele chosen
  independently per gene (median |r| between genes 0.05), and mostly the same genes are overdispersed in the other
  datasets (30 of 30 fitted in the control-siRNA fibroblasts). Bursting explains
  this poorly at these depths; it may be technical, in which case the quiet-gene count is a lower bound for them.
- The averaged estimates assume that all allele-specific variation is transient. No human allele-resolved single-cell
  UMI data were found; the sensor itself, and its ability to discriminate alleles at an endogenous SNP in both
  directions, are untested.
- The TCGA arm-level comparison is exploratory. Arm-level copy loss (relative to ploidy) does not always mean LOH, and patient heterozygosity at a usable SNP
  in each quiet gene was not assessed.
