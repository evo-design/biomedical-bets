# GPI dependency in cancers with low complex I protein (gpi-complex-i)

Complex I is the first enzyme of the mitochondrial respiratory chain. Complex I-mutant Hürthle cell carcinoma cells of
the thyroid are known to depend selectively on glycolytic enzymes, GPI and TPI1 among them (Frank et al. 2023). This
analysis asks whether cancer cell lines of other types whose complex I protein is low, without a mutation, share a
dependency on glucose-6-phosphate isomerase (GPI). In DepMap 24Q4, 25 of 1,103 CRISPR-screened lines have low protein
of NDUFS4, NDUFS7 or NDUFV2 (z < −2.5 in CCLE or ProCan proteomics). They come from 12 lineages, none has a genetic
loss of these genes, and none is a Hürthle line. Compared with lines of the same lineage, they depend more on *GPI*
(Chronos effect −0.391, t = −5.79), the most negative t of 17,916 genes, while the other glycolytic genes move much less.
The association replicates in DEMETER2 RNAi screens (t = −6.15) and follows a continuous complex I protein score in both
proteomic datasets. The pairing came out of a genome-wide scan, so the result is exploratory. The web page text is
`content/bets/gpi-complex-i.json`.

## Inputs

All inputs are public and open access. `fetch_data.sh` downloads them; run it from the repository root
(`CHECK_ONLY=1` only checks that each URL answers). Locations follow `shared/paths.py`: `DATA` defaults to `data/`,
`PUBLIC` to `data/public/`, and `DL` below means `DATA/gpi-complex-i/dl/`.

| Input | Version used | Location |
|---|---|---|
| DepMap Chronos CRISPR gene effects, model annotation, protein-coding expression (log2 TPM+1), gene-level relative copy number, somatic mutations | DepMap Public 24Q4 (figshare 27993248) | `PUBLIC/data/depmap_24q4/` |
| DepMap loss of heterozygosity, inferred growth rates, inferred common essential genes, gene table (HGNC symbols and UniProt IDs) | DepMap Public 24Q4 | `DL/depmap_24q4/` |
| CCLE proteomics (Nusinow et al. 2020) | Gygi lab `protein_quant_current_normalized.csv.gz` | `DL/ccle_prot/` |
| ProCan-DepMapSanger proteomics (Gonçalves et al. 2022) | averaged matrix, 8,498 proteins (figshare 19345397) | `DL/procan/` |
| DEMETER2 combined RNAi gene dependency scores (McFarland et al. 2018) | DEMETER2 data v6 (figshare 6025238) | `DL/demeter2/` |

## Run order

`bash analysis/gpi-complex-i/run_all.sh all` runs everything (downloads are cached; the SLURM step is submitted with
`sbatch --wait`). `bash analysis/gpi-complex-i/run_all.sh figures` rebuilds only `numbers.json` and the figures from
`results/`. `python3 tools/check_repro.py gpi-complex-i` deletes the outputs, re-runs the pipeline, and checks that
`numbers.json` and both figures come out identical.

Set `BB_PYTHON` to choose the Python interpreter (default `python3`). The partition named in the `.sbatch` file belongs
to our cluster. The analysis used Python 3.12 with pandas 3.0, numpy 2.3, scipy 1.16, matplotlib 3.10, and pyarrow.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads the inputs above | network, about 3.4 GB |
| `01_extract.py` | builds the per-line table `DATA/gpi-complex-i/extract/lines.tsv`: protein z scores per dataset (DepMap lines with RNA, copy-number and mutation data; proteins measured in at least 80% of them), the 25-line call (NDUFS4, NDUFS7 or NDUFV2 z < −2.5, or a genetic loss of these genes), the broad call (any complex I subunit z < −2.5), genetic loss of nuclear complex I subunit genes and mitochondrial ND genes, per-line counts of protein-low calls, mean complex I subunit z scores, and growth rates; writes the CRISPR and DEMETER2 matrices for later steps | SLURM (`01_compute.sbatch`, with step 02), 4 CPUs, 48 GB, about a minute |
| `02_analysis.py` | every regression: the main contrast, glycolytic genes in both sets, genome-wide scans for both sets, a within-lineage permutation null (2,000 shuffles) for the most negative t over all genes, robustness fits, leave-one-lineage-out, genetic routes, DEMETER2 (with a genome-wide RNAi rank), the continuous protein score, and the protein-level checks of each call | same job, under a minute |
| `03_numbers.py` | merges `results/numbers_02.json` into `numbers.json` and adds derived values | interactive |
| `04_fig1.py`, `05_fig2.py` | Figures 1 and 2 | interactive |

Model used throughout: ordinary least squares of a gene effect on the call, with indicators for lineages that have at
least 10 lines in the set analysed (others pooled), the inferred growth rate (z-scored, missing values filled with the
lineage median) and a missing-growth indicator; covariates are rebuilt within every subset. The RNAi model uses lineage
indicators only.

## Outputs

- `numbers.json`: every number quoted in the web text, keyed by the script that produced it.
- `results/`: `unit_low_lines.tsv` and `unit_low_lineages.tsv` (the 25 lines), `glycolysis_t.tsv`,
  `genomewide_unit.tsv` and `genomewide_any_nduf.tsv` (all 17,916 genes), `genomewide_unit_demeter2.tsv`,
  `permutation_min_t.tsv`, `robustness.tsv`, `continuous_score.tsv`, `protein_checks.tsv`, and `lines_gpi.tsv`
  (per-line table read by the figure scripts).
- Figures: `figures/fig1.{pdf,png}` and `figures/fig2.{pdf,png}`, copied to `site/assets/figures/gpi-complex-i/`.

## Complex I subunit set

"Complex I subunits" means the 37 nuclear-encoded subunits (HGNC symbols NDUFA1-A3, A5-A13, NDUFAB1, NDUFB1-B11,
NDUFC1-C2, NDUFS1-S8, NDUFV1-V3). Assembly factors (NDUFAF*), NDUFA4 and NDUFA4L2 (cytochrome c oxidase), and the
pseudogenes, antisense, divergent, and readthrough transcripts that share the NDUF prefix in the copy-number table are
excluded. Of the 37, 35 pass the 80% coverage rule in CCLE and 32 in ProCan (36 in either).

## Controls

- Genome-wide specificity: the same model fitted to all 17,916 genes; *GPI* is first, and the other glycolytic genes are
  weak (*PFKP* t = −3.52 is the strongest of those tested; *GAPDH*, *TPI1*, *PGK1* and *ENO1* between −1.60 and −0.29).
  The tested list holds one isoform for most steps; outside it, *HK1* ranks 23rd (t = −3.73, effect −0.10).
- Comparison lines with a measurement: the 1,078 comparison lines include 512 without any NDUFS4, NDUFS7, or NDUFV2
  protein measurement; restricted to the 591 measured lines, *GPI* stays first of 17,916 genes (effect −0.43, t = −6.36).
- Scan-wide null: shuffling the 25-line call within lineage 2,000 times and recording the most negative t over the 17,087
  genes without missing values. In 62 shuffles (3.1%) some gene reached GPI's t.
- Screen and proteome artifacts: adding each line's share of measured proteins called low (averaged over the proteomic
  data sets that measured it, with an indicator for each data set) and its mean effect on common essential genes
  strengthens the *GPI* estimate (t = −6.12) and leaves *GAPDH* null (t = −0.66).
- Lineage and patient structure: one line per patient, solid lineages only, no thyroid, no thyroid or blood, and each
  lineage left out in turn (t from −6.19 to −3.48; removing the five lung lines is the largest change).
- Second assay: DEMETER2 RNAi (18 low lines of 643, t = −6.15; 16 of the 18 are also CRISPR-screened low lines).
- Graded relation: a continuous mean complex I subunit protein score in CCLE and ProCan, with and without the 25 called
  lines.
- What the call measures: other complex I subunits are low in the called lines in both datasets.

## What did not hold up

- The pairing of complex I with GPI came out of an exploratory scan over many candidate deficiencies.
  The permutation covers the genome-wide search for this one call only.
- Statements that complex I-low lines also depend on "other glycolytic enzymes" hold only for the broad definition (107
  lines low in any complex I subunit: *GAPDH* t = −3.93, *ENO1* −3.73, *PKM* −3.54). In ProCan, the continuous score also tracks
  several other glycolytic genes, so specificity for GPI there is weak.
- Lines with genetic loss of complex I genes (13 nuclear, 10 mitochondrial) show no GPI dependency. In ProCan these
  calls lower complex I protein much less than the protein-low call, but the 3 nuclear-loss lines measured in CCLE
  come close to the protein-low level (the 2 mitochondrial-loss lines there less so), a direct though small-sample
  tension with the hypothesis. LikelyLoF variants classed as benign in ClinVar (VEP ClinVar field), chiefly the common
  mtDNA start-codon polymorphisms MT-ND1 m.3308T>C and MT-ND5 m.12338T>C, are not counted as loss of function.
- A Sanger Project Score replication quoted in earlier notes was not recomputed and is not used.
- No respiration data were used; low complex I activity in the 25 lines is inferred from protein levels.
