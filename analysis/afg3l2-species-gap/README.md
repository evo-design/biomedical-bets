# afg3l2-species-gap

Human and primate cells may need *AFG3L2* almost universally to grow, while mouse cell lines depend on it far less.
This folder scales the *AFG3L2* knockout effect across public CRISPR screens of human, monkey, and mouse cells, ranks
the human-over-mouse gap among common-essential genes, and checks that the human *AFG3L1P* locus cannot encode the
mouse backup subunit Afg3l1.

## Inputs (all public; `fetch_data.sh` downloads them into `data/afg3l2-species-gap/`)

| Input | Source | Used for |
|---|---|---|
| DepMap Public 24Q4 | figshare 27993248 | Chronos gene effect, dependency probability, model table, Achilles control genes, inferred common essentials |
| Sanger Project Score | essentiality_matrices.zip (02a_BayesianFactors.tsv) | BAGEL Bayes factors for 325 lines |
| BioGRID ORCS 2.0.19 | screen archives for mouse, human, and *Chlorocebus sabaeus* | mouse mTKO (1259-1270), other mouse screens (81, 82, 345, 578, 579, 1483, 2477, 2488), Martin et al. 2021 (2170, 2176), human TKO (16, 17, 27-29, 141-143, 1020-1029, 1857, 2061-2064), Vero E6 (2065) |
| MGI HOM_MouseHumanSequence.rpt | informatics.jax.org (copy of December 21, 2026; uncompressed sha256 f824a9b1...c424b3, checked by `fetch_data.sh`, which warns if a newer report differs) | one-to-one mouse-human mapping |
| Hart CEGv2 and NEGv1 | hart-lab/bagel, commit c6af217 | reference genes for scaling |
| RefSeq proteins | NP_473411.2, NP_081406.1, NP_006787.2 | genome check, identities |
| UCSC hg38 | shared `data/public/hg38/hg38.fa` | AFG3L1P and AFG3L2 windows |

## Run

    bash analysis/afg3l2-species-gap/run_all.sh all       # about 5 minutes of compute after downloads
    bash analysis/afg3l2-species-gap/run_all.sh figures

Scripts: `compute.sbatch` (extracts the screens used and the screen index from the ORCS archives) runs `01_screens.py` (scaling, DepMap,
Project Score, background ranks; it stops unless each score column used carries the score type named in
`common.SCORE_TYPE` in the ORCS screen index) and `02_locus.py` (tblastn and blastp); `03_numbers.py` writes `numbers.json`;
`04_figures.py` draws `figures/fig1`.

## Definitions

- **Scaled score**: per screen, (score - median NEGv1 gene) / (median CEGv2 gene - median NEGv1 gene), after mapping
  mouse genes to human through MGI classes with exactly one gene in each species. 0 is a typical nonessential gene,
  1 a typical core-essential gene; a line depends on a gene at 0.5 or more. DepMap Chronos scores are reported both as
  published (negated) and rescaled this way; Project Score lines are also scaled with DepMap's Achilles controls.
- **Line value**: mean over a line's screens (Lawson et al. screened each mouse line at two time points; JM8 and
  Ba/F3 each have two screens, and numbers.json lists their per-screen values).
- **Background gap**: for DepMap inferred common-essential genes with one-to-one mouse orthologs, median over the 23
  human TKO screens (genes scored in at least 80%, that is 19 of 23) minus median over the six mouse mTKO lines (genes
  scored in all six). The same gap is also ranked against DepMap (median over lines of the Hart-rescaled Chronos
  score) and against the Project Score (median of the Hart-scaled lines).
- **Genome check**: tblastn (E-value 1e-5, no SEG) of mouse Afg3l1 and human and mouse AFG3L2 against hg38
  chr16:89,960,001-90,010,000 (AFG3L1P) and chr18:12,300,001-12,400,000 (AFG3L2). A frame change is two HSPs adjacent
  on the query that touch or overlap on the genome (30 nt or less apart) in different frames.

## Outputs (`results/`)

`per_screen.tsv` (every scaled value), `dataset_summary.tsv`, `depmap_afg3l2.tsv`, `sanger_afg3l2.tsv`,
`screen_qc.tsv` (reference-gene counts and the held-out median of DepMap common essentials not in CEGv2, 0.53-0.79
across screens), `gene_medians.tsv`, `background.tsv`, `tblastn_hsps.tsv`, `tblastn_summary.tsv`,
`frame_changes.tsv`, `blastp_identity.tsv`.

## What does not hold up or is not tested

- Mouse lines are not indifferent in every library: the Martin et al. druggable-genome screens give 0.62 (4T1) and
  0.52 (CT26).
- Six mouse lines on the matched platform; Afg3l1 expression in them is not measured; no double knockout or rescue.
- The genome check covers the locus only (no genome-wide search for another intact copy).
- The background rank is exploratory, since *AFG3L2* stands out from many genes compared this way.
