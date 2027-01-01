# Guides that cut *RHOQ* processed copies (rhoq-retrocopy-guides)

*RHOQ* (TC10) is on DepMap's list of common essential genes: knocking it out depletes nearly every human cancer line
in CRISPR screens. Mouse lines screened genome-wide show no need for *Rhoq*, and RNA interference finds little need in
human lines. The human genome holds three unspliced (processed) copies of the *RHOQ* mRNA that the mouse genome lacks.
This analysis finds those copies, checks which DepMap guides against *RHOQ* can also cut them (allowing near-matches),
and compares guide by guide: every guide that strongly depletes human cells can cut at least one copy, and the two
that cannot deplete cells only weakly. The bet is that most of *RHOQ*'s apparent essentiality may come from the extra DNA
breaks at the copies. The web page text is `content/bets/rhoq-retrocopy-guides.json`.

## Inputs

All inputs are public and open access. `fetch_data.sh` downloads them (run it from the repository root;
`CHECK_ONLY=1` only checks that each URL answers). `DL` below means `DATA/rhoq-retrocopy-guides/` and `PUBLIC` the
shared public folder (`shared/paths.py`).

| Input | Version used | Location |
|---|---|---|
| DepMap gene effect and dependency, `CRISPRInferredCommonEssentials`, common essential and nonessential control genes, `Model.csv`, damaging and hotspot mutation matrices | DepMap Public 24Q4 (figshare 27993248) | `DL/depmap/` |
| Avana, KY, and Humagne-CD guide maps, guide-level log fold changes, `ScreenSequenceMap.csv`, `CRISPRInferredGuideEfficacy.csv` | DepMap Public 24Q4 | `DL/depmap/` |
| DEMETER2 combined RNAi gene dependency scores | v6 (figshare 6025238) | `DL/demeter2/` |
| Sanger Project Score binary dependency calls and scaled Bayes factors | Behan et al. 2019 essentiality matrices | `DL/sanger/` |
| BioGRID ORCS mouse screens | 2.0.19 | `DL/orcs/` |
| MGI `HOM_MouseHumanSequence.rpt` | copy of December 21, 2026 (MGI publishes only the current file; uncompressed SHA-256 f824a9b19408052b1f02fc0869e858e51979f1c7b787ffa9085996ae78c424b3, checked by `fetch_data.sh`) | `DL/mgi/` |
| GRCm39 (mouse), NHGRI mPanPan1 v2.1 (bonobo), NHGRI mPonAbe1 v2.1 (Sumatran orangutan), with assembly reports | NCBI RefSeq GCF_000001635.27, GCF_029289425.2, GCF_028885655.2 | `DL/genomes/` |
| hg38 | UCSC | `PUBLIC/hg38/hg38.fa` |
| GENCODE annotation and transcript sequences | v44 | `PUBLIC/raw/` |

## Run order

`bash analysis/rhoq-retrocopy-guides/run_all.sh all` runs everything (downloads are cached; the compute step is one
SLURM job submitted with `sbatch --wait`, or set `LOCAL=1` to run it in the current shell).
`bash analysis/rhoq-retrocopy-guides/run_all.sh figures` rebuilds `numbers.json` and the figures from `results/`.
`python3 tools/check_repro.py rhoq-retrocopy-guides` deletes the outputs, reruns the pipeline, and checks that
`numbers.json` and every figure come out identical. Set `BB_PYTHON` for the Python interpreter (default `python3`) and
`MINIMAP2` for the minimap2 binary (default `minimap2` on the path). The partition named in `compute.sbatch` belongs to
our cluster. The analysis used Python 3.12 with pandas 3.0, numpy 2.3, scipy 1.16, matplotlib 3.10, and pyfaidx 0.9,
and minimap2 2.31.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads the inputs above | network, about 9 GB plus hg38 |
| `01_copies.py` | aligns the *RHOQ* MANE Select mRNA (ENST00000238738) to the human, bonobo, orangutan, and mouse genomes; calls spliced alignments the gene and unspliced ones processed copies; compares every *RHOQ* guide with the gene and each human copy; checks every NGG site in the coding sequence against the copies | SLURM (`compute.sbatch`), 8 CPUs, 40 GB, a few minutes |
| `02_guides.py` | streams the three guide-level log fold change files; scales each library to its control guides; per-guide and per-line scores for the *RHOQ* guides; control guide sets (multi-site guides that hit only DepMap-intergenic, including intronic, or nonessential sites; single-site guides against essential and nonessential genes); the 196 lines in both Cas9 libraries | same job, about 5 minutes for the 3.4 GB Avana file |
| `03_gene_level.py` | DepMap gene effect and dependency, DEMETER2, Sanger, mouse screens (`mouse_screens.py`), the TP53 split, and liver lines | same job |
| `04_numbers.py` | collects the numbers shown on the page into `numbers.json` | interactive |
| `05_fig1.py`, `06_fig2.py` | Figures 1 and 2 | interactive |

`mouse_screens.py` lists the 22 mouse screens used (12 lines) and scales them. Inclusion rule: genome-wide CRISPR
knockout (CRISPRn) screens in BioGRID ORCS 2.0.19 of mouse cells grown in vitro, selected for proliferation or
survival (negative selection), without drug or other treatment, that report gene-level scores for all genes (screens
that list only hits are left out). Two screens of immortalized mouse chromaffin cells (imCC, Brie library) were checked and left out (`results/mouse_screens_left_out.tsv`, from
`mouse_screens.left_out`). Screen 2469 (Al Khazal et al. 2025, bioRxiv, doi:10.1101/2025.08.26.672429) is listed without a condition, but its log2
fold changes are identical, gene for gene, to those of screen 2920 (the published version, Al Khazal et al. 2026, iScience,
doi:10.1016/j.isci.2026.115885), which ORCS lists with an
*Sdhb* knockout query condition and describes this way: "genes with a significant positive score cause the double
mutant to grow better than expected." The authors describe the screen as finding genes that "differentially affect cell
proliferation in Sdhb-deficient versus normal imCCs." Both entries therefore compare two genetic backgrounds and do not
measure depletion over time. In line with this, the orthologs of the essential controls are not depleted: their median log2 fold change
is +0.45, against −0.11 for the nonessential controls, and 4.9% of them fall below the 5th percentile of the
nonessential controls, which is what chance gives (68% to 97% recall in the screens used). The *Rhoq* value in these
screens (log2 fold change +2.96) therefore says nothing about whether the cells need *Rhoq*. The druggable-genome screens
of Martin et al. 2021 (4T1 and CT26) are not genome-wide and report *Rhoq* not depleted (FDR 1.0). Checked against the ORCS 2.0.19 index on December 28, 2026.

## Definitions

- Copy: a minimap2 (`-x splice -N 30 -p 0.05`) alignment of the mRNA covering at least 15% of it. Spliced
  alignments are the parent gene; unspliced ones are processed copies. `results/copies.tsv` records the GENCODE genes a
  copy overlaps and, for processed copies inside a protein-coding gene, the exon or intron of that gene's MANE Select
  transcript they fall in (`host_mane_position`). The chr14 copy (49,599,633-49,601,225) lies in intron 1 of the *LRR1*
  MANE Select transcript ENST00000298288 (GENCODE v44 exon 1 ends at 49,599,203 and exon 2 starts at 49,602,370).
- Cas9 cutting: a site in the copy (plus 40 nt on each side, both strands) with at most 2 mismatches to the guide and
  an NGG PAM. KY guides have 19 nucleotides. Mismatch positions count from the 5' end of the guide, far from the PAM
  (position 20 of an Avana guide and position 19 of a KY guide sit next to the PAM).
- Cas12a cutting (Humagne, two guides per construct): a PAM in the enhanced AsCas12a set (TTTV, TTYN, VTTV, TRTV) and
  at most one mismatch, outside the six-nucleotide seed next to the PAM. A construct counts the union of its two guides.
- Guide scale: per library, 0 is the median of single-site guides against DepMap's nonessential controls and 1 the
  median of single-site guides against common essential controls (`AchillesNonessentialControls`,
  `AchillesCommonEssentialControls`). The global score scales the per-guide median log fold change over screens that
  pass DepMap's quality control (Avana screens also not excluded from the combined data set). The per-line score scales
  each screen by its own control medians and averages replicate screens of a line.
- Gene scale: DepMap gene effect is shown with its sign reversed, so that 1 is the typical common essential gene.
  DEMETER2 is scaled the same way, with the medians over genes of each control gene's median across lines; the raw
  DEMETER2 cutoff of -0.5 corresponds to 1.53 on that scale (04_numbers.py derives it from the per-line raw and scaled
  values in results/demeter2_rhoq.tsv), and 28.2% of lines score above 0.5 and 8.7% above 1. Sanger
  Bayes factors are scaled within each line by that line's medians over the essential and nonessential controls, and
  the median of *RHOQ*'s scaled value over lines is reported (numbers.json only). Mouse screens are scaled with the MGI one-to-one orthologs of the same controls (human genes in more
  than one MGI class are dropped).
- Mouse lines: the later time point for each line screened twice (Lawson et al. 2020) and the mean of replicate screens
  otherwise; recall is the share of essential controls above the 95th percentile of nonessential controls.
- TP53 status: damaging or hotspot TP53 mutation in DepMap's mutation matrices (mutant), otherwise wild type.

## Outputs

`results/copies.tsv` (every alignment kept, with overlapping GENCODE genes), `guide_sites.tsv` (best site of each guide
in each locus), `guide_copy_summary.tsv`, `cds_census.tsv`, `guide_scores.tsv`, `guide_per_model_{Avana,KY,Humagne}.tsv`,
`inert_guides*.tsv`, `control_guides_Avana.tsv`, `essential_single_guides.tsv`, `guide_same_models.tsv`,
`gene_level.tsv`, `mouse_screens.tsv`, `mouse_lines.tsv`, `mouse_screens_left_out.tsv`, `depmap_rhoq_by_model.tsv`, `demeter2_rhoq.tsv`,
`tp53_split.tsv`, `tp53_per_model.tsv`, `liver_models.tsv`; `numbers.json`; `figures/fig{1,2}.{pdf,png}` (copied to
`site/assets/figures/rhoq-retrocopy-guides/`).

## Controls

- Copy search: the same alignment finds the *Rhoq* gene in mouse and the gene in each ape genome as a spliced hit.
- Guide scale: the two scale anchors are DepMap's own control gene lists; DepMap gene effect for *RHOQ* (median 0.82
  on this scale) is reproduced from the published matrix.
- Multi-site cutting: Avana guides whose every perfect-match site carries DepMap's `INTERGENIC_*` label (which DepMap
  also gives to intronic sites; the chr14 *RHOQ* copy inside an *LRR1* intron is labelled `INTERGENIC_chr14`) or lies
  in a nonessential control gene,
  grouped by number of sites, show how much depletion cutting alone causes (Figure 2A). The same grouping is written
  for KY guides and for Humagne guide pairs (by the number of sites DepMap lists for the pair) in
  `results/inert_guides.tsv`; Humagne pairs with two sites, both harmless, barely deplete cells (median 0.00), against
  0.69 for the *RHOQ* pair with two sites, one of them a copy.
- Weak guides: the share of single-site guides against essential and nonessential controls that score below 0.3
  (Figure 2B) gives the chance that a guide that cannot cut the copies scores low only because it is inefficient.
- Same lines: the comparison of the Avana and KY guides is repeated in the 196 lines screened with both libraries.
- Mouse screens: each screen's recall of essential controls at the 95th percentile of nonessentials (68% to 97% per
  screen; the page quotes the per-line values, 80% to 97%, averaging replicate screens).
