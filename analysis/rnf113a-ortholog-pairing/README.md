# Which mouse gene is RNF113A's ortholog (rnf113a-ortholog-pairing)

*RNF113A* is on DepMap's list of common essential genes: knocking it out depletes nearly every human cancer line.
Mice carry two copies, the X-linked *Rnf113a1*, which sits among the same neighboring genes as human *RNF113A*, and
*Rnf113a2*, a rodent-specific copy inside an intron of *Bbof1* on chromosome 12. Ensembl release 116, the new Ensembl
platform, and the Alliance of Genome Resources pair *RNF113A* with *Rnf113a2*, which mouse lines rarely need, so a
comparison that keeps one mouse gene per human gene would call *RNF113A* human-only essential. This analysis collects
the pairing in each orthology resource, checks gene order around each copy, and scores both copies in public mouse
knockout screens. The bet is that the apparent human-only essentiality may partly reflect the pairing. The web page
text is `content/bets/rnf113a-ortholog-pairing.json`.

## Inputs

All inputs are public and open access. `fetch_data.sh` downloads them (run it from the repository root;
`CHECK_ONLY=1` only checks that each URL answers). `DL` below means `DATA/rnf113a-ortholog-pairing/` and `PUBLIC` the
shared public folder (`shared/paths.py`).

| Input | Version used | Location |
|---|---|---|
| DepMap CRISPR gene effect and dependency, `CRISPRInferredCommonEssentials`, common essential and nonessential control genes | DepMap Public 24Q4 (figshare 27993248) | `DL/depmap/` |
| Sanger Project Score binary dependency calls and Bayes factors | Behan et al. 2019 essentiality matrices | `DL/sanger/` |
| BioGRID ORCS mouse screens | 2.0.19 | `DL/orcs/` |
| MGI `HOM_MouseHumanSequence.rpt` (homology classes, GRCh38 and GRCm39 coordinates) | copy of December 21, 2026 | `DL/mgi/` |
| Ensembl BioMart human-mouse orthologs (gene IDs, orthology type, percent identity) | releases 113, 114, 115, 116 (archive sites oct2024, may2025, sep2025, jun2026) | `DL/ensembl/biomart_human_mouse_ens*.tsv` |
| Ensembl Compara mouse-centered protein homologies (gene-order score, whole-genome alignment coverage, high-confidence flag) | release 116 | `DL/ensembl/` |
| New Ensembl platform human homology file (best hits only: homolog_rbbh and homolog_bbh; *Rnf113a1* is absent) | release 2026_04, dump of July 13, 2026 (md5 3e1716b490a71e155c0db4c08ead1315) | `DL/ensembl/new_platform_human_homology.tsv.gz` |
| Alliance of Genome Resources combined orthology, human-to-mouse rows | file of December 26, 2026 | `DL/alliance/` |
| HGNC HCOP human-mouse 15-column file | file of December 26, 2026 | `DL/hcop/` |
| NCBI Gene `gene_orthologs`, human-mouse rows | file of December 26, 2026 | `DL/ncbi/` |
| Ensembl CDS of *Rnf113a1* (ENSMUST00000046433) and *Rnf113a2* (ENSMUST00000183146) | Ensembl REST, December 26, 2026 | `DL/seq/` |
| GENCODE gene annotation | v44 | `PUBLIC/raw/gencode_v44_annotation.gtf.gz` |

The Alliance, HCOP, NCBI, MGI, and REST files are replaced at each release of those resources, so a later download
may differ. On December 27, 2026 the October 2024 Ensembl archive (release 113) did not answer; the export used was
retrieved the day before with the BioMart query written in `fetch_data.sh`.

## Run order

`bash analysis/rnf113a-ortholog-pairing/run_all.sh all` runs everything (downloads are cached; every step runs in the
current shell in a few minutes). `bash analysis/rnf113a-ortholog-pairing/run_all.sh figures` rebuilds `numbers.json`
and the figure from `results/`. `python3 tools/check_repro.py rnf113a-ortholog-pairing` deletes the outputs, reruns
the pipeline, and checks that `numbers.json` and the figure come out identical. Set `BB_PYTHON` for the Python
interpreter (default `python3`). The analysis used Python 3.12 with pandas 3.0, numpy 2.3, and matplotlib 3.10.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads the inputs above | network, about 1.4 GB |
| `01_orthology.py` | the mouse partners of *RNF113A* and *RNF113B* in every resource, with orthology type, identity, and Ensembl's confidence fields; counts of release 116 one-to-one pairs with a gene-order score of 0 and no alignment coverage | about 1.5 minutes |
| `02_synteny.py` | genes within 100 kb of each copy and where their orthologs lie; the head-to-head arrangement with *NDUFA1*; the mouse gene that contains *Rnf113a2* and the GENCODE genes inside its human ortholog | seconds |
| `03_screens.py` | DepMap and Sanger scores for *RNF113A* and *RNF113B*; both mouse copies in the 22 mouse screens (`mouse_screens.py`) | about 1 minute |
| `04_sites.py` | NGG Cas9 sites shared by the two mouse coding sequences | seconds |
| `05_numbers.py` | collects the numbers shown on the page into `numbers.json` | seconds |
| `06_fig1.py` | Figure 1 | seconds |

`mouse_screens.py` lists the 22 mouse screens used (12 lines, 7 studies) and scales them. They are every mouse screen
in the ORCS 2.0.19 index that is a pooled, genome-scale knockout screen with full gene scores available, scores
negative selection on cell proliferation in vitro, and adds no treatment beyond standard culture (interleukin 3 for
Ba/F3, LIF and serum for R1 embryonic stem cells). Untreated proliferation screens that report hits only (684, 685,
1714, 1716, 2551, 2552) cannot be scaled. One screen otherwise meets the rule and is left out: 2469 (Al Khazal 2025,
immortalized chromaffin cells, phenotype "viability"), whose essential-gene recall on the same scale is far below that
of the screens used (see Controls).

## Definitions

- Human scale: DepMap Chronos gene effect with its sign reversed (0 nonessential, 1 the median common essential gene);
  dependent at a dependency probability of 0.5 or more. Sanger Bayes factors are scaled with the medians of DepMap's
  common essential (`AchillesCommonEssentialControls`) and nonessential (`AchillesNonessentialControls`) control genes.
- Mouse scale: each screen's effect-size column (`-log10` of the MaGeCK score for JM8.F6, which reports no effect
  size), with 0 the median of MGI one-to-one mouse orthologs of DepMap's nonessential controls and 1 the median of
  those of its common essential controls. Human genes in more than one MGI class are dropped from the controls. Per
  line: the later time point for lines screened twice (Lawson et al. 2020) and the mean of replicate screens otherwise,
  over the screens that score the gene (`*_n_screens` in `mouse_lines.tsv`; JM8.F6 screen 578 does not score
  *Rnf113a2*).
  A line depletes a gene at a scaled score of 0.5 or more. Recall is the share of essential controls above the 95th
  percentile of nonessential controls.
- Gene order: genes whose MGI span overlaps the 100 kb on either side of a locus; orthologs through shared MGI classes.
- Ensembl confidence: `goc_score` (gene-order conservation, 0 to 100), `wga_coverage` (whole-genome alignment coverage
  of the pair, percent), and `is_high_confidence` as given in the Compara 116 file; the comparison set is every
  one-to-one pair between a mouse and a human gene in that file.
- Shared sites: 20-nt protospacers followed by NGG on either strand of one coding sequence, looked up among all
  20-mers of the other (exact, one mismatch, or more).

## Outputs

`results/orthology_calls.tsv`, `orthology_context.tsv`, `synteny.tsv`, `synteny_summary.tsv`, `human.tsv`,
`human_by_model.tsv`, `mouse_screens.tsv`, `mouse_lines.tsv`, `mouse_screens_excluded.tsv`, `shared_sites.tsv`;
`numbers.json`;
`figures/fig1.{pdf,png}` (copied to `site/assets/figures/rnf113a-ortholog-pairing/`).

## Controls

- Human paralog: *RNF113B*, a separate primate copy, is scored alongside *RNF113A* in both human screen collections.
- Ensembl confidence: the *RNF113A* pairing is compared with all 16,335 one-to-one human-mouse pairs in release 116.
- Mouse screens: recall of essential controls at the 95th percentile of nonessentials, 80% to 97% per line (replicate
  screens averaged, later time point for Lawson et al. lines) and 68% to 97% for single screens (JM8.F6 screen 578 is
  the low one; its replicate 579 recovers 92%). The excluded screen 2469 recovers 27% on log2 fold change and 13% on
  the MaGeCK negative score (`results/mouse_screens_excluded.tsv`).
- Gene order is read from MGI coordinates, independent of the sequence-based orthology calls it is compared with.
