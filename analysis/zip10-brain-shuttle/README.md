# ZIP10 as a brain shuttle address (zip10-brain-shuttle)

Antibodies and enzymes cross the blood-brain barrier when they bind a receptor on brain capillary endothelium that
carries them through the cell. Almost all such shuttles use transferrin receptor 1 (TfR1); binders of INSR and IGF1R
also work. This analysis ranks cell-surface genes by abundance in adult human brain endothelium, and by specificity
over endothelium of other organs, in seven public data sets; tests how the ranking depends on the surface-gene set,
normalization and score; calibrates it on eight known shuttle receptors; and compares ZIP10 (*SLC39A10*) protein with
TfR1, INSR and IGF1R in two public proteomes of human brain microvessels and in mouse luminal and surface proteomes.

The bet: ZIP10, which ranks first (Human Protein Atlas) and third (Census nuclei, after LAT1 and CAT1) among
brain-endothelial surface genes once abundance and brain specificity are scored together, may serve as a shuttle
address. Nothing here tests transport: no data show that ZIP10, or a binder
of it, enters or crosses endothelial cells, and its protein in human microvessels is 1-4% of TfR1 (in the range of
INSR and IGF1R). The web text is `content/bets/zip10-brain-shuttle.json`.

## Inputs

All inputs are public. `fetch_data.sh` downloads them (run from the repository root; existing files are kept).
`DL` below means `DATA/zip10-brain-shuttle/dl/` (`DATA` defaults to `data/`, see `shared/paths.py`).

| Input | Version used | Location |
|---|---|---|
| Human Protein Atlas single-cell clusters, normal-tissue immunohistochemistry, subcellular location and protein class, brain single-nucleus cluster types | HPA release 26 (files of 10 Nov 2026) | `DL/hpa/` |
| Yang et al. 2022 vascular single-nucleus RNA-seq, 25 per-sample 10x matrices and the GEO sample table | GEO GSE163577 | `DL/yang/` |
| Garcia et al. 2022 vascular single-nucleus RNA-seq, count matrices and sample tables of two cohorts (R objects) | GEO GSE173731 | `DL/garcia/` |
| Prefrontal cortex vascular and parenchymal nuclei, dense raw counts matrix and cell metadata with the authors' labels | GEO GSE310554 | `DL/gse310554/` |
| CELLxGENE Census, human, primary cells, disease "normal": vascular endothelial cell types and erythroid precursors | Census 2025-11-08 (long-term support release) | `DATA/zip10-brain-shuttle/census/` (pulled by `05_census_pull.py`) |
| SURFY in silico human surfaceome (Bausch-Fluck et al. 2018), table S3 | 2018 | `DL/surfy/` |
| UniProt Swiss-Prot human: subcellular location, signal peptide, transmembrane, topology, lipidation, glycosylation | release 2026_04 | `DL/uniprot/` |
| HGNC complete set | file of 18 Dec 2026 | `PUBLIC/data/hgnc/` |
| Zhou et al. 2025 human brain microvessel proteome, supplementary table MOESM3 (34 samples, fmol/µg) | Scientific Reports 2025 | `DL/zhou2025/` |
| Ogata et al. 2024 SWATH-MS of human brain microvessel fractions, Additional file 2 (Tables S4, S6) | Fluids Barriers CNS 2024 (md5 cec2a763f4de8052d1fa9c0a196ad877) | `DL/ogata2024/` |
| Shi et al. 2025 in vivo luminal cerebrovascular proteome of young and aged mice, Supplementary Table MOESM3 | Nature 2025 | `DL/shi2025/` |
| Wu et al. 2026 mouse brain and peripheral endothelial surface proteomes, Supplementary Table 1 | bioRxiv 10.64898/2026.12.04.771231, v1 | `DL/wu2026/` |
| MGI mouse-human homology (`HOM_MouseHumanSequence.rpt`) | file of 23 Dec 2026 | `DL/mgi/` |

HGNC and MGI files change continuously; later downloads may differ slightly. The Wu et al. table carries no reuse
license, so it is downloaded for the analysis and not redistributed. The Ogata file we used was taken from the Europe
PMC supplementary-files archive of PMC11660552 on 24 December 2026 (md5 above). On 25 December 2026 neither scripted
route worked reliably (the publisher returned HTTP 503 to scripts; the Europe PMC archive returned an error, an empty
archive, or a very slow download). `fetch_data.sh` tries both and stops with a message if both fail; in that case
download Additional file 2 from the article page in a browser, save it as
`DL/ogata2024/12987_2024_609_MOESM2_ESM.xlsx`, and rerun (the script checks the md5).

## Run order

`bash analysis/zip10-brain-shuttle/run_all.sh all` runs everything from the repository root (downloads are cached).
The memory-heavy steps run in one SLURM job, `run_heavy.sbatch` (submitted with `sbatch --wait`; 20 to 60 minutes; the
partition names in it belong to our cluster). `run_all.sh figures` rebuilds only `numbers.json` and the figures from
existing `results/`. Interpreters: `BB_PYTHON` (Python 3.12 with pandas 3.0, numpy 2.3, scipy 1.16, matplotlib 3.10,
pyarrow 21, openpyxl), `CENSUS_PY` (an environment with `cellxgene_census` 1.18.0 and `tiledbsoma` 2.3.0, used only by
`05_census_pull.py`), and `BB_RSCRIPT` (R 4.4 with Matrix 1.7, used only by `04_garcia_pb.R`).

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads the inputs above | network, about 3.6 GB |
| `01_surface_universe.py` | three surface-gene sets (SURFY; UniProt cell membrane with an extracellular segment; HPA plasma membrane with a predicted membrane segment) and their union; UniProt topology of ZIP10 and the controls | interactive |
| `run_heavy.sbatch` step `census`: `05_census_pull.py obs` / `x i 4` / `merge 4` | Census cell metadata for vascular endothelial cell types and erythroid precursors; up to 200 cells per dataset x donor x tissue x cell type x assay x suspension x stage group (seeded draw); per-group sums of raw counts over 20,080 protein-coding genes in four shards (resumable chunks); gene presence per dataset. A cached download: each part is skipped when its output exists | SLURM; several hours when not cached |
| step `hpa`: `02_hpa.py` | HPA per-gene values: mean and maximum of the 3 brain endothelial clusters, highest and 90th-percentile peripheral vascular endothelial cluster (78 clusters, 28 tissues; eye and retina excluded), erythroid, B-cell and other blood-accessible clusters; IHC calls; brain single-nucleus cluster types | minutes |
| step `yang`: `03_yang_pb.py` | Yang 2022: endothelial and other nuclei per sample by marker rule; per-sample sums | about 10 minutes |
| step `garcia`: `04_garcia_pb.R human` / `humanHD` | Garcia 2022, both cohorts: the same marker rule and per-sample sums | about 15 minutes each |
| step `gse`: `03b_gse310554_pb.py` | GSE310554: authors' endothelial label; per-sample sums of endothelial and other nuclei, read line by line from the dense matrix (recomputed totals equal the authors' nCount_RNA) | about 10 minutes, 2 GB |
| step `census_pb`: `06_census_pb.py` | Census pseudo-bulks (dataset x donor x tissue_general x suspension x life stage, >= 20 cells, tissue_type "tissue" only), pooled per donor and tissue; per-gene brain medians over donors and peripheral tissue medians for adult nuclei and adult whole cells; erythroid precursors of adult marrow and blood | minutes |
| `04c_brain_snrna.py` | per-gene, per-sample and per-donor tables for Yang 2022 (all, control, Alzheimer's), Garcia 2022 (cortex; striatum control and Huntington's) and GSE310554 (all; vascular controls and cases; parenchymal controls) | interactive |
| `07_rank.py` | ranks of every surface gene in seven adult data sets under five surface sets and four scores, plus sensitivity subsets; calibration on 8 shuttle receptors (AUROC, permutation p with 10,000 random sets, seed 0); genes in the top 1% everywhere and their brain specificity | interactive, about a minute |
| `07b_census_leaveout.py` | leave-one-collection-out ranks for Census adult nuclei (the row with nothing left out must reproduce `07_rank.py`) | interactive, a few minutes |
| `08_sinks.py` | erythroid, B-cell and other peripheral expression relative to brain endothelium; base rate among surface genes at least as abundant as TfR1 | interactive |
| `09_protein.py` | ZIP10 and controls in the mouse luminal proteome (Shi 2025) and the brain-versus-peripheral endothelial surface proteome (Wu 2026); ZIP10 and TfR1 surface intensities in two cultured human brain endothelial cell types (Wu 2026); HPA immunohistochemistry | interactive |
| `09b_microvessel_proteomes.py` | ZIP10, TfR1 and the other controls in the two human brain microvessel proteomes (Zhou 2025, per sample; Ogata 2024, per fraction) | interactive |
| `10_numbers.py`, `11_fig1.py`, `12_fig2.py` | `numbers.json`; Figures 1 and 2 (`figures/fig*.{pdf,png}`, copied to `site/assets/figures/zip10-brain-shuttle/`) | interactive |

## Definitions

- Endothelial nuclei (Yang, Garcia): at least 300 genes and 500 UMI; at least 3 of 7 pan-endothelial markers detected
  (*CLDN5*, *FLT1*, *PECAM1*, *CDH5*, *VWF*, *EGFL7*, *ERG*); fewer than 2 UMI of each of *SNAP25*, *RBFOX3*, *SYT1*,
  *PTPRC* and *PDGFRB*. Other nuclei: at most 1 endothelial marker. GSE310554: the authors' "Endothelial" label; other
  nuclei are all other labels. Samples with fewer than 20 endothelial nuclei are dropped. The 12 marker genes are left
  out of every ranking.
- CP10K: summed counts / summed total counts x 10,000, per sample, donor or pseudo-bulk. Census totals are the per-cell
  `raw_sum` over all genes. Genes not measured in a Census dataset are treated as missing.
- Census donors count once: pseudo-bulks of one donor and tissue (for example the brain regions of one atlas, profiled
  as separate datasets) are pooled into one unit, summing counts and totals over the pseudo-bulks that measured each
  gene. Allen Institute donor IDs (H18.30.002) and BrainSpan IDs (HSB...) are matched across collections, other donor
  IDs within a collection. In adult nuclei the 441 brain pseudo-bulks become 347 donors (27 donors had more than one
  pseudo-bulk, together 121); peripheral tissues need at least 3 donors.
- Single-nucleus donors count once: after the 20-nuclei filter, the samples of one donor (hippocampus and cortex in
  Yang; caudate and putamen, or vessel-enriched and whole preparations, in Garcia; vascular and parenchymal
  preparations in GSE310554) are summed into one unit. Garcia and GSE310554 give donor IDs. Yang's GEO entry does not,
  but each file name carries a brain-bank code (`01_10_C`, hippocampus; `O1_1OC_Ctx`, cortex, with the letter O for
  zero), and each of the 8 cortex codes matches one of the 17 hippocampus codes with the same diagnosis. The 127
  samples of the four cohorts become 80 donors (46 donors had more than one sample).
- Abundance: HPA, mean nCPM of the 3 brain endothelial clusters (alternative: the highest cluster); Census, median CP10K
  over brain donors (alternative: mean); single-nucleus cohorts, median CP10K over donors (alternative: all
  endothelial nuclei pooled).
- Selectivity: log2((brain + c) / (highest peripheral endothelial value + c)), c = 10 nCPM or 0.1 CP10K; the composite
  is the mean of the percentile ranks of abundance and selectivity. Only HPA and Census have peripheral endothelium.
- Positive controls (the eight known shuttle receptors): *TFRC*, *INSR*, *IGF1R*, *SLC3A2*, *BSG*, *SLC2A1*, *ALPL*, *LRP1*.

## Outputs

- `numbers.json`: every number quoted in the web text, keyed by the script that produced it (`derived` holds values
  computed from several steps).
- `results/`: `surface_universe.tsv`, `topology.tsv`, `hpa_genes.tsv`, `hpa_ihc.tsv`, `hpa_brain_single_nuclei.tsv`,
  `yang_samples.tsv`, `gse310554_samples.tsv`, `*_genes.tsv`, `*_samples_values.tsv` and `*_donors_values.tsv` per data set, `census_adult_*`
  tables (per-gene, per-pseudo-bulk, per-donor and tissue medians), `census_erythroid_*`, `rank_robustness.tsv` (every data set x
  surface set x score), `rank_<dataset>_<score>.tsv` (top 200 genes and controls), `calibration.tsv`,
  `primary_ranks_selected.tsv`, `top1pct_all_selectivity.tsv`, `census_leave_one_collection_out.tsv`,
  `sinks_selected.tsv`, `luminal_proteome_selected.tsv`, `wu2026_bec_vs_pec_selected.tsv`, `zhou2025_per_sample.tsv`,
  `zhou2025_selected.tsv`, `ogata2024_selected.tsv`.
- `DATA/zip10-brain-shuttle/intermediate/`: per-sample pseudo-bulks (Yang, Garcia, GSE310554) and the Census
  pseudo-bulk matrix.
- `cited_numbers.tsv`: analysis parameters and identifiers that appear in the web text; `refs.tsv`: references
  checked with `shared/bibcheck.py`.

## Controls and caveats

- Calibration: in every data set, brain-endothelial abundance separates the 8 known shuttle receptors from other
  surface genes (AUROC 0.91 to 0.95); the composite does less well (0.82 in HPA, 0.81 in Census nuclei) because some
  shuttle receptors are higher in peripheral endothelium. This validates the ranking as a way to find abundant
  brain-endothelial surface genes; no positive control tests transport.
- Ambient RNA: ZIP10 is 7.2 to 9.8 times higher in endothelial than in other nuclei of the same donors.
- Robustness: ZIP10 stays in the top 1% in 89 of 100 variants of surface set, normalization and score across the
  seven data sets. In Census nuclei its composite rank is 3 (after *SLC7A5*/LAT1 and *SLC7A1*/CAT1, above all eight
  shuttle receptors); leaving out one Census collection at a time gives composite ranks of 1 to 6 (6 without the
  cross-disorder prefrontal atlas, 210 of the 441 brain pseudo-bulks; 1 without SEA-AD).
- Census adult whole cells (12 brain pseudo-bulks from 12 donors and 3 datasets) give a composite topped by neural transcripts and
  rank ZIP10 34th of 2,833 (uterine endothelium is its highest peripheral tissue there).
- Disease: in Yang 2022, ZIP10 is higher in Alzheimer's than in control donors; controls alone rank it 58th of 3,250.
- Protein: in both human microvessel proteomes ZIP10 is 1-4% of TfR1 and below TfR1 in every sample, close to INSR
  and IGF1R; in the mouse luminal proteome it ranks below all 8 detected controls. mRNA rank does not imply protein
  rank.
- Erythroid cells carry little ZIP10 RNA, but so do 39% of surface genes as abundant as TfR1 in brain endothelium, and
  ZIP10 has erythroid functions; low erythroid RNA is not used as evidence of safety.
