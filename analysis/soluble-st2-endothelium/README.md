# Soluble ST2 in human lung and kidney capillaries (soluble-st2-endothelium)

*IL1RL1* encodes ST2, the receptor for IL-33, in two main forms: the membrane receptor ST2L and soluble ST2 (sST2), a
secreted decoy that shares the extracellular domain. This analysis compares *IL1RL1* RNA in the capillary endothelial
cells of human and mouse lung and kidney (CZ CELLxGENE Discover aggregates), in bulk lung and kidney of human, mouse,
rat, and rhesus macaque relative to the endothelial gene *CDH5*, and splits human lung and kidney *IL1RL1* RNA into the
soluble and membrane forms (GTEx v8). In pooled single-cell data, 62.4% of human aerocytes and 46.5% of human general
capillary cells carry *IL1RL1* reads, against none of the matching mouse cells; human glomerular endothelium is 22.7%
positive and mouse 0.4%, while mouse mast cells (positive control) are 91.8% positive. Relative to *CDH5*, human lung and
kidney carry 51 and 33 times the mouse level, 97.3% of lung and 99.5% of kidney *IL1RL1* transcripts lack the membrane
exons, and lung levels in TPM do not depend on ventilation before death. In one common-pipeline comparison (exploratory), rat
and rhesus macaque lungs are as low as mouse lungs. The bet is that human alveolar and glomerular capillaries make
soluble ST2 RNA that rodent endothelium lacks. All measurements are RNA. The web page text is
`content/bets/soluble-st2-endothelium.json`.

## Inputs

All inputs are public and open access. `fetch_data.sh` downloads the files and calls `fetch_cellxgene.py`, which sends
the CELLxGENE queries and caches the responses. Run from the repository root (`CHECK_ONLY=1` only checks that each URL
answers). `OWN` means `DATA/soluble-st2-endothelium/` (`shared/paths.py`; `DATA` defaults to `data/`).

| Input | Version used | Location |
|---|---|---|
| GTEx gene TPM matrix, sample attributes, subject phenotypes (Hardy scale) | v8 open access | `OWN/gtex/` |
| GTEx portal API: gene medians (IL1RL1, IL18R1, CDH5, PECAM1), IL1RL1 transcript and junction medians | API v2, dataset `gtex_v8` (GENCODE v26) | `OWN/gtex_api/` |
| Tabula Muris Senis bulk RNA-seq, gene counts and metadata | GEO GSE132040 | `OWN/tms_bulk/` |
| Bgee processed RNA-seq (TPM): mouse, rat, rhesus macaque nine-tissue study; human Illumina Body Map 2.0 | Bgee 16.0, GSE41637 and GSE30611 | `OWN/bgee/` |
| CELLxGENE gene expression (WMG API v2) aggregates, normal tissue, human and mouse; all datasets and ten single datasets | snapshot 1762972271 | `OWN/cellxgene/` |

The CELLxGENE service reflects the current corpus; the cached responses (snapshot id stored in each file) were
retrieved on December 26, 2026. A fresh query may return slightly different counts.

## Run order

`bash analysis/soluble-st2-endothelium/run_all.sh all` runs everything (downloads are cached; steps 01 to 04 are
submitted to SLURM with `sbatch --wait`). `bash analysis/soluble-st2-endothelium/run_all.sh figures` rebuilds
`numbers.json` and the figures from `results/`. `python3 tools/check_repro.py soluble-st2-endothelium` deletes the
outputs, re-runs the pipeline, and checks that `numbers.json` and both figures come out identical. Set `BB_PYTHON` to
choose the interpreter. The partition named in `run_step.sbatch` belongs to our cluster.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh`, `fetch_cellxgene.py` | downloads the inputs above | network, about 1.8 GB |
| `01_gtex_isoforms.py` | GTEx medians; ST2L share of IL1RL1 transcripts; junction-level ST2L fraction | SLURM, seconds |
| `02_gtex_hardy.py` | lung and kidney cortex IL1RL1 by Hardy scale (ventilator, fast, slow death), Mann-Whitney tests | SLURM, about 2 minutes (streams the 1.6 GB matrix) |
| `03_bulk_species.py` | IL1RL1 / CDH5 in GTEx against Tabula Muris Senis, and per library in Bgee (human, macaque, rat, mouse) | SLURM, about 3 minutes |
| `04_single_cell.py` | share of IL1RL1+ cells by cell type, human and mouse, pooled and per dataset; marker genes of the surgical lung atlas's generic-label endothelial cells; mouse mast cells | SLURM, seconds |
| `05_numbers.py` | collects displayed values into `numbers.json` | interactive |
| `06_fig1.py`, `07_fig2.py` | Figures 1 and 2 (copied to `site/assets/figures/soluble-st2-endothelium/`) | interactive |

## Method in brief

- Single cell: the CELLxGENE service returns, per tissue and cell type (cell ontology with roll-up), the number of cells
  and the number with at least one read of the gene. Aerocytes = CL:4028003, general capillary cells = CL:4028002,
  glomerular endothelium = CL:0002188. Only normal tissue (PATO:0000461) is queried; ages and assays are pooled. The
  mouse lung dataset 047d57f2 ("developmental single-cell atlas of the murine lung", embryonic to adult stages) is from
  Zepp et al. 2021, Science (doi 10.1126/science.abc3172). The surgical Human Lung Cell Atlas (8c42cfd0) leaves 6,134
  lung endothelial cells at the generic label CL:0000115 (all endothelial cells minus the vascular-tree subtypes); their
  markers (*EDNRB* 81.8%, *HPGD* 85.9%, *APLNR* 1.3%, *IL18R1* 2.4%) mark them as mostly aerocytes, while the atlas's
  capillary cells (CL:0002144; *EDNRB* 8.4%, *IL18R1* 14.5%) resemble general capillary cells
  (`results/sc_hlca_endothelial_markers.tsv`).
- Isoforms: ST2L = ENST00000233954, the only full-length GENCODE v26 transcript with the transmembrane and TIR exons.
  Junction check: ST2L-only junction chr2:102343416-102347944 over the shared junction chr2:102343178-102343269.
- Bulk: ratios of tissue medians (GTEx TPM; Tabula Muris Senis counts per million, all ages) or per-library TPM (Bgee),
  with one-to-one orthologs (Ensembl) of *IL1RL1*, *IL18R1*, *CDH5*, and *PECAM1*.

## Controls and limitations

- Positive controls: mouse mast cells (91.8% *Il1rl1*+ over 6 tissues; 22,140 of the 23,112 cells are from embryonic
  tissue, and the 972 from the five other tissues are 64.5% positive) and mouse lung basophils (12.3%) show that the
  mouse gene is detected where it is expressed; the neighboring gene *IL18R1* is similar in human and mouse lung in raw units (48.4 TPM, 50.3 CPM) and less than threefold apart relative to *CDH5*.
- Ventilation: lung *IL1RL1* is similar in ventilator cases and fast deaths (153.7 and 127.7 TPM, P = 0.25), but
  *CDH5* is lower in ventilator lungs, so *IL1RL1* / *CDH5* is about twice as high there (1.42 against 0.73);
  fast deaths alone give 36 times the mouse ratio (51 times over all donors). `05_numbers.py` computes these from
  `results/gtex_lung_kidney_samples.tsv`.
- Limitations: RNA only; cross-platform bulk comparison; human kidney single-cell signal varies by dataset (42.9% of
  glomerular endothelial cells in one deceased-donor atlas, 1.6% to 5.6% of endothelial cells in three others); the
  common-pipeline comparison has one human donor per tissue and three animals per species; macaque single-cell data were
  not examined; measured against *IL18R1* instead of *CDH5*, the rat lung gap shrinks to about 7-fold (93-fold against
  *CDH5*), because rat lung *IL18R1* is also low; mice carry abundant circulating sST2 from other cells, so the claim is
  about the endothelial source.
