# A spleen sink for CD8α-targeted particles (littoral-cd8)

Particles that make CAR-T cells inside the body, such as CD8-targeted lentiviral vectors and CD8-targeted lipid
nanoparticles, are steered to killer T cells through CD8. In people, the littoral cells that line the venous sinuses of
the splenic red pulp also carry CD8α (without CD8β or CD45), whereas the littoral cells of the macaques and other monkeys
tested carry no CD8 (Ogembo et al. 2012). This analysis measures how much CD8α human littoral cells hold, in situ and
per cell, relative to CD8 T cells, checks the species gap in RNA data, and turns the measurements into an estimate of
littoral CD8α relative to splenic, circulating, and whole-body CD8 T cells. In a MIBI-TOF image of human spleen, CD3-negative cells with low CD45 carry 16.9% of the CD8α
signal (control lymphoid cores 2.05% or less); per cell, littoral cells have 0.54 to 2.1 times the *CD8A* mRNA of splenic
CD8 T cells; in bulk spleen RNA the *CD8A* left unexplained by T-cell and NK-cell markers tracks littoral-cell genes
(40 of the top 50 partial-correlation genes peak in the HPA littoral cluster, against 6.4% of ranked genes with an HPA
spleen profile); and the
estimate puts littoral CD8α at 0.16 to 1.7 times that on splenic CD8 T cells, 4.0% to 42.3% of that on all CD8 T cells
in the body, and 2.4 to 25 times that on the much smaller circulating pool. The bet is that littoral cells capture a
sizable share of blood-borne CD8α-targeted particles in people, which macaque studies cannot show and CD8β-targeted
particles should largely avoid. The web page text is `content/bets/littoral-cd8.json`.

## Inputs

All inputs are public and open access. `fetch_data.sh` downloads them; run it from the repository root
(`CHECK_ONLY=1` only checks that each URL answers). Locations follow `shared/paths.py`: `PUBLIC` defaults to
`data/public/`, and `DL` below means `DATA/littoral-cd8/dl/` (default `data/littoral-cd8/dl/`).

| Input | Version used | Location |
|---|---|---|
| Human Protein Atlas single-cell clusters (`rna_single_cell_cluster.tsv.zip`), immune-cell RNA, normal-tissue IHC | v26 (v26.proteinatlas.org) | `PUBLIC/data/hpa/`, `DL/hpa/` |
| GTEx gene TPM by tissue, spleen and whole blood | v10 (RNA-SeQC 2.4.2), Google Cloud bucket `adult-gtex` | `DL/gtex_v10/` |
| Tabula Sapiens, spleen (raw counts, 10x and Smart-seq2) | CELLxGENE dataset version 5498457f-6a18-4766-b9a3-a2c8c4662703 | `DL/cxg/tabula_sapiens_spleen.h5ad` |
| Tabula Microcebus, spleen (2 endothelial cells; downloaded but not used on the page) | CELLxGENE dataset version 038459b5-a2d5-49be-afe7-a52db60f01a3 | `DL/cxg/` |
| Cynomolgus macaque spleen scRNA-seq, one animal (Qu et al. 2022) | GEO GSM5901088 | `DL/cyno_spleen/` |
| Mouse endothelial cells of 11 organs (Kalucka et al. 2020) | EBI Single Cell Expression Atlas, E-MTAB-8077 | `DL/mouse_ec/` |
| Bgee processed bulk RNA-seq (kallisto TPM) for studies with spleen and lymph node | Bgee 16.0: human ERP003613, chimpanzee and cynomolgus SRP051959, cynomolgus SRP096937 and SRP410543 | `DL/bgee/` |
| MIBI-TOF lymphoid tissue microarray, per-cell tables (Liu et al. 2022) | Zenodo record 5945388, `DataTables.zip` | `DL/mibi/` |
| Immune cell numbers of the reference adult man (Sender et al. 2023) | PNAS Dataset S2, sheets `cell_type_densities` and `numbers_by_cell_type` | constants in `10_inventory.py` (cited, not downloaded) |

Sender et al. Dataset S2 is not fetched by `fetch_data.sh`: the supplement could not be downloaded reliably from PNAS,
PMC or Europe PMC, so its four values (spleen T cells 1.135741e11, blood T cells 7.881499e9, spleen uncertainty factor
1.343124, and all T cells of the body 4.678386e11) are written into `10_inventory.py` as cited constants and listed in
`cited_numbers.tsv` with the ratios computed from them.

The Ensembl orthologue files come from the current Ensembl REST release (release 116 when the analysis was run, recorded
in `DL/ensembl/ensembl_info.json`). A later release could change the chimpanzee or cynomolgus gene IDs; step 05 then
fails when it cannot match them to the Bgee 16.0 gene IDs.

## Run order

`bash analysis/littoral-cd8/run_all.sh all` runs everything from the repository root: downloads (cached), steps 01-09
through SLURM (`run_step.sbatch`, `sbatch --wait`, at most four jobs at once), then steps 10-13 locally.
`bash analysis/littoral-cd8/run_all.sh figures` rebuilds only `numbers.json` and the figures from `results/`.
`python3 tools/check_repro.py littoral-cd8` deletes the outputs, re-runs the pipeline, and checks that `numbers.json`
and both figures come out identical. Set `BB_PYTHON` to choose the interpreter. The partition in `run_step.sbatch`
belongs to our cluster. The analysis used Python 3.12 with pandas 3, numpy 2, scipy, statsmodels, matplotlib, and h5py.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads the inputs above | network, about 3.3 GB |
| `01_hpa.py` | HPA v26: spleen clusters, the littoral cluster (spleen endothelial cluster with the most *STAB2*, c-14), *CD8A*, *CD8B*, *CD3E* and markers; *CD8A* in all 106 endothelial clusters; sorted immune cells; IHC calls | SLURM, 2 CPUs, under a minute |
| `02_gtex.py` | GTEx v10: spleen and blood *CD8A*:*CD8B* ratios; marker correlations; nested log-scale models (*CD8B*, NK score, *TRDC*, *STAB2*); blood-calibrated excess of splenic *CD8A* with a bootstrap over donors; within-donor Wilcoxon test of spleen against blood ratios (most spleen donors also gave blood) | SLURM, 2 CPUs, under a minute |
| `03_tabula_sapiens.py` | Tabula Sapiens spleen (10x): detection of *CD8A*, *CD8B*, *CD3E*, *TRAC* in *STAB2*-positive endothelial cells, CD8 T cells, NK cells and ambient-baseline cell types; per donor, leave-one-donor-out, decontamination check on the decontX-corrected counts that ship with the dataset (`layers/decontXcounts`; decontX is not rerun) | SLURM, 2 CPUs, 64 GB, under a minute |
| `04_nhp_mouse.py` | cynomolgus spleen scRNA-seq (no endothelial cells found; T-cell clusters, called on *CD3D* or *CD3E*, are the positive control for *CD8A* detection); mouse endothelial cells with at least 500 UMIs by organ (*Cd8a*, *Cd8b1*, *Stab2*; every cell of the sorted-endothelial matrix is kept, with no annotation filter) | SLURM, 2 CPUs, under a minute |
| `05_bgee.py` | Bgee 16.0: spleen-over-lymph-node *CD8A*:*CD8B* per study and species | SLURM, 2 CPUs, under a minute |
| `06_ts_percell.py` | Tabula Sapiens: per-donor *CD8A* per cell (UMIs and per 10,000 UMIs) in littoral cells against CD8 T cells | SLURM, 2 CPUs, 64 GB, under a minute |
| `07_gtex_share.py` | GTEx v10 within spleen: linear model with intercept splitting splenic *CD8A* between *CD8B*, *KLRF1* and *STAB2* terms; bootstrap; sensitivity (*CD8B2*, *TRDC*, *FHOD1*, *LYVE1*); controls (blood, shuffled *STAB2*, planted signal); the same model without an intercept, which fails the shuffled control | SLURM, 2 CPUs, under a minute |
| `07b_gtex_specificity.py` | GTEx v10 within spleen: expression-matched null for the *STAB2* share (genes within 1.5-fold of mean TPM); partial correlation of every gene (mean TPM above 0.5) with *CD8A* given *CD8B* and *KLRF1* on log2(TPM + 0.1); enrichment of the top 50, 100 and 200 genes for the HPA spleen cluster in which each gene peaks (Fisher test) | SLURM, 2 CPUs, under a minute |
| `08_hpa_share.py` | HPA v26: littoral against CD8 T-cell clusters, per cell (nCPM) and by read share | SLURM, 2 CPUs, under a minute |
| `09_mibi.py` | MIBI-TOF: per field, share of CD8α signal on CD3-negative, CD3-negative CD45-low and CD3-negative CD31-positive cells; per-cell CD8 ratio; CD3 bleed test; bootstrap of spleen sections against control cores; 90th, 95th and 99th percentile thresholds | SLURM, 2 CPUs, under a minute |
| `10_inventory.py` | littoral CD8α relative to splenic, circulating, and whole-body CD8 T cells from five measurements (an estimate by arithmetic; the *STAB2* row is kept in the table but flagged non-specific and not used) | interactive, seconds |
| `11_numbers.py` | collects every displayed number into `numbers.json` | interactive, seconds |
| `12_fig1.py` | Figure 1 (`figures/fig1.pdf`, `figures/fig1.png`, copied to `site/assets/figures/littoral-cd8/fig1.png`) | interactive, seconds |
| `13_fig2.py` | Figure 2, species and tissue specificity (`figures/fig2.{pdf,png}`, copied to `site/assets/figures/littoral-cd8/fig2.png`) | interactive, seconds |

## Outputs

- `results/`: one TSV table and one `*_numbers.json` per step (for example `mibi_fovs.tsv`, `ts_percell_donors.tsv`,
  `gtex_share.tsv`, `gtex_partial_all.tsv`, `gtex_share_null.tsv`, `hpa_share.tsv`, `inventory.tsv`, `bgee_species.tsv`).
- `numbers.json`: every number on the web page, from `results/*_numbers.json` plus a few derived values.
- `cited_numbers.tsv`: numbers on the page that come from papers, analysis parameters, or identifiers.
- `refs.tsv`: the page's references (checked with `shared/bibcheck.py`).
- `figures/fig1.{pdf,png}` and `figures/fig2.{pdf,png}`.

## Controls and checks

- Ambient RNA and doublets (Tabula Sapiens, HPA): B cells, plasma cells, neutrophils and myeloid cells detect *CD8A* in
  1.6% of cells (baseline) against 69.3% of littoral cells; littoral cells carry almost no *CD3E* or *CD8B*. Positive
  control: CD8 T cells detect both *CD8A* and *CD8B*.
- In situ protein (MIBI-TOF): lymph node, tonsil and thymus cores from the same slides are negative controls; the
  CD3-negative CD45-low share (median over sections) is 2.05% or less in every control core. A bleed test checks whether CD3 accompanies the
  CD8 signal of CD3-negative cells at the T-cell ratio (it does far less in spleen than in the controls). Thresholds at
  the 90th, 95th and 99th percentiles.
- Bulk split (GTEx, step 07): whole blood (no littoral cells) gives a small *STAB2* share (5.3%); shuffled *STAB2*
  gives 0.0% on average; a planted littoral component is recovered. These controls passed, but the expression-matched
  null of step 07b failed: 52% of 1,074 genes with mean TPM within 1.5-fold of *STAB2* take at least the 13.8% share
  that *STAB2* takes, so the *STAB2* share is not specific and is not used on the page or in the estimate. Positive
  control for the NK term: in blood, the NK score raises the variance explained from 82.1% to 93.1%.
- Specificity in bulk RNA (GTEx and HPA, step 07b): of the 50 genes whose partial correlation with *CD8A* (given
  *CD8B* and *KLRF1*) is highest, 40 peak in the HPA littoral cluster and 43 in an endothelial cluster, against 6.4%
  and 11.8% of all 14,638 annotated genes (Fisher P = 4.1e-39 and 3.0e-33); 74% of the top 100 and 58.5% of the top
  200 peak in the littoral cluster. Negative controls: red-pulp macrophage genes (*CD5L*, *SPIC*) rank at the 47th and
  28th percentiles of expression-matched genes and the B-cell gene *MS4A1* at the 13th, against 95th (*LYVE1*), 90th
  (*FHOD1*) and 83rd (*STAB2*) for littoral markers. Littoral cells express *LYVE1*, so it counts as a littoral marker.
- Specificity across tissues (HPA): of 106 endothelial clusters, only the splenic littoral cluster and one lymph node
  cluster with T-cell transcripts reach 20 nCPM *CD8A*; *STAB2*-rich clusters elsewhere have at most 2.7 nCPM.

## What failed or is missing

- The first, intercept-free version of the GTEx within-spleen split failed its shuffled-label control (a shuffled
  *STAB2* took 20.4% of splenic *CD8A*). It was replaced by a model with an intercept; both are in `gtex_share.tsv`.
- The MIBI-TOF spleen is one core from one donor (six serial sections, technical replicates), and the panel has no
  littoral marker. The CD3-negative share alone does not separate spleen from tonsil and thymus; the CD45-low share does.
  The data set's own phenotype calls label 53% of the splenic CD3-negative CD45-low CD8α-positive cells T cells and 0.8%
  endothelial (median over sections), probably because the calls use CD8. Fields with fewer than 50 B cells (for
  example tonsil field `Point10_R1C4` and five thymus fields) use a broader reference of B cells, macrophages, dendritic
  cells, fibroblasts and epithelial cells for the positivity thresholds; the CD45-low threshold uses only its B cells,
  macrophages and dendritic cells, because the CD45-negative fibroblasts and epithelial cells would pull it to zero.
- HuBMAP CODEX spleen data (many donors) could not be downloaded: the file server refused connections from our cluster.
- No macaque spleen single-cell data with endothelial cells could be reached (the one public cynomolgus sample has none;
  the NHPCA download server returned an error page), so the species gap rests on published immunohistochemistry and on
  bulk RNA from small studies.
- The inventory (step 10) is arithmetic on measured ratios and a published cell census. It assumes the same CD8
  fraction of T cells in spleen and blood and, for the RNA-based estimates, similar protein per transcript in littoral
  cells and T cells. It counts binding sites and leaves out blood flow (circulating T cells meet a particle at once,
  littoral cells only as blood passes through the red pulp). Its protein-based rows rest on one core of one donor. It
  says nothing about whether particles reach littoral cells.
- 72,965 MIBI-TOF cells in eight cores without a tissue label in the authors' tissue map are left out (a warning is
  printed).
