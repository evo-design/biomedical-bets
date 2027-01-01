# CBS in primate and rodent kidneys (cbs-primate-kidney)

Cystathionine beta-synthase (CBS) starts the transsulfuration of homocysteine and is one source of hydrogen sulfide.
Rodent kidneys are rich in it, and rodents are the standard model for renal homocysteine handling and CBS-derived
hydrogen sulfide. This analysis compares kidney *CBS* mRNA between human, macaque, mouse, rat, and three other mammals in
every public dataset that has kidney and liver from the same animals. In a seven-species developmental series sequenced
with one protocol, adult human and macaque kidneys carry 0.93 and 1.28 RPKM against 90.9 in mouse and 101.9 in rat.
Within each study, human and macaque kidneys hold 0.8% to 4.0% of their own liver's *CBS* and mouse and rat kidneys 34%
to 99%. Scaled to eight proximal-tubule markers, primate kidney *CBS* is 0.003 to 0.027 and rodent 0.12 to 0.30, so the
gap is not a matter of tubule content. The analysis also shows that GTEx portal values understate human *CBS* 6- to
18-fold because GRCh38 falsely duplicates the *CBS* region. The web page text is `content/bets/cbs-primate-kidney.json`.

## Inputs

All inputs are public and open access. `fetch_data.sh` downloads them into `DATA/cbs-primate-kidney/` (`DATA` defaults
to `data/`, see `shared/paths.py`); existing files or links to cached copies are kept. Run it from the repository root
(`CHECK_ONLY=1` only checks that each URL answers).

| Input | Version used | Location under `DATA/cbs-primate-kidney/` |
|---|---|---|
| Cardoso-Moreira et al. 2019 developmental series: RPKM tables of human, macaque, mouse, rat, rabbit, opossum | ArrayExpress E-MTAB-6814, 6813, 6798, 6811, 6782, 6833 (BioStudies files) | `cm/` |
| Merkin et al. 2012 nine-tissue RNA-seq (GSE41637) as reprocessed by Expression Atlas: TPM quantiles per animal group | E-MTAB-2798 (cow), 2799 (rhesus), 2800 (rat), 2801 (mouse) | `expression_atlas/` |
| Tabula Muris Senis bulk RNA-seq gene counts and sample metadata | GEO GSE132040 | `tms_bulk/` |
| Rat BodyMap per-sample FPKM tables (read inside the GEO archive) | GEO GSE53960 | `rat_bodymap/` |
| Human Protein Atlas tissue RNA (HPA samples, HPA processing of GTEx release 10, consensus) and normal tissue staining | HPA release 26 | `hpa/` |
| GTEx portal median gene TPM per tissue | GTEx v8 (RNA-SeQC v1.1.9, GRCh38) | `gtex/` |
| Ensembl one-to-one orthologs of the eleven genes in five species (`orthologs_e75.tsv`, committed) | Ensembl release 75 archive BioMart, retrieved December 28, 2026 | none (this folder) |

The files were downloaded between December 22 and 26, 2026. Their MD5 checksums are in `checksums.md5`, and
`fetch_data.sh` checks every file against them at the end and stops on a mismatch. The Expression Atlas files of the
nine-tissue study are not versioned and are reprocessed from time to time, so its TPM values (and the macaque-to-mouse
fold) may change in a later download; the developmental series, GEO, HPA 26, and GTEx v8 files are fixed releases.

## Run order

`bash analysis/cbs-primate-kidney/run_all.sh all` runs everything (downloads are cached). `bash
analysis/cbs-primate-kidney/run_all.sh figures` rebuilds `numbers.json` and the figure from `results/`. `python3
tools/check_repro.py cbs-primate-kidney` deletes the outputs, re-runs the pipeline, and checks that `numbers.json` and
the figure come out identical. Every step is light (one core, under 3 GB, about 4 minutes in total, mostly file reading),
so nothing is sent to a cluster. Set `BB_PYTHON` to choose the interpreter (default `python3`). Python 3.12, pandas 3.0,
numpy 2.3, matplotlib 3.10.

| Step | What it does |
|---|---|
| `00_orthologs.py` | `check` (run by `run_all.sh all`, no network): every ortholog identifier in `common.py` is the release 75 one-to-one ortholog listed in `orthologs_e75.tsv`; `fetch` regenerates that table from the release 75 BioMart |
| `fetch_data.sh` | downloads the inputs above |
| `01_atlas.py` | developmental series: kidney and liver values of *CBS*, *CTH*, *ALB* and eight proximal-tubule markers in every sample; stage medians; adult medians; kidney-to-liver ratios; *CBS* scaled to tubule markers |
| `02_bulk.py` | the same quantities in the nine-tissue study, Tabula Muris Senis, the rat BodyMap, HPA and the GTEx portal; GTEx portal against HPA processing of GTEx data (GTEx release 10 in HPA 26) for the same tissues; HPA staining |
| `03_numbers.py` | collects the values quoted on the page into `numbers.json` |
| `04_fig1.py` | Figure 1 (copied to `site/assets/figures/cbs-primate-kidney/`) |

## Method in brief

- Genes are matched across species by Ensembl one-to-one orthologs (release 75, the annotation era of the developmental
  series); identifiers are listed in `common.py`, each is checked to be present in its table, and `00_orthologs.py`
  checks them against the release 75 BioMart table `orthologs_e75.tsv` (opossum *ALDOB* has two one-to-many copies and
  no one-to-one ortholog, so opossum uses seven tubule markers). Other datasets are
  matched by gene symbol (the rhesus *CBS* in Expression Atlas has no symbol and is matched by its Ensembl identifier).
- Adult stages: macaque 3 to 22 years, mouse day 63, rat days 42 and 112, rabbit days 84 and 186, opossum the two
  oldest stages, human liver teenager to senior. The developmental series has no human kidney older than school age, so
  human kidney uses the toddler and school-age samples (3).
- Kidney-to-liver ratio: kidney *CBS* over liver *CBS* in the same species and study (units cancel).
- Tubule scaling: kidney *CBS* over the geometric mean (0.1 added) of *LRP2*, *SLC34A1*, *SLC22A6*, *SLC5A2*,
  *HNF4A*, *ALDOB*, *GATM* and *MIOX* in the same samples, requiring at least six markers. The GTEx portal is left out
  of this comparison because its *CBS* values are deflated.
- Expression Atlas reports five quantiles per animal group; the middle one is used, with the median over strains.
  Tabula Muris Senis uses counts per million (mice aged 3 months or more); the rat BodyMap uses FPKM rescaled to one
  million per sample (6, 21 and 104 weeks); HPA uses normalized TPM.
- GTEx check: HPA TPM over GTEx portal median TPM in liver, kidney cortex, lung, and pancreas for *CBS*
  and *U2AF1* (both in the block GRCh38 falsely duplicates) and *CTH* and *ALB* (controls).

## Outputs

`results/atlas_long.tsv`, `atlas_stage_medians.tsv`, `atlas_adult.tsv`, `atlas_pt_scaled.tsv`, `bulk_values.tsv`,
`bulk_ratios.tsv`, `merkin_kidney_cbs.tsv`, `gtex_vs_hpa.tsv`, `hpa_ihc.tsv`; `numbers.json`; `figures/fig1.{pdf,png}`.

## Controls and caveats

- Proximal-tubule content: the human kidneys of the developmental series carry few tubule markers (geometric mean 38.9
  RPKM against 373 in macaque and 755 in mouse), so their raw *CBS* overstates the gap; tubule scaling corrects for this,
  and macaque kidneys with rodent-like tubule markers still carry primate-like *CBS*.
- Liver varies only about fourfold across species (81 to 297 RPKM in the developmental series), far less than kidney,
  so the kidney-to-liver ratio is not driven by liver.
- Two genes outside the falsely duplicated block (*CTH*, *ALB*) stay within threefold between GTEx portal and HPA
  processing (0.69 to 2.7), while *CBS* and *U2AF1* differ 6- to 87-fold. The comparison uses liver, kidney cortex,
  lung, and pancreas; brain is left out because HPA pools all GTEx brain regions into one value.
- All measurements are mRNA. HPA staining finds no CBS in kidney tubules, but antibody studies report CBS in human
  kidney tubules, and renal CBS activity has been measured in people. Protein and activity have not been compared across
  species here.
