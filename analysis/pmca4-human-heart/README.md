# PMCA4 relative to PMCA1 in human and rodent hearts (pmca4-human-heart)

Heart muscle carries two plasma membrane calcium pumps, PMCA1 (*ATP2B1*) and PMCA4 (*ATP2B4*). Reviews give their
ratio in the heart as roughly 1:1, and mouse work treats PMCA1 as the main cardiac isoform. This analysis measures the
PMCA4 share, PMCA4 / (PMCA4 + PMCA1), in human, mouse, rat, and other mammalian hearts across protein and RNA data:
one laboratory's proteomes of four species, seven further human and mouse heart proteomes, adult heart RNA of 18
mammals in Bgee, isolated adult human ventricular cells, CELLxGENE cardiomyocytes, long-read nuclei, and one bulk
study of five species. Human hearts come out far above mouse and rat hearts in protein and bulk RNA, and above mouse
in every kind of measurement that covers both, while pigs, dogs, cows, horses, and other primates resemble humans.
A control, the *MYH7* share of the two cardiac myosins, recovers the known human-rodent switch. The bet is that
rodent PMCA4 heart results may not transfer to people. The web page text is `content/bets/pmca4-human-heart.json`.

## Inputs

All inputs are public. `fetch_data.sh` downloads them (run from the repository root; existing files are kept).
`DL` below means `$BB_DATA/pmca4-human-heart/` (default `data/pmca4-human-heart/`).

| Input | Version used | Location |
|---|---|---|
| Linscheid et al. 2021, PLOS Biology, S1 to S4 Tables (files pbio.3001144.s002 to s005; MaxQuant protein groups, human, mouse, rat, and pig hearts) | journal supplement | `DL/linscheid2021/` |
| PRIDE processed tables: PXD083434, PXD043768, PXD042155, PXD086105 (human); PXD074772, PXD057325, PXD054712, PXD061636 (mouse) | files listed in `fetch_data.sh` | `DL/pride/` |
| Expression Atlas proteomics: E-PROT-62, E-PROT-141 (human), E-PROT-15 (mouse), E-PROT-114 (pig; scored in `results/` but not used on the page). E-PROT-62 reprocesses PXD008722 (Linscheid et al. 2020, 7 patients, from the same laboratory as Linscheid et al. 2021) | condition-level tables (one value per chamber or condition) | `DL/gxa/` |
| UniProt sequences of ATP2B1 to ATP2B4 and MYH6/MYH7 (human, mouse) | REST download, accessed December 27, 2026 (unversioned) | `DL/uniprot/` |
| Ensembl orthologue tables of ATP2B1, ATP2B4, MYH6, and MYH7 | REST download, accessed December 27, 2026 (current release, matched to Bgee 16 gene IDs; a changed ID makes `00_bgee_fetch.py` fail) | `DL/ensembl/` |
| Bgee processed RNA-seq read counts, adult heart libraries of 18 species (streamed by `00_bgee_fetch.py`; the 48 species-experiment pairs are listed in that script, and 42 have adult heart libraries after the stage filter in `04_bgee.py`, the human, chimpanzee, and rhesus macaque libraries of SRP058740, the human and mouse libraries of SRP145002, and the pig libraries of E-MTAB-5895 all coming from younger animals; GTEx is not used, and cat and sheep are left out because their gene IDs do not match the Ensembl orthologues) | Bgee 16.0 | `DL/bgee/bgee_heart_long.tsv` |
| GEO GSE204885, RSEM gene results of isolated ventricular cells and chamber tissue, and the sample sheet | GEO | `DL/gse204885/` |
| GEO GSE288222, long-read single-nucleus isoform matrix and GTF | GEO | `DL/gse288222/` |
| GEO GSE325522, raw counts of many organs of macaque, dog, pig, mouse, and rat | GEO | `DL/gse325522/` |
| CZ CELLxGENE Census, cardiomyocytes of human and mouse heart (pulled by `01_census_pull.py`) | release 2025-11-08 | `DL/census/` |

## Run order

    bash analysis/pmca4-human-heart/run_all.sh all       # downloads, Census pull, one compute job, numbers, figures
    bash analysis/pmca4-human-heart/run_all.sh figures   # numbers.json and figures from existing results/

`BB_PYTHON` is an interpreter with pandas, openpyxl, and matplotlib; `CENSUS_PY` one with `cellxgene_census` 1.18
(used only if the cached Census pull is missing). Steps:

| Script | What it does | Output (`results/`) |
|---|---|---|
| `00_bgee_fetch.py` | streams Bgee files, keeps heart rows of four genes | `DL/bgee/bgee_heart_long.tsv` |
| `01_census_pull.py` | Census cardiomyocytes with counts of ATP2B1, ATP2B4, MYH6, and MYH7 | `DL/census/` |
| `02_linscheid.py` | iBAQ PMCA4 share per chamber sample; MYH7 control; unique peptide counts | `linscheid_*.tsv` |
| `03_proteomes.py` | unique-peptide PMCA4 share in further proteomes; MYH7 control | `proteome_*.tsv` |
| `04_bgee.py` | share per library, median per experiment and species; within-series pairs | `bgee_*.tsv` |
| `05_gse204885.py` | share and purity markers in isolated cells and tissue | `gse204885_*.tsv` |
| `06_gse288222.py` | pooled share in cardiomyocyte-like long-read nuclei | `gse288222_summary.tsv` |
| `07_census.py` | pseudobulk share per dataset, assay, and suspension type (at least 50 cells) | `census_*.tsv` |
| `08_gse325522.py` | share per heart sample of five species (macaque, dog, pig, mouse, rat) | `gse325522_*.tsv` |
| `09_numbers.py` | collects every number shown on the page | `numbers.json` |
| `10_fig1.py`, `11_fig2.py` | figures (also copied to `site/assets/figures/pmca4-human-heart/`) | `figures/` |

## Definitions

- PMCA4 share = PMCA4 / (PMCA4 + PMCA1). Protein-group tables use the reported quantities (iBAQ for Linscheid et al.);
  peptide tables sum the detected peptides unique to one paralog (I and L identical) per sample and divide by the number
  of in-silico unique tryptic peptides per protein (7 to 30 residues, no missed cleavage, counted in full-length UniProt
  sequences; fragments are left out of this count but still count against uniqueness). RNA uses read counts, which are not scaled for
  transcript length; Bgee and GSE204885 shares on TPM are kept as a sensitivity check (`share_tpm`). Pooled QC
  injections (PXD083434), repeat injections of a sample already in the table (PXD042155, Replicate = Yes), and
  non-sample columns of DIA-NN tables are left out. In PXD042155 only protein groups naming a single ATP2B paralog are
  used.
- Bgee: only adult hearts are kept. Libraries recorded at embryonic to nursing, juvenile, or sexually immature stages,
  or at an age below adulthood for the species (`ADULT_YEARS` in `04_bgee.py`; under 18 years in humans), are left out;
  stages that give no age are kept.
- Single-pump samples: in peptide tables and most protein tables, a sample with PMCA4 alone scores 1 and one with PMCA1
  alone 0; in the PXD042155 table (author-normalized values with missing entries), samples missing either pump are left
  out. PXD042155 is reported as one set (donor and ischemic cardiomyopathy hearts); PXD054712 uses the vehicle group.
- Study and species values are medians over samples (proteomes), over libraries then experiments (Bgee), or over
  dataset, assay, and suspension groups (Census).
- Control: MYH7 / (MYH6 + MYH7), expected high in human ventricle and near zero in mouse; in peptide tables the
  unique-peptide intensities are summed without dividing by the number of such peptides.
- GSE204885: the isolated ventricular cells (donors P1 to P3) and the chamber tissue (donors P4 to P6) come from
  different people.

## Limitations

The share is a ratio and says nothing about total PMCA activity. Absolute values depend on the method: human whole
cells captured in droplets or microwells and long-read nuclei give low human values, while protein, bulk RNA, nuclei
with short reads, and adult cardiomyocytes picked one by one (modified STRT-seq) give high ones. The hand-picked and
droplet or microwell cells are all counted at transcript 3′ ends, so end-counting chemistry alone does not explain the
gap. Most human proteome samples come from diseased hearts, and the PXD042155 hearts with ischemic cardiomyopathy
(median 0.422, 4 quantified samples) sit close to the highest mouse values. PXD043768 holds left ventricles from
patients with advanced heart failure and from non-failing donor hearts. The Linscheid et al. iBAQ values include
peptides shared among PMCA paralogs, which MaxQuant credits to the protein group with more identified peptides
(PMCA4 in human, PMCA1 in mouse and rat; compare the Peptides and Unique peptides columns), so these tables likely
widen the human-rodent gap; the peptide tables are scored on unique peptides only.
