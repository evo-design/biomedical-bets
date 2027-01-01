# mammal-carried-missense: missense variants other mammals carry may more often test normal or, if pathogenic, alter splicing

The bet: when a human missense variant puts in the amino acid that another mammal carries as its normal residue, the
change may be more likely to spare the protein, and the carried variants that are pathogenic may more often act by
disrupting splicing. In *TP53*, *MSH2*, and *PTEN*, carried ClinVar variants of uncertain significance, conflicting, or
pathogenic classification score wild-type-like in saturation mutagenesis maps more often than other variants of the
same class; across 3,369 genes from cancer gene lists and TCGA missense hotspots, carried pathogenic or likely pathogenic missense variants more often have
splicing stated by a ClinVar submitter, a high SpliceAI score, or a position at an exon edge. AlphaMissense class
accounts for both signals (the splicing analyses with AlphaMissense strata are exploratory).

## Inputs (fetched by `fetch_data.sh` into `data/mammal-carried-missense/`; existing files are kept)

| File | Source | Version or date |
|---|---|---|
| `proteomes/<tag>.protein.faa.gz`, `<tag>.genomic.gff.gz` | NCBI RefSeq or GenBank annotation of 61 assemblies listed in `species.tsv` | accessions in `species.tsv` |
| `proteomes/Balaena_mysticetus__bowhead_whale_org.proteins.zip` | bowhead-whale.org protein set (2014 annotation) | 2014 |
| `mane/MANE.GRCh38.v1.5.*` | MANE v1.5 (NCBI and EMBL-EBI): summary, Ensembl proteins, Ensembl GTF, RefSeq mRNA GenBank | v1.5 |
| `clinvar/variant_summary.txt.gz`, `clinvar/submission_summary.txt.gz` | ClinVar tab-delimited release | weekly release of 2026-12-15 |
| `mavedb/urn:mavedb:*.csv` | MaveDB API score tables: TP53 Giacomelli 2018 (00000068-b-1) and median yeast transactivation (00001234-0-1), MSH2 Jia 2021 (00000050-a-1), MLH1 cellular abundance (00001218-a-1), PTEN Mighell 2018 (00000054-a-1) | December 27, 2026 |
| `alphamissense/AlphaMissense_hg38.tsv.gz` | AlphaMissense, Cheng et al. 2023 (Zenodo 8208688) | 2023 release |
| `hg38/hg38.fa` | UCSC hg38 (for SpliceAI) | hg38 |
| `geneset/hotspots_v2.xls` | cancerhotspots.org v2 (Chang et al. 2018), sheet SNV-hotspots | v2; MD5 c12cea615260ed24bb8f3bbe7121524a |
| `geneset/mc3.v0.2.8.PUBLIC.maf.gz` | TCGA MC3 public somatic mutation calls (GDC file 1c8cfe5f-e52d-41ba-94da-f15ea1337efc) | v0.2.8; MD5 639ad8f8386e98dacc22e439188aa8fa |
| `geneset/cancerGeneList.txt` | OncoKB cancer gene list (oncokb.org API) | downloaded December 26, 2026 (1,247 genes); MD5 862a000556998d142b68ed81ab088f79 |
| `geneset/hgnc_complete_set.txt` | HGNC complete set (previous and alias symbols) | release of December 18, 2026; MD5 c4e32e3ba2c6a3b8f82c681d1c4a7247 |

`genes.txt` lists the 3,369 genes, rebuilt and checked by `01b_gene_set.py` (one row per gene with its sources in
`results/gene_set.tsv`). They are the union of (1) the 212 cancerhotspots.org v2 genes with an SNV hotspot whose
reference residue matches the MANE Select protein; (2) the 2,432 genes with a TCGA MC3 missense hotspot, a residue
mutated in at least 5 patients with a Benjamini-Hochberg q below 0.01 under a binomial test against a uniform spread of
the gene's missense calls over its MANE Select protein (FILTER PASS, wga, or native_wga_mix; one count per patient and
protein change; m = total protein length of the genes with a call); (3) the 1,232 OncoKB cancer genes that are MANE
Select genes; and (4) HAS2, a residue-extraction control. Older symbols in cancerhotspots.org and MC3 are mapped to
current HGNC symbols when the mapping is unique. The MC3 hotspot rule admits many genes that are not known cancer genes
(for example ABCA4 and DYSF), so the set is broader than a list of cancer genes. OncoKB and
HGNC change their lists over time; the step stops if a fresh download changes the set. `species.tsv` lists the 62 mammal proteomes (59 species;
two assemblies each for beaver, naked mole-rat, and narwhal, combined per species).

## Run order (from the repository root)

```
DIAMOND=/path/to/diamond bash analysis/mammal-carried-missense/run_all.sh all       # fetch (cached), SLURM step, tests, figures
bash analysis/mammal-carried-missense/run_all.sh figures                            # figures from existing numbers.json
```

1. `fetch_data.sh`.
2. `compute.sbatch` (SLURM, 32 cores, under 96 GB; about one hour from scratch):
   - `01_prep_proteomes.py`: longest protein per annotated gene in each proteome; human MANE Select proteins.
   - `01b_gene_set.py`: rebuilds the gene set from its sources and checks it against `genes.txt` (needs the xlrd
     package to read the cancerhotspots.org table).
   - `02_diamond_rbh.sh`: DIAMOND (`--sensitive`, e-value 1e-5) forward and reverse searches.
   - `03_align_orthologs.py`: reciprocal best hits, global BLOSUM62 alignment to human MANE coordinates, and a per-residue
     window identity code (identity in a window of 15 residues).
   - `04_alleles.py`: ClinVar allele tables with carriage, saturation mutagenesis scores, submitter-text splicing flag,
     and exon-junction distance.
   - `05_spliceai_prep.py`, `06_spliceai.sh`: SpliceAI 1.3.1 on 13,854 alleles (its own virtual environment, built on
     first use from `SPLICEAI_PYTHON`, a Python 3.9 to 3.11).
   - `07_alphamissense.py`: AlphaMissense lookup and SpliceAI parsing.
3. `08_stats.py`: all tests, `numbers.json` and `results/tests.tsv`.
4. `09_fig1.py`, `10_fig2.py`: figures, copied to `site/assets/figures/mammal-carried-missense/`.

Intermediate files under `data/mammal-carried-missense/work/` (collapsed proteomes, DIAMOND tables, alignments,
SpliceAI output) are reused when present; delete `work/` to recompute them.

## Definitions

- Carried: at least one of 59 non-human mammal species has the alternate amino acid at the aligned position, the
  residue sits in a 15-residue window at least 50% identical to human, and all proteomes of the species that make a
  call there agree (for the three species with two assemblies, an assembly with a gap or a low-identity window makes
  no call, and the other decides).
- Saturation mutagenesis maps: an allele is wild-type-like when its score lies on the benign side of the midpoint
  between the median scores of the gene's benign and pathogenic ClinVar alleles in that map. Tests use the ClinVar
  pathogenic or likely pathogenic, conflicting, and uncertain classes, stratified by gene, map, and class; TP53 alleles
  enter once per TP53 map.
- Splicing tests: ClinVar pathogenic or likely pathogenic missense SNVs on the MANE Select transcript, codon-checked,
  with calls in at least 20 mammal species; the three index alleles of the hypothesis (MSH2 c.2320A>G
  and c.1979A>G, MLH1 c.842C>T) are excluded. Splicing stated: a non-negated submitter sentence reporting abnormal,
  aberrant, altered, or defective splicing, exon skipping, or a splicing defect. Exon edge: within 2 nt of the last base of an
  exon or the first base of the next at an internal junction, in coding coordinates (three bases on either side). SpliceAI: maximum of the four delta scores (window 50 nt), for every pathogenic
  allele in the 190 genes with at least one carried pathogenic allele, and 1,500 carried and 1,500 non-carried benign
  alleles from the same genes (random sample, seed 1).
- Odds ratios are Mantel-Haenszel estimates over the strata named in each test, with 95% confidence intervals.

## Outputs

- `results/mave_alleles.tsv.gz`, `results/mave_scored.tsv.gz`: four-gene alleles with carriage and map scores.
- `results/splice_alleles.tsv.gz`: pathogenic and benign alleles in the gene set with carriage and splicing marks.
- `results/gene_set.tsv`: the 3,369 genes with their source flags.
- `results/alphamissense.tsv.gz`, `results/spliceai.tsv.gz` (every allele selected for SpliceAI, with its gene and
  score), `results/tests.tsv`, `results/alleles_log.txt`, `results/input_sha256.tsv`.
- `numbers.json`, `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}`.

## What does not hold or is limited

- AlphaMissense class absorbs both signals: with AlphaMissense class added to the strata, carriage no longer predicts a
  wild-type-like score or a splicing mark.
- Within pathogenic alleles that AlphaMissense calls likely benign, carried ones are, if anything, less often
  splice-acting, so carriage does not mark splicing beyond what a benign protein prediction already marks.
- Specificity to pathogenic alleles is not shown: carried benign alleles are not more often SpliceAI-high.
- Splicing explains a minority of carried pathogenic alleles; for some, the only submitter sentence flagged is a
  generic one about consensus splice sites. `04_alleles.py` keeps every flagged sentence of every submission, and
  `08_stats.py` tallies the strongest kind of evidence among them for each carried, stated allele by keyword
  (`splicing.stated_carried_kind` and `stated_carried_by_kind` in `numbers.json`: RNA evidence, another cited study,
  SpliceAI score, inconclusive, or generic sentence only).
- Carriage calls rest on gene models and reciprocal best hits; identical paralogs (for example the histone H3.3 genes)
  tie in the best-hit step and are assigned arbitrarily but reproducibly.
- Species are related, so carried alleles are not independent events; the MLH1 abundance map does not separate benign
  from pathogenic ClinVar alleles and is uninformative.
