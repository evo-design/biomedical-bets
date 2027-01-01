# A common AKR1A1 variant that weakens the enzyme, and blood polyols (akr1a1-polyols)

Genome-wide association studies of the plasma metabolome have found a strong association between a region of
chromosome 1p34 and blood erythritol and ribitol, two sugar alcohols (polyols) that the body makes from the pentose
phosphate pathway. This analysis asks which variant explains it. In the CLSA metabolome study, the erythritol and
ribitol association sits on one haplotype of about 0.6 Mb, and the only protein-altering variant on that haplotype is
*AKR1A1* p.Asn52Ser (rs2229540, c.155A>G). The Ser52 allele lowers AKR1A1 protein in plasma, serum, cerebrospinal fluid,
and liver, has no effect on *AKR1A1* mRNA in GTEx, and across 1,091 measured metabolites lowers ribitol and erythritol most
of all, as *Akr1a1* knockout mice lower plasma ribitol/arabitol and sorbitol. The bet is that reduced AKR1A1 function
lowers blood polyols, which would make AKR1A1 a candidate handle on them. The recombinant enzyme does not reduce
D-erythrose in vitro, so the page does not claim that AKR1A1 makes erythritol. The web page text is
`content/bets/akr1a1-polyols.json`.

## Inputs

All inputs are public and open access. `fetch_data.sh` downloads them; run it from the repository root
(`CHECK_ONLY=1` only checks that each URL answers). Locations follow `shared/paths.py`: `DATA` defaults to `data/`,
`PUBLIC` to `data/public/`, and `DL` below means `DATA/akr1a1-polyols/dl/`. Only public summary statistics are used.

| Input | Version used | Location |
|---|---|---|
| GWAS Catalog study table and curated associations | release of 2026-12-08 (`releases/2026/12/08/` on the EBI FTP site) | `DL/gwascat_20261208/` |
| CLSA plasma metabolome GWAS (Chen et al. 2023), harmonized summary statistics: 1,091 non-ratio metabolites at rs2229540; erythritol (GCST90199667, n = 8,167) and ribitol (GCST90199642, n = 8,128) across chr1:44.5-47.0 Mb | GWAS Catalog harmonized files, read by remote tabix | `DL/sumstats_pos/`, `DL/sumstats_region/` |
| GCKD plasma and urine metabolome GWAS (Schlosser et al. 2023), harmonized summary statistics at rs2229540 (nine traits, n = 3,858 to 4,959) | GWAS Catalog harmonized files | `DL/sumstats_pos/` |
| 1000 Genomes 30x phased genotypes, chr1:44.5-47.0 Mb, and the pedigree file | NYGC high-coverage panel, release 20220422 (Byrska-Bishop et al. 2022) | `DL/kg30x/` |
| GTEx v8 significant single-tissue cis-eQTLs for chr1_45566639_A_G_b38 | GTEx portal API v2 | `DL/gtex/` |
| Ensembl VEP annotation of rs2229540 | Ensembl REST, release 116 (the release current at download, recorded in `DL/ensembl/rest_release.json`) | `DL/ensembl/` |
| GENCODE gene annotation | release 44 (GRCh38) | `PUBLIC/raw/gencode_v44_annotation.gtf.gz` |
| UCSC hg38 reference genome | `hg38.fa` | `PUBLIC/hg38/` |

The INTERVAL and EPIC-Norfolk (Surendran et al. 2022), TwinsUK, and METSIM erythritol and ribitol studies have no full
summary statistics in the GWAS Catalog; their associations, and those of HCHS/SOL (Feofanova et al. 2020), are the
curated catalog rows (lead variant, reported allele, direction, and p value). A later whole-genome study that pools
HCHS/SOL with four other cohorts (Feofanova et al. 2023; GCST90299599 and GCST90300216) also has its erythritol and
ribitol leads on the haplotype with lower levels (rows in `results/catalog_haplotype_rows.tsv`); it is not drawn
separately in Fig. 2C because it shares participants with HCHS/SOL. In Fig. 2D a human direction is drawn from the sign
of the effect where p < 0.05.

## Run order

To run everything in order, use `bash analysis/akr1a1-polyols/run_all.sh all` (downloads are cached; SLURM steps are
submitted with `sbatch --wait`). `bash analysis/akr1a1-polyols/run_all.sh figures` rebuilds only `numbers.json` and
the figures from `results/`. `python3 tools/check_repro.py akr1a1-polyols` deletes the outputs, re-runs the pipeline,
and checks that `numbers.json` and every figure come out identical.

Set `BB_PYTHON` to choose the Python interpreter (default `python3`); `tabix` (htslib) must be on `PATH` or next to
the interpreter. The partition named in the `.sbatch` files belongs to our cluster. The analysis used Python 3.12 with
pandas 3.0, numpy 2.3, scipy 1.16, matplotlib 3.10, pyfaidx, and tabix from htslib.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` (through `01_fetch.sbatch`) | downloads the inputs above; `00_fetch_sumstats.py` reads the summary-statistic slices by remote tabix (8 threads) | SLURM, 4 CPUs, 8 GB, about 1 hour on first run (network bound), seconds when cached |
| `02_locus.py` | LD between rs2229540 and every variant with minor allele frequency of at least 0.5% in 525 European founders of 1000 Genomes; regional association for erythritol and ribitol aligned to the 1000 Genomes alternate allele; approximate conditional z on rs2229540; the r² ≥ 0.9 haplotype placed on GENCODE v44 genes and translated on every protein-coding transcript | SLURM step in `02_analysis.sbatch`, seconds |
| `03_metabolome.py` | rs2229540 (Ser52 allele) across the 1,091 CLSA metabolites; named polyol, sugar and sugar acid panel; gulonate test; glycemia check; GCKD replication | same job, seconds |
| `04_catalog.py` | GWAS Catalog rows for variants with r² ≥ 0.8 to rs2229540, with each reported effect converted to the direction for the Ser52 haplotype; rows whose trait name is generic ("Blood protein levels", "Serum metabolite levels") are classed by the protein or metabolite in the catalog's `P-VALUE (TEXT)` field | same job, about 15 s |
| `05_gtex_vep.py` | GTEx eQTL tissues per gene for rs2229540; VEP consequence, SIFT and PolyPhen | same job, seconds |
| `06_numbers.py` | merges the per-step number files into `numbers.json` and adds derived values | interactive |
| `07_fig1.py`, `08_fig2.py` | Figures 1 and 2 | interactive |

## Outputs

- `numbers.json`: every number quoted in the web text, keyed by the script that produced it.
- `results/`: `ld_rs2229540.tsv` (r and r² with rs2229540), `region_plot.tsv` and `region_assoc.tsv` (CLSA association
  with LD and conditional z), `haplotype_variants.tsv` (the r² ≥ 0.9 haplotype with consequences), `genes_region.tsv`,
  `clsa_rs2229540_metabolome.tsv` (all 1,091 metabolites), `gckd_rs2229540.tsv`, `catalog_haplotype_rows.tsv`,
  `gtex_rs2229540.tsv`, and the per-step `numbers_*.json`.
- Figures: `figures/fig1.{pdf,png}` and `figures/fig2.{pdf,png}`, copied to `site/assets/figures/akr1a1-polyols/`.

## Controls and checks

- Same signal: the CLSA erythritol lead (rs72692616) and ribitol lead (rs72688441) have r² of 0.98 and 1.00 with
  rs2229540; so do the leads reported by METSIM and by the urinary erythritol study labeled *TESK2* (0.98 and 0.94).
- One signal: observed z across the window follows the z expected from LD with rs2229540 alone (Figure 1C). After
  conditioning on rs2229540, no erythritol association remains at genome-wide significance.
- Specificity across the metabolome: the Ser52 allele was tested against all 1,091 non-ratio CLSA metabolites, with a
  Bonferroni threshold.
- Glycemia: glucose, fructose, mannose and 1,5-anhydroglucitol are not associated with the Ser52 allele.
- Expression: GTEx eQTLs of rs2229540 are listed for every gene; *AKR1A1* has none.

## What did not hold up or remains open

- No *AKR1A1* eQTL. The variant is a strong eQTL for the neighboring *CCDC163* in 33 tissues. A coding variant needs
  no eQTL, but the expression data do not support *AKR1A1* on their own.
- The gulonate test was inconclusive: the Ser52 allele does not change plasma gulonate or glucuronate, the product and
  substrate of AKR1A1's best known reduction.
- For ribitol, the conditional analysis leaves one low-frequency variant (rs11582488, 1.06 Mb away) at genome-wide
  significance. Its own association is weak (z = −1.25); the 1000 Genomes LD predicts z = −7.5, and its minor allele is
  about half as common in CLSA as in the reference. This is the pattern of an LD mismatch between reference and study,
  but a masked second signal cannot be excluded with summary statistics.
- The protein QTLs are mostly aptamer measurements, which a missense change can affect through binding rather than
  abundance. The liver study used mass spectrometry.
- Recombinant AKR1A1 shows no reductase activity with D-erythrose (Grimmett et al. 2025), so the mechanism is likely
  indirect. Knockout mice did not report erythritol.
- A Mendelian randomization study found no effect of erythritol on coronary artery disease (Khafagy et al. 2024), so
  any cardiovascular benefit of lowering polyols is unproven.
