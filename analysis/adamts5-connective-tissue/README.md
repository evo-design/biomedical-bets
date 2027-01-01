# ADAMTS5 and connective tissue (adamts5-connective-tissue)

ADAMTS5 is the main aggrecanase of cartilage and a target of drugs meant to slow osteoarthritis. A common haplotype
about 297 kb upstream of *ADAMTS5* on chromosome 21 has published associations with pelvic organ prolapse and
Dupuytren's disease. This analysis orients that haplotype by its effect on *ADAMTS5* expression (GTEx v8) and reads its
associations in public summary statistics. In FinnGen R12, each copy of the *ADAMTS5*-lowering allele (rs235929-G)
raises the odds of female genital prolapse by 7.1% (OR 1.071, 95% CI 1.047–1.095), abdominal wall hernia by 6.2%
(1.062, 1.040–1.084) and umbilical hernia by 7.9% (1.079, 1.050–1.109). These are its only genome-wide significant
associations among 2,470 FinnGen endpoints. Hernia associations point the same way in Pan-UK Biobank, a cohort separate
from FinnGen, and osteoarthritis associations are close to null. The bet is that long-term systemic ADAMTS5 inhibitors
may slightly raise the risk of hernia, prolapse, and Dupuytren's contracture. The effects are small. The web page text
is `content/bets/adamts5-connective-tissue.json`.

## Inputs

All inputs are public, open-access summary statistics or public web APIs (no login or data access agreement).
`fetch_data.sh` downloads them; run it from the repository root (`CHECK_ONLY=1` only checks that each source answers).
Locations follow `shared/paths.py`: `DATA` defaults to `data/`, `PUBLIC` to `data/public/`, and `DL` below means
`DATA/adamts5-connective-tissue/dl/`. Large per-endpoint files are not downloaded whole; `tabix` reads only the region
needed from the remote bgzipped file. Total download is about 90 MB.

| Input | Version used | Location |
|---|---|---|
| GENCODE gene annotation | release 44 (GRCh38) | `PUBLIC/raw/gencode_v44_annotation.gtf.gz` |
| GWAS Catalog, UCSC hg38 `gwasCatalog` table | file of 2 December 2026 (1,151,187 rows; latest publication 26 October 2026; md5 `dd32652a0bb3d631fe64d5454534e017`); UCSC replaces this file, so later downloads may differ | `DL/ucsc/` |
| FinnGen summary statistics | release R12 (GRCh38), manifest plus region ±1 Mb around *ADAMTS5* for 13 endpoints, and the *HMGCR* region for type 2 diabetes | `DL/finngen_r12/` |
| FinnGen phenome-wide results for rs235929 (21-27264365-G-C) | R12 browser API | `DL/finngen_r12/phewas_21-27264365-G-C.json` |
| Pan-UK Biobank summary statistics | `sumstats_release` (GRCh37), phenotype manifest plus region queries for ICD-10 K40, K42, K43, N81 and phecodes 550, 728.71, 740 and 250.2 (both sexes) | `DL/panukb/` |
| GTEx single-tissue eQTLs and per-variant effects | v8 (`gtex_v8` dataset of the portal API v2) | `DL/gtex_v8/` |
| 1000 Genomes phased genotypes | phase 3 (20130502 release, GRCh37), chr21:28,630,000-28,650,000 and the sample panel | `DL/1kg/` |
| ClinicalTrials.gov record NCT03595618 | API v2, posted results | `DL/ctgov/` |

The GWAS Catalog snapshot, the GTEx and ClinicalTrials.gov API responses and the FinnGen browser response are cached
on first download and read from the cache afterwards.

## Run order

`bash analysis/adamts5-connective-tissue/run_all.sh all` runs everything in order: `fetch_data.sh` (cached), the five
analysis steps as one SLURM job (`sbatch --wait 01_05_compute.sbatch`), then `06_numbers.py` and `07_figures.py`.
`bash analysis/adamts5-connective-tissue/run_all.sh figures` rebuilds only `numbers.json` and the figures from
`results/`. `python3 tools/check_repro.py adamts5-connective-tissue` deletes the outputs, re-runs the pipeline, and checks
that `numbers.json` and every figure come out identical. Set `BB_PYTHON` to choose the interpreter (default `python3`).
The partition in the `.sbatch` file belongs to our cluster. The analysis used Python 3.12 with numpy 2.3, pandas 3.0
and matplotlib 3.10, and htslib 1.22 for `tabix`.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads or region-queries the inputs above, then runs `00_fetch_api.py` | network, about 90 MB, a few minutes |
| `00_fetch_api.py` | GTEx v8 portal API (tissue list, significant eQTLs for *ADAMTS5* and *ADAMTS1*, per-variant effects of rs235929 in 49 tissues and of five other haplotype variants in ovary, testis and fibroblasts) and the ClinicalTrials.gov record; failed calls are logged and recorded | network, under a minute |
| `01_gwas_catalog.py` | GWAS Catalog rows within 1 Mb of *ADAMTS5* (GENCODE v44), osteoarthritis rows on chromosome 21, the nearest genome-wide osteoarthritis row, and the published prolapse and Dupuytren's rows at the haplotype, inverted to the *ADAMTS5*-lowering allele | SLURM step, 1 CPU, 4 GB, about 20 s |
| `02_gtex.py` | allele orientation from the ovary eQTL; rs235931 (absent from GTEx v8) oriented by phase with rs235929 in 503 1000 Genomes European samples, with a hard stop if the two orientations disagree; linkage disequilibrium among the six variants; tissue table for rs235929 with Bonferroni correction over the tissues tested | SLURM step, seconds |
| `03_finngen.py` | odds ratios per lowering allele for 13 endpoints, region leads, per-variant concordance, phenome-wide ranking, the *HMGCR* type 2 diabetes control, and whether the hip osteoarthritis lead is a significant GTEx eQTL | SLURM step, seconds |
| `04_panukb.py` | European-ancestry odds ratios per lowering allele, case counts from the manifest, the *HMGCR* control, and fixed-effect inverse-variance combination with FinnGen for umbilical, ventral and inguinal hernia | SLURM step, seconds |
| `05_ctgov.py` | adverse events matching hernia, prolapse, rupture, tendon, fascia or Dupuytren, by arm | SLURM step, seconds |
| `06_numbers.py` | merges `results/*.json` into `numbers.json` and derives percentages and ranges | interactive, seconds |
| `07_figures.py` | Figures 1 and 2 from `results/` and `numbers.json`; copies the PNGs to `site/assets/figures/adamts5-connective-tissue/` | interactive, seconds |

## Outputs

- `numbers.json`: every number used on the web page, grouped by the script that produced it.
- `results/gwas_catalog.json`, `gwas_window_rows.tsv`, `gwas_chr21_oa_rows.tsv`: GWAS Catalog window and osteoarthritis rows.
- `results/gtex.json`, `gtex_rs235929_by_tissue.tsv`, `hap_orientation.tsv`: eQTL effects and allele orientation.
- `results/finngen.json`, `finngen_assoc.tsv`, `finngen_phewas.tsv`, `finngen_region.tsv`: FinnGen associations,
  phenome-wide ranking and the regional plot data.
- `results/panukb.json`, `panukb_assoc.tsv`: Pan-UK Biobank associations and the combined hernia estimates.
- `results/ctgov.json`: trial adverse events by arm.
- `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}`; `cited_numbers.tsv` (literature numbers, parameters and
  identifiers on the page); `refs.tsv` (references for `shared/bibcheck.py`).

## Orientation and controls

- Every effect is reported per *ADAMTS5*-lowering allele, defined by the sign of the GTEx v8 ovary eQTL (rs235929-G).
  All six haplotype variants give the same direction for the connective-tissue endpoints.
- Specificity: the phenome-wide scan of 2,470 FinnGen endpoints; diaphragmatic hernia (null) as a hernia of different
  mechanism; osteoarthritis endpoints as the contrast.
- Gene assignment: per-variant eQTL effects on the neighboring *ADAMTS1* in 49 tissues.
- Positive control for scale: the LDL-lowering alleles of *HMGCR* rs12916 and rs17238484 against type 2 diabetes in the
  same two cohorts, compared with published statin trial results (Swerdlow et al. 2015; the trial odds ratio is a
  literature constant in `07_figures.py`).
- Independence: earlier FinnGen and UK Biobank data contributed to the published prolapse and Dupuytren's
  meta-analyses, so only the UK Biobank hernia results are independent of FinnGen.

## What did not work or stays weak

- The UK Biobank umbilical hernia interval crosses 1 (1.033, 0.990–1.078); ventral and inguinal hernia are nominal.
- Dupuytren's contracture is nominal in FinnGen (P = 0.029) and has no replication independent of the published
  meta-analysis.
- The eQTL is seen only in ovary and testis. GTEx has no fascia, pelvic ligament or tendon, and the haplotype is not an
  eQTL in cultured fibroblasts.
- Hip osteoarthritis treated with surgery is nominally lower per lowering allele (0.974, 0.954–0.995; P = 0.015), the
  direction of a joint benefit, and a separate suggestive hip signal sits 1.7 kb upstream of *ADAMTS5* (rs1974415,
  P = 7.1 × 10⁻⁷). Neither is genome-wide significant.
- The next phenome-wide signals after the three genome-wide endpoints are diabetic retinopathy (P = 3.2 × 10⁻⁶) and
  polycystic ovary syndrome (P = 3.9 × 10⁻⁵); neither was followed up.
- The FinnGen browser returns effect sizes only for endpoints with P < 0.05, so 2,300 of the 2,470 endpoints appear
  only as a count.
- Eight GTEx per-variant calls returned HTTP 400 (rs235929 in two tissues where *ADAMTS5* is not tested; rs235931 in
  all tissues because it is absent from GTEx v8); they are listed in `numbers.json`.
