# An *AGTR2* haplotype, pregnancy length, and inguinal hernia (agtr2-hernia-gestation)

A haplotype near *AGTR2* on chromosome X (lead marker rs6608476, chrX:116,050,678 A>G, GRCh38) is known to raise
*AGTR2* expression in the uterus and to lengthen pregnancy, and a published inguinal hernia locus sits at the same
marker. This analysis checks whether the two are one signal. In FinnGen R12 the G allele lowers inguinal hernia risk
(odds ratio 0.94, P = 4.1e-24), raises prolonged-pregnancy risk (1.11, P = 1.1e-8), and lowers preterm-birth risk
(0.93, P = 1.6e-6); it raises *AGTR2* in GTEx v8 uterus and adrenal gland. Approximate Bayes factor colocalization
gives PP.H4 of about 0.98 between the *AGTR2* eQTLs and hernia, prolonged pregnancy, and preterm birth, and 0.03 to
0.21 for six other genes in the window. Other hernia types show little association, and the published sex-specific
hernia results (Choquet et al. 2022, Data S7) show the effect mainly in men. The web page text is
`content/bets/agtr2-hernia-gestation.json`.

## Inputs

All inputs are public and open access. `fetch_data.sh` reads them into `DATA/agtr2-hernia-gestation/dl/` (`DATA`
defaults to `data/`, see `shared/paths.py`); existing files are kept, and `LOCAL_CACHE` may point to directories that
already hold copies. Run it from the repository root (`CHECK_ONLY=1` only checks that each URL answers). It needs
`tabix` (htslib) on `PATH` (or `TABIX=/path/to/tabix`).

| Input | Version used | Location under `dl/` |
|---|---|---|
| FinnGen public summary statistics, region chrX:115.85-116.4 Mb, for K11_HERING, K11_HERNIA, K11_UMBHER, K11_VENTHER, K11_FEMHER, O15_PREG_PROLONGED, O15_PRETERM; R12 manifest | FinnGen R12 | `finngen/` |
| eQTL Catalogue GTEx v8 full summary statistics, uterus (QTD000346) and adrenal gland (QTD000126), region chrX:115.9-116.2 Mb | eQTL Catalogue (study QTS000015) | `gtex/` |
| Choquet et al. 2022 supplementary files (PMC9262393, Europe PMC; the endpoint can be slow) | as published | `choquet2022/` |
| Mouse Genome Informatics gene-phenotype report `MGI_GenePheno.rpt` and phenotype vocabulary `VOC_MammalianPhenotype.rpt` | report files dated December 21, 2026 (current files are downloaded; about 41 MB) | `mgi/` |
| Open Targets Platform GraphQL API, one query: the Choquet et al. 2022 inguinal hernia credible set at the lead marker (GCST90239723) with its colocalizations, and the credible sets of Zhang et al. 2017 (GCST004898, GCST004899) | data version 26.09 (recorded in the response) | `opentargets/` |

The Open Targets and MGI responses are cached; a fresh download reflects the current database release, so the
colocalization posterior and the phenotype list may change with later releases.

## Run order

`bash analysis/agtr2-hernia-gestation/run_all.sh all` runs everything in the current shell (every step reads small
files and takes seconds, so nothing goes to SLURM). `bash analysis/agtr2-hernia-gestation/run_all.sh figures` rebuilds
`numbers.json` and the figure from `results/`. `python3 tools/check_repro.py agtr2-hernia-gestation` deletes the
outputs, re-runs the pipeline, and checks that `numbers.json` and the figure come out identical. Set `BB_PYTHON` to
choose the interpreter (Python 3.12, pandas 3.0, numpy 2.3, scipy 1.16, openpyxl, matplotlib 3.10).

| Step | What it does |
|---|---|
| `fetch_data.sh` | reads the regions and files above (about 55 MB) |
| `01_extract.py` | FinnGen rows for rs6608476-G and case counts; regional tracks; hernia and prolonged-pregnancy z-scores; eQTL effects at the lead marker; Choquet Data S7 sex-specific results |
| `02_coloc.py` | approximate Bayes factor colocalization of every eQTL gene in the window with four FinnGen endpoints, a uterus-against-adrenal positive control, and the hernia-against-prolonged-pregnancy pair |
| `02b_lookups.py` | database lookups: the Open Targets posterior (h4) between the Choquet et al. hernia and Solé-Navais et al. gestational duration credible sets; whether the Open Targets rows for Zhang et al. in the window agree in sign with FinnGen for the same allele; and every MGI phenotype term for *Agtr2* (MGI:87966) genotypes, flagged if it names hernia, inguinal, parturition, gestation, labor, or dystocia |
| `03_numbers.py` | collects the values quoted on the page into `numbers.json` |
| `04_fig1.py` | Figure 1 (copied to `site/assets/figures/agtr2-hernia-gestation/`) |

## Method in brief

- Lead marker: rs6608476 (chrX:116,050,678 A>G), a synonym of rs140000208, the lead of the published hernia locus.
- Odds ratios = exp(β) with 95% intervals exp(β ± 1.96 SE) from FinnGen summary statistics.
- Colocalization: Wakefield approximate Bayes factors with the single-causal-variant model of coloc (Giambartolomei
  et al. 2014); priors p1 = p2 = 1e-4, p12 = 1e-5; prior effect standard deviation 0.15 (eQTL, normalized expression)
  and 0.2 (case-control log odds ratio); variants matched on position and alleles; duplicate eQTL rows removed (the FinnGen extracts have none). The window
  chrX:115.9-116.2 Mb spans about 150 kb on either side of the lead marker.
- Sex-specific hernia results: β and SE for men and women read from Data S7; the difference is a two-sided z test.

## Outputs

- `results/`: `finngen_lead.tsv`, `region_finngen.tsv`, `region_eqtl.tsv`, `hernia_vs_prolonged.tsv`,
  `eqtl_lead.tsv`, `choquet_sex.tsv`, `coloc_abf.tsv`, `opentargets_lookup.tsv`, `opentargets_zhang.tsv`,
  `mgi_agtr2_terms.tsv`.
- `numbers.json`: every number shown on the page; `cited_numbers.tsv` lists literature numbers and parameters;
  `refs.tsv` lists the references for `shared/bibcheck.py`.
- `figures/fig1.{pdf,png}`.

## Controls and caveats

- Specificity: eQTLs of six other genes in the window (including *PLS3*) do not colocalize (PP.H4 0.03 to 0.21);
  uterus and adrenal *AGTR2* eQTLs share one signal (0.984). Most of the other genes have little or no eQTL in the
  window (their posteriors favor a trait signal without an expression signal), so this shows that *AGTR2* is the only
  gene with a matching expression signal in these adult tissues, not that the others are excluded.
  The eQTL Catalogue tests *IL13RA2* only up to chrX:116.02 Mb (the end of its cis window), which leaves out 159 of
  the 164 variants with hernia P < 1e-5, including the lead, so its posterior says little either way.
- The gestational duration meta-analysis of Solé-Navais et al. 2023 includes FinnGen.
- The sex difference in Choquet Data S7 is nominal (two-sided P 0.048); Choquet et al. did not list this locus among
  the four with significant sex differences.
- The two FinnGen endpoints share control individuals, so their mutual colocalization (0.98) is descriptive.
- The hernia effect is concentrated in men, so the uterine eQTL cannot be its mechanism; the long block of correlated
  variants prevents naming a causal variant.
