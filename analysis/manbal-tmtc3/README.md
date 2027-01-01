# MANBAL may depend on TMTC3

The bet: MANBAL, an uncharacterized 85-residue membrane protein, may depend on TMTC3, the O-mannosyltransferase that
modifies E-cadherin, for its abundance or for its association with E-cadherin. Two independent kinds of public data
point to the pair. TMTC3 is the protein whose abundance tracks MANBAL most closely in two cell-line proteome
collections and in most tumor proteomes, and in published E-cadherin pull-downs of BG1 knockout clones, cells lacking
*TMTC3* largely lose MANBAL while cells lacking only *TMTC2* keep it. Page: `content/bets/manbal-tmtc3.json`.

## Inputs (all public; `fetch_data.sh` downloads them to `$BB_DATA/manbal-tmtc3/dl`, about 560 MB)

| Input | Source | Used for |
|---|---|---|
| E-cadherin pull-down export `CDH1_LFQ_Proteins.txt` (113 runs) | Xie et al. 2026, Mol Cell Proteomics; authors' GitHub repository, commit 357b337 | step 1 |
| Supplementary Tables S1-S13 (`mmc2.xlsx`) | Xie et al. 2026 (PMC13123603) | step 1 (whole-cell Table S11) |
| `protein_quant_current_normalized.csv.gz` | CCLE proteomics, Nusinow et al. 2020 (Gygi lab) | step 2 |
| `ProCan-DepMapSanger_protein_matrix_8498_averaged.txt` | Gonçalves et al. 2022 (figshare 19345397) | step 2 |
| `<cohort>_proteomics_gene_abundance_log2_reference_intensity_normalized_{Tumor,Normal}.txt` | CPTAC pan-cancer data freeze v1.2 (public S3 copy of the LinkedOmicsKB freeze; Li et al. 2023); `fetch_data.sh` checks the byte count of each of the 18 tables | step 2 |
| Supplementary Data, lung squamous carcinoma (`41467_2019_11452_MOESM6_ESM.xlsx`) | Stewart et al. 2019, Nat Commun | step 2 |
| Supplementary Data, breast cancer (`41467_2019_9018_MOESM3_ESM.xlsx`) | Johansson et al. 2019, Nat Commun | step 2 |
| Supplementary Data, esophageal squamous carcinoma (`41467_2021_25202_MOESM3_ESM.xlsx`) | Liu et al. 2021, Nat Commun | step 2 |
| `opencell-protein-interactions.csv` | OpenCell (Cho et al. 2022); unversioned live file, copy downloaded 27 December 2026 (4,568,928 bytes) | step 3 |
| `subcellular_location.tsv.zip` | Human Protein Atlas; unversioned live file, copy downloaded 27 December 2026 (255,142 bytes) | step 3 |
| `Q9NQG1.json` | UniProt REST; downloaded 27 December 2026, entry version 151 (recorded in `results/context_uniprot.tsv`) | step 3 |

The three context files feed only qualitative statements (interaction partners, localization) and the MANBAL length
and membrane segment; later releases may differ slightly.

## Run order (from the repository root)

```
bash analysis/manbal-tmtc3/run_all.sh all       # fetch (cached), steps 1-3 on SLURM (run_step.sbatch, ~5 min, 2 CPUs, 8 GB), numbers, figure
bash analysis/manbal-tmtc3/run_all.sh figures   # numbers.json and the figure from existing results/
```

1. `01_pulldown.py`: MANBAL detection per clone (any signal, abundance count of at least 2, high-confidence calls),
   loss metrics for all 3,101 non-contaminant proteins, ranks among all proteins and among the 1,014 seen in at least
   44 of 48 TMTC3-intact runs, detection per extraction buffer, clone-pattern counts, and whether MANBAL appears in
   the whole-cell Table S11.
2. `02_coabundance.py`: TMTC3's rank among MANBAL's correlated partners (and the reverse) in CCLE, ProCan, ten CPTAC
   tumor cohorts, the CPTAC adjacent normal cohorts, and three tumor cohorts outside CPTAC (with the RPN1-RPN2
   positive control).
3. `03_context.py`: OpenCell interactions, Human Protein Atlas locations, and the UniProt topology of MANBAL.
4. `04_numbers.py`: `numbers.json`, every value shown on the page.
5. `05_fig1.py`: `figures/fig1.{pdf,png}`, copied to `site/assets/figures/manbal-tmtc3/`.

Helpers are in `common.py` (paths, vectorized Pearson and Spearman correlations with pairwise-complete samples).

## Outputs (`results/`)

`pulldown_genotypes.tsv`, `pulldown_flags.tsv`, `pulldown_proteins.tsv`, `pulldown_ranks.tsv`,
`pulldown_intensity.tsv`, `pulldown_extractants.tsv`, `pulldown_patterns.tsv`, `xie_wholecell.tsv`,
`coabundance_ranks.tsv`, `ccle_pair.tsv`, `procan_pair.tsv`, `ccle_partners.tsv`, `ccle_no_blood.tsv`, and `context_{opencell,hpa,uniprot}.tsv`.

## Controls and limits

- Pull-downs: TMTC2-only knockout as the family comparator (spares MANBAL); E-cadherin detected in every run; the
  knocked-out TMTC3 itself keeps low-level signal in 64 of 65 deficient runs, which calibrates how little a residual
  low-confidence signal means; the drop is ranked among consistently detected proteins and across all ten
  two-kept/three-lost clone patterns.
- Co-abundance: reverse ranks; CCLE without the 21 haematopoietic and lymphoid samples (r 0.78, TMTC3 still first);
  CCLE has 234 samples from 233 cell lines (CAL120_BREAST twice); cohorts outside CPTAC count only if RPN2 ranks within the top 1% of RPN1's partners
  (the esophageal cohort fails and is shown but not counted); adjacent normal tissue is reported separately.
- What fails or limits the claim: the pull-downs measure co-recovery with E-cadherin rather than total MANBAL, which is absent
  from the whole-cell proteome of the same clones; each genotype is a single clone; MANBAL is faint (second-lowest median abundance in TMTC3-intact runs among the
  1,014 consistently detected proteins) and ranks 19th or
  12th of 1,014 under stricter detection rules; coupling is weak in most adjacent normal tissue (strong in head and
  neck and pancreas) and in breast and colon tumors; the Human Protein Atlas places MANBAL in mitochondria.
- The CPTAC freeze v1.2 lung adenocarcinoma table has 110 tumors; with it TMTC3 is MANBAL's top partner in 7 of 10
  tumor cohorts. Its lead there is narrow (r = 0.641 against 0.598 for the next protein); with Spearman correlation TMTC3 ranks 4th
  there and first in 6 of 10 tumor cohorts, with all 10 in the top 1%. The Proteomic Data Commons zip of the same
  harmonized proteome (`Proteome_BCM_GENCODE_v34_harmonized_v1.zip`, PDC file 06d29d79-6b87-41ab-9e7c-6e3da1ba9ca9)
  has a different lung adenocarcinoma tumor table (106 tumors, 19,415,952 bytes); with the same method TMTC3 ranks 2nd
  there (r = 0.63), which makes 6 of 10 tumor cohorts with Pearson correlation as well. The other tumor tables match
  in size. That release is not part of this pipeline, and `fetch_data.sh` stops if a CPTAC table differs in size from
  the copy used here.
