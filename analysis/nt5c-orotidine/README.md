# NT5C and orotidine (nt5c-orotidine)

Orotidine is the nucleoside of orotidine 5'-monophosphate (OMP), the intermediate that uridine monophosphate synthase
(UMPS) makes from orotate and decarboxylates to UMP. It circulates in blood and is excreted in urine, and it rises when
allopurinol blocks the decarboxylation. No gene has been shown to make circulating orotidine. The bet is that NT5C, the
cytosolic 5'(3')-deoxyribonucleotidase, makes it by removing the phosphate from OMP. The evidence is genetic and comes
from public summary statistics:

- The A allele of rs11541956 (NT5C p.Pro68Leu, P68L; GRCh38 chr17:75,131,253 G>A; frequency 2.7% in CLSA) lowers
  orotidine in CLSA plasma (z = -40.8, n = 8,017), Knight ADRC plasma (-22.2), GCKD plasma and urine (-6.73, -6.34),
  and spinal fluid and brain (-11.4, -6.80). Orotate (six studies, largest |z| = 1.91), dihydroorotate (four, 1.47)
  and plasma 2'-deoxyuridine, made by NT5C from its preferred substrate dUMP, and the ribonucleosides uridine and
  5-methyluridine (five measurements, largest |z| 1.06) do not move; thymidine was not examined.
- In Open Targets 26.12, 11 of the 16 orotidine studies have credible sets; ten sets from ten of these studies sit on
  the P68L haplotype, and none of 64 orotate or dihydroorotate credible sets contains P68L.
- The same allele lowers NT5C protein with Olink in UK Biobank (z = -74.2, n = 47,745) and with SomaScan in four
  studies of plasma and spinal fluid (z = -14.6 to -49.6), while its effect on blood *NT5C* mRNA is small (eQTLGen
  z = -4.42).
- An unlinked variant, rs9894744 (r2 = 0.005 with P68L), lowers NT5C protein (z = -10.9) and orotidine (z = -4.84),
  0.81 of the orotidine effect predicted from its protein effect. An *NT5C3A* variant (rs4316067-G) does the reverse,
  lowering orotate (z = -20.7 in CLSA) while barely changing orotidine (small negative z in six studies, largest
  |z| = 2.32).

No enzyme assay has been done. P68L is also a blood eQTL for nine other genes, the strongest *NT5C* expression variant
(rs3736075) does not move orotidine in step with *NT5C* mRNA, and a second NT5C protein signal (rs78952063) is in
partial linkage with P68L and leads no orotidine credible set. The web page text is `content/bets/nt5c-orotidine.json`.

## Inputs

All inputs are public and open access. `fetch_data.sh` downloads them; run it from the repository root
(`CHECK_ONLY=1` only checks that each source answers). Locations follow `shared/paths.py`: `DATA` defaults to `data/`,
`PUBLIC` to `data/public/`, and `DL` below means `DATA/nt5c-orotidine/dl/`. Summary statistics are read by remote
tabix over chr17:74,850,000-75,550,000 (GRCh38), so only that window is stored, plus a 10 kb window around the
*NT5C3A* variant rs4316067 (chr7:33,041,902) in the orotidine and orotate files.

| Input | Version used | Location |
|---|---|---|
| CLSA plasma (Chen et al. 2023): orotidine GCST90200681, orotate GCST90200392, dihydroorotate GCST90200444, uridine GCST90200407, 2'-deoxyuridine GCST90200413, 5-methyluridine GCST90199783 | GWAS Catalog harmonized files | `DL/gwas/` |
| Knight ADRC plasma (Yang et al. 2025): orotidine GCST90615574, orotate GCST90616479, dihydroorotate GCST90616528, NT5C protein (SomaScan) GCST90617641 | GWAS Catalog harmonized | `DL/gwas/` |
| GCKD plasma and urine (Schlosser et al. 2023): orotidine GCST90265761 and GCST90265762, orotate GCST90265759 and GCST90265760, dihydroorotate GCST90265038 and GCST90265039, 2'-deoxyuridine GCST90264435, uridine GCST90266122 and GCST90266123 | GWAS Catalog harmonized | `DL/gwas/` |
| Spinal fluid and brain (Wang et al. 2024): orotidine GCST90317996 and GCST90318471, orotate GCST90318248 and GCST90318976 | GWAS Catalog harmonized | `DL/gwas/` |
| NT5C protein: UK Biobank Pharma Proteomics Project, Olink (summary statistics of Loya et al. 2025) GCST90470092; spinal fluid, SomaScan (Western et al. 2024) GCST90421796 | GWAS Catalog harmonized | `DL/gwas/` |
| The orotidine and orotate files above, window around rs4316067 | GWAS Catalog harmonized | `DL/gwas_nt5c3a/` |
| Study metadata (sample size, ancestry) for every accession above | GWAS Catalog REST API v2 (December 2026) | `DL/gwas_meta/` |
| eQTLGen phase I cis-eQTLs, all SNP-gene pairs at FDR < 0.05 (Võsa et al. 2021) | 2019-12-11 release | `DL/eqtlgen/` |
| 1000 Genomes high-coverage phased panel, chr17 window, and pedigree (Byrska-Bishop et al. 2022) | 30x release, 2020 | `DL/kg30x/` |
| Open Targets Platform `study`, `credible_set`, `credible_set_variant` (about 4.4 GB) | release 26.12 | `DL/opentargets_26.12/` |
| GENCODE gene annotation | release 44 | `PUBLIC/raw/gencode_v44_annotation.gtf.gz` |

`EQTLGEN_MIRROR` and `OT_MIRROR` may name local directories that hold the same eQTLGen file or a complete Open Targets
26.12 mirror; `fetch_data.sh` then links them instead of downloading. The GWAS Catalog REST API can change over time;
the cached files in `DL/` are the ones the analysis used. The values for the rare variant I129N (Yin et al. 2022,
Table 2), the red-cell OMP Km (Markin et al. 1983), and the allopurinol-test sensitivity (Grünewald et al. 2004) are
quoted from the papers and listed in `cited_numbers.tsv`; they are not recomputed.

## Run order

`bash analysis/nt5c-orotidine/run_all.sh all` runs everything (downloads are cached). `bash
analysis/nt5c-orotidine/run_all.sh figures` rebuilds `numbers.json` and the figures from `results/`.
`python3 tools/check_repro.py nt5c-orotidine` deletes the outputs, re-runs the pipeline, and checks that `numbers.json`
and the figures come out identical. Set `BB_PYTHON` for the Python interpreter (default `python3`) and `BB_TABIX` for
tabix. The analysis used Python 3.12 with pandas, numpy, pyarrow, and matplotlib 3.10, and htslib tabix.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads the inputs above | network |
| `01_locus.py` | effects of rs11541956-A in every file and variance explained; LD with P68L in 525 unrelated Europeans (CEU, TSI, FIN, GBR, IBS; parents removed); proxies at r2 >= 0.8; regional profiles; eQTLGen rows at P68L, rs3736075, rs9894744, and rs8068727 (matched by rsID); approximate conditional z for rs78952063 and rs3736075 given P68L; the allelic series; *NT5C3A* rs4316067 in every orotidine and orotate file | one core, under 2 GB, about 2.5 minutes |
| `02_ot.py` (`02_ot.sbatch`) | Open Targets credible sets that contain P68L; every orotidine, orotate, dihydroorotate, and NT5C protein credible set in the window; orotate sets led by *NT5C3A* | sent to SLURM by `run_all.sh` (2 cores, 24 GB, under a minute) |
| `03_numbers.py` | merges the per-step numbers into `numbers.json` and adds derived values (allelic-series ratio and predictions, carrier frequency, percentages) | seconds |
| `04_fig1.py`, `05_fig2.py` | Figures 1 and 2 | seconds |

## Outputs

- `numbers.json`: every number quoted in the web text.
- `results/`: `lead_table.tsv`, `ld_named.tsv`, `proxies_r2_0.8.tsv`, `region_profiles.tsv`, `eqtlgen_rows.tsv`,
  `nt5c3a.tsv`, `genes_region.tsv`, `numbers_locus.json` (step 01); `ot_p68l_sets.tsv`, `ot_orotidine_window.tsv`,
  `ot_orotate_sets.tsv`, `ot_nt5c_protein_sets.tsv`, `numbers_ot.json` (step 02).
- Figures: `figures/fig1.{pdf,png}` and `figures/fig2.{pdf,png}`, copied to `site/assets/figures/nt5c-orotidine/`.

## Methods in brief

- Effects are aligned to the A allele of rs11541956 (G>A); z = beta / standard error. Variance explained by P68L is
  z^2 / (z^2 + n), with n the per-variant sample size when the file gives it, otherwise the study sample size.
- Approximate conditional z for variant 1 given P68L: (z1 - r z2) / sqrt(1 - r2), with r the signed allele correlation
  from the 1000 Genomes panel.
- Allelic series: ratio = (z_orotidine / sqrt(n_orotidine)) / (z_protein / sqrt(n_protein)) at P68L, using CLSA
  orotidine and UK Biobank Olink NT5C protein. For another variant, predicted orotidine z = ratio x z_protein /
  sqrt(n_protein) x sqrt(n_orotidine). This assumes orotidine depends on NT5C protein amount alone.
- Open Targets: credible sets (SuSiE, SuSiE-inf, or PICS, as released) whose variants include P68L, and all orotidine,
  orotate, dihydroorotate, and NT5C protein sets with a variant in the window. A set is on the P68L haplotype if it
  contains P68L or its lead has r2 >= 0.8 with P68L.

## Controls and what does not fit

- Orotate, dihydroorotate, and the plasma nucleosides stay flat at P68L; uridine rises slightly in GCKD urine
  (z = 2.51).
- P68L is a significant blood cis-eQTL for ten genes, with larger effects on *KCTD2* (z = -10.7), *SLC16A5* (8.55),
  *ICT1* (-7.12), and *NUP85* (-7.03) than on *NT5C* (-4.42). P68L and rs78625720 are in perfect linkage in Europeans,
  and 8 variants have r2 >= 0.8 with P68L.
- rs3736075-C, the strongest *NT5C* blood eQTL (z = 33.3), raises Olink NT5C protein marginally (z = 13.8) and
  orotidine only slightly (2.79 against 7.60 predicted). Conditional on P68L its effects are 3.13 on protein and -3.14
  on orotidine.
- UK Biobank fine-mapping gives NT5C protein a separate credible set led by rs78952063 (z = -59.5), which leads no
  orotidine set. With this panel it has r2 = 0.76 with P68L, and conditional on P68L its effects fall to 6.45
  (protein) and 5.86 (orotidine). Conditional values depend on the LD panel.
- The Olink z at P68L is -74.2 in the GWAS Catalog file and -72.0 at rs78625720 in the Open Targets UK Biobank credible
  set, whose variant list does not include P68L; the figure uses the GWAS Catalog value.
