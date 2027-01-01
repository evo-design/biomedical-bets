# apoh-missense-lifespan

**Hypothesis.** The genetic association between lower plasma APOH (beta-2 glycoprotein I) and shorter parental
lifespan may come from the missense variant rs1801689 (APOH p.Cys325Gly, Cys306Gly in the mature protein) rather
than from APOH level. In the UK Biobank Pharma Proteomics Project (UKB-PPP) Olink data, Cys325Gly is the strongest of
six APOH signals and gives a protective parental-lifespan Wald ratio per SD higher APOH; an intronic second signal
that lowers APOH about half as much gives none, although the data had 77% power to see the predicted effect. The two
variants agree on triglycerides and atrial fibrillation (level-like effects), but only Cys325Gly changes LDL
cholesterol, apolipoprotein B, lipoprotein(a), and statin use. SomaScan measures a similar fall in APOH, so the
association is unlikely to be an antibody-binding artifact. Web copy: `content/bets/apoh-missense-lifespan.json`.

Every number on the page is regenerated from public data by the scripts below and stored in `numbers.json`; analysis
parameters, identifiers, and literature values are listed in `cited_numbers.tsv`. References are checked with
`python3 shared/bibcheck.py analysis/apoh-missense-lifespan/refs.tsv`.

## Inputs (all public; `fetch_data.sh` downloads them)

| Input | Version / access | Used for |
|---|---|---|
| Open Targets Platform (Buniello et al. 2025) | release 26.12 bulk parquet: `study`, `credible_set`, `credible_set_variant`, `colocalisation` (about 16 GB; EBI FTP over HTTP) | Olink APOH study `UKB_PPP_EUR_APOH_P02749_OID21072_v1` (six credible sets, 26 members, marginal and conditional betas), Fenland SomaScan study `GCST90246626`, all colocalization rows of these sets |
| Timmers et al. 2019 parental lifespan GWAS | Edinburgh DataShare 10283/3209, `lifegen_phase2_bothpl_alldr_2017_09_18.tsv.gz` (GRCh37; beta1 = log hazard *protection* ratio per allele in self) | lifespan Wald ratios |
| Deelen et al. 2019 longevity GWAS | GWAS Catalog GCST008598, survival to the 90th percentile age (GRCh37, ln OR) | caveat (imprecise null at the lead) |
| FinnGen release 12 (Kurki et al. 2023) | `RX_STATIN` and `I9_AF`, chr17:66.10-66.45 Mb by remote tabix; release manifest | statin use, atrial fibrillation |
| Pan-UK Biobank (Karczewski et al. 2025) | biomarkers 30780, 30640, 30870, 30790 (irnt, both sexes), GRCh37 17:64.09-64.45 Mb by remote tabix; EUR columns | LDL cholesterol, apolipoprotein B, triglycerides, lipoprotein(a) |
| Ensembl REST (GRCh38) | VEP POST for the 26 credible-set members (canonical flag); gene lookups APOH, PRKCA | consequences, locus panel |
| UCSC liftOver chain | `hg38ToHg19.over.chain.gz` | GRCh38 to GRCh37 positions |

The Open Targets datasets and the two whole-genome longevity files may be symbolic links to existing complete copies
of the same releases; `fetch_data.sh` only checks them.

## Run order (from the repository root)

```
bash analysis/apoh-missense-lifespan/run_all.sh all       # everything (cached downloads; steps 1-2 on SLURM)
bash analysis/apoh-missense-lifespan/run_all.sh figures   # numbers.json and the figure from existing results/
```

Steps 5 and 6 read only committed files (`results/` and `numbers.json`), so `figures` needs no downloads.

| Step | Script | Resources | Output |
|---|---|---|---|
| 0 | `fetch_data.sh` | network, a few MB beyond the cached releases | `DATA/apoh-missense-lifespan/dl/` |
| 1 | `01_ot_extract.py` (in `compute.sbatch`) | SLURM, about 5 minutes, under 24 GB | `results/ot_sets.tsv`, `ot_set_variants.tsv.gz`, `ot_coloc.tsv` |
| 2 | `02_outcome_windows.py` (in `compute.sbatch`) | SLURM, about 1 minute | `results/timmers_apoh_window.tsv`, `deelen_apoh_window.tsv` |
| 3 | `03_harmonize.py` | seconds | `results/members_lifted.tsv`, `outcome_matches.tsv`, `wald.tsv`, `locus_annotation.json` (FinnGen case and control counts and Ensembl gene coordinates, for steps 5 and 6) |
| 4 | `04_tests.py` | seconds | `results/members_vep.tsv`, `lifespan_signals.tsv`, `lifespan_summary.tsv`, `lead_vs_signal2.tsv`, `platforms.tsv`, `coloc_summary.tsv` |
| 5 | `05_numbers.py` | seconds | `numbers.json` |
| 6 | `06_fig1.py` | seconds | `figures/fig1.{pdf,png}`, copy in `site/assets/figures/apoh-missense-lifespan/` |

## Methods in brief

- **Signals.** The six Olink APOH credible sets (SuSiE-inf) ranked by log Bayes factor. Signal 1 is rs1801689
  (Cys325Gly, PIP 0.999); signal 2 is intronic (lead 17_66247762_C_T). VEP: only two of the 26 members are missense
  (Cys325Gly, signal 1; Ser107Asn, PIP 0.10 in signal 3).
- **Instruments.** For each signal and outcome, the member with the highest posterior probability that is present in
  the outcome file with matching alleles. The signal-2 lead is missing from the Timmers and FinnGen files, where
  17_66249003_T_C (pQTL beta -0.716, same set) stands in; Pan-UK Biobank has the lead. Signal 5 has no member in the
  Timmers file.
- **Wald ratios.** Outcome beta / pQTL beta (Open Targets reported, marginal beta), SE = outcome SE / |pQTL beta|.
  Fixed-effect IVW over signals other than the lead; Cochran's Q over all testable signals and over the non-lead
  signals alone; z-test of the difference between two ratios assuming independence; power of the signal-2 instrument
  for the per-allele effect predicted by the lead ratio, at its point estimate and at its lower 95% bound (two-sided
  alpha 0.05).
- **Platforms.** Olink and SomaScan betas at rs1801689 from the two credible sets; the colocalization row linking them.
- **Colocalization.** Highest H4 per signal for exact trait names (LDL cholesterol, apolipoprotein B, total
  cholesterol, lipoprotein(a), triglycerides, atrial fibrillation) and the number of partner studies with H4 >= 0.8.

## Controls and checks

- Allele alignment: alleles are matched by position and ref/alt on the forward strand of each build, and every member
  lifts to GRCh37 chr17 on the + strand (checked in step 3). Two members are strand-ambiguous (C/G, in signals 4 and
  5); neither enters the signal-1 or signal-2 estimates.
- Level-like controls: triglycerides and atrial fibrillation give the same per-SD effect at both variants (z 0.2 and
  0.9), so the missense variant's fall in APOH behaves as a true level change for those traits.
- Second platform: SomaScan (Fenland) gives -1.66 SD per allele at rs1801689 and colocalizes with the Olink signal
  (H4 0.9999, same sign).

## Limitations

One lifespan GWAS; the lead-versus-signal-2 difference is moderate (P 0.023); the Deelen longevity GWAS is too
imprecise at the lead to help; UK Biobank contributes to the exposure and to several outcomes; lipid mediation of the
lifespan effect is not tested; the non-coding signals are heterogeneous (Q 13.0, P 0.011).
