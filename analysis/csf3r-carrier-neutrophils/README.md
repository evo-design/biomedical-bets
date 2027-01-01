# csf3r-carrier-neutrophils

Bet: people who carry one predicted loss-of-function (pLoF) allele of *CSF3R*, the G-CSF receptor, may have more
neutrophils and more plasma G-CSF, the opposite of the neutropenia caused by biallelic *CSF3R* loss and of the
neutrophil fall caused by G-CSF receptor-blocking antibodies. A likely route is slower receptor-mediated clearance of
G-CSF. *CSF1R* carriers show a weaker parallel rise in monocytes; *EPOR* carriers, whose EPO also rises, have fewer red
cells, so a ligand rise does not by itself predict the sign of the count change.

## Inputs (all public; `fetch_data.sh` downloads them to `$BB_DATA/csf3r-carrier-neutrophils/dl/`)

| Input | Version | Use |
|---|---|---|
| Backman et al. 2021 UK Biobank exome gene-burden summary statistics (GWAS Catalog GCST90082964, -65, -73, -77, -78, -79, -80) | as deposited | seven blood counts, masks M1 (pLoF) by allele frequency (Fig. 1A, B, E); the mask suffix is the frequency limit in percent without the decimal point (M1.1 below 1%, M1.01 below 0.1%, M1.001 below 0.01%, M1.0001 below 0.001%) |
| AstraZeneca PheWAS portal API, UK Biobank 500K WGS v2, European ancestry | read on 2026-12-27 | ptv and synonymous collapsing models: blood counts and Olink plasma proteins (Fig. 1B, C, D, E); the portal releases P < 0.1 only |
| AstraZeneca CGR pQTL browser network tables (Dhindsa et al. 2023) | read on 2026-12-27 | single-variant effects of *CSF3R* p.Trp547Ter and p.Gln114Ter on plasma G-CSF and CSF3R (Fig. 1C) |
| All of Us "All by All" gene PheWAS API (Lu et al. 2026), burden test, pLoF, max MAF 0.1% | read on 2026-12-27 | *CSF1R*, *CSF3R*, and *MPL* blood counts (P value and direction; Fig. 1E) |
| All of Us "All by All" single-variant associations of *CSF3R* variants with neutrophil count (exome callset, all ancestries) | read on 2026-12-30 | p.Trp547Ter alone (beta in SD, SE, P) |
| Ensembl VEP REST | read on 2026-12-27 | protein change of the two *CSF3R* stop-gain alleles |

The main exome mask is M1.1. For *CSF3R* and the other genes on the page, M1.01 holds the same alleles (identical
rows), so it is not shown separately. p.Trp547Ter (0.074%) lies in M1.1 and M1.01 and outside M1.001 (aggregate
frequency 0.026%), so M1.001 tests the rarer alleles without it.

## Run order (from the repository root; about a minute on one core, no SLURM)

```
bash analysis/csf3r-carrier-neutrophils/run_all.sh all       # fetch (cached), extraction, numbers, figure
bash analysis/csf3r-carrier-neutrophils/run_all.sh figures   # numbers and figure only
```

1. `01_extract.py`: rows for nine genes (*CSF3R*, *CSF1R*, *MPL*, *EPOR*, *FLT3*, *CSF2RB*, *IL5RA*, *CSF3*, *CSF1*)
   from the four resources (`results/backman_rows.tsv`, `az_rows.tsv`, `pqtl_rows.tsv`, `aou_rows.tsv`,
   `aou_csf3r_variants.tsv`, `vep.tsv`).
2. `02_numbers.py`: `numbers.json`.
3. `03_fig1.py`: `figures/fig1.{pdf,png}`, copied to `site/assets/figures/csf3r-carrier-neutrophils/`.

Requirements: Python 3 with pandas, scipy, and matplotlib.

## Controls

- Lineage specificity: *CSF3R* carriers differ in neutrophils and total white cells only; monocytes, lymphocytes,
  eosinophils, platelets, and red cells are unchanged (Fig. 1A).
- Synonymous-variant collapsing models of *CSF3R*, *CSF1R*, and *MPL* have no released association (P < 0.1) with the
  lineage count or the ligand.
- Known receptor-count pairs come out as published: *MPL* pLoF raises platelets, *CSF2RB* pLoF lowers eosinophils.
- The two *CSF3R* stop-gain alleles were checked with Ensembl VEP (p.Trp547Ter, p.Gln114Ter).

## Limitations

- The Backman exome results and the AstraZeneca genome results come from the same UK Biobank participants, so they are
  two analyses of one cohort. All of Us counts only 2 to 4 *CSF3R* pLoF allele copies in its burden test, and its
  single-variant test of p.Trp547Ter (85 allele copies with neutrophil counts) gives 0.04 SD (SE 0.11), so the
  *CSF3R* count rise has no independent replication.
- Protein effects are on each resource's released scale; the pQTL browser gives a beta and P value only, so the
  95% intervals of the two single alleles in Fig. 1C are derived from the Wald relation.
- All of Us releases burden P values and directions but not effect sizes, so Fig. 1E plots signed −log10 P.
- p.Trp547Ter raises plasma CSF3R while p.Gln114Ter lowers it; both raise G-CSF.
