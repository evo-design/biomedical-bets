# DLK1, osteoarthritis, and proteomic clock age

Bet: the allele that raises plasma DLK1 and protects against osteoarthritis adds about 0.29 years per copy to the
Lehallier et al. 2019 proteomic aging clock (clock weight x cis protein QTL effect), so proteomic clocks can score
carriers of a disease-protective allele as older. A clock-wide comparison of clock weight signs with genetic directions
is reported alongside.

## Inputs

| Input | Version | Use |
|---|---|---|
| Lehallier et al. 2019, Supplementary Tables (41591_2019_673_MOESM3_ESM.xlsx) | as published | ST1 aptamer names, ST4 age model, ST7 clock weights (full 373-protein model) |
| Open Targets Platform, parquet: study, credible_set, credible_set_variant, target, colocalisation | release 26.12 | INTERVAL SomaScan (Sun et al. 2018) cis credible sets for every protein; UKB-PPP (Olink) DLK1 credible sets; their variants and colocalizations |
| Timmers et al. 2019 parental lifespan (lifegen_phase2_bothpl_alldr_2017_09_18.tsv.gz) | Edinburgh DataShare 10283/3209 | lifespan direction for each clock protein; rs12882815 |
| UCSC hg38ToHg19.over.chain.gz | current | GRCh38 to GRCh37 positions for Timmers and Pan-UK Biobank |
| FinnGen R12 summary statistics (remote tabix, chr14:99.7-101.8 Mb) and R12 manifest | R12 | M13_ARTHROSIS_INCLAVO, M13_ARTHROSIS_KNEE, M13_ARTHTROSIS_COX |
| Pan-UK Biobank summary statistics, flat files (remote tabix, GRCh37 chr14:100.1-102.3 Mb) | sumstats_flat_files | phecode 740 (osteoarthrosis), ICD-10 M17 (knee arthrosis); European-ancestry columns |
| Ensembl REST pairwise LD | 1000 Genomes phase 3, EUR | r2 between DLK1 leads and with rs12882815 |

`fetch_data.sh` downloads all of them and keeps existing files; `00_fetch_api.py` caches the Ensembl answers as JSON.
Ensembl returned no r2 for 4 of the 9 pairs with Olink signal 1 (signals 5, 6, 8, and 9: rs565833565, rs56227773,
rs12892787, and rs12890947); `04_dlk1.py` prints a warning for each and records them as null in `ld_r2`, so the page
gives r2 with signal 1 only "where reported".
The ProtAgeGap effect of rs12882815 (0.10 years per G allele, SE 0.02; Argentieri et al. 2025 medRxiv, Table 2) is a
published value, drawn as a constant in `06_fig1.py`.

## Run order

```
bash analysis/dlk1-clock-age/run_all.sh all       # everything
bash analysis/dlk1-clock-age/run_all.sh figures   # numbers.json and figure only
```

| Step | Script | Resources | Output |
|---|---|---|---|
| 0 | `fetch_data.sh`, `00_fetch_api.py` | network | `data/dlk1-clock-age/dl/` |
| 1 | `01_extract_ot.py` (via `01_extract.sbatch`) | SLURM, 2 cores, 32 GB | `data/dlk1-clock-age/work/sun_top_*.tsv`; `results/dlk1_credible_sets.tsv`, `dlk1_set_variants.tsv`, `dlk1_coloc.tsv` |
| 2 | `02_timmers.py` (same job) | as above | `data/dlk1-clock-age/work/lifted.tsv`, `timmers_rows.tsv` |
| 3 | `03_clock_tally.py` | seconds | `results/clock_tally.tsv`, `clock_tally.json` |
| 4 | `04_dlk1.py` | seconds | `results/dlk1_lookups.tsv`, `dlk1_wald.tsv`, `dlk1.json` |
| 5 | `05_numbers.py` | seconds | `numbers.json` |
| 6 | `06_fig1.py` | seconds | `figures/fig1.{pdf,png}`, `site/assets/figures/dlk1-clock-age/fig1.png` |

`lift.py` is the chain-file lifter shared by steps 2-4.

## Definitions

- cis: lead on the gene's chromosome within 1 Mb of its transcription start; MHC (chr6:25.5-34.0 Mb) excluded.
- Clock aptamer: nonzero weight in the full 373-protein model. Instrument: the same aptamer's SomaScan cis credible set
  with the largest log Bayes factor (matched by SeqId); per-allele clock shift = weight x lead beta (clock inputs are
  z-scaled log10 RFU).
- Genetic direction: (a) colocalization (h4 >= 0.8, beta-ratio sign +1 or -1) with a FinnGen R12 age-related disease
  endpoint (pattern in `03_clock_tally.py`); (b) Timmers Wald ratio at P < 0.05, at the lead or, when the lead is
  absent, at the highest-posterior credible-set variant present. Protective but older: weight x disease sign < 0 or
  weight x lifespan effect > 0; concordant: the reverse; mixed: sources disagree.
- DLK1 allelic series: Wald ratios at the nine UKB-PPP DLK1 leads; fixed-effect inverse-variance weighting with
  Cochran's Q. FinnGen matched on GRCh38 position and alleles; Pan-UK Biobank on the lifted GRCh37 position.
- Intervals are 95%.
