# citrate-glucose-split

Hypothesis: citrate-lowering alleles near *FAM234A* and at *ANKH* may shift glucose in opposite directions, so
plasma citrate may not predict the glycemic effect of changing a citrate-handling gene. rs190196077-A (an intronic
*FAM234A* variant) and loss of *FAM234A* go with lower glucose; rs17250977-G in *ANKH* and loss of *ANKH* go with
higher glucose. The *ANKH* missense allele p.Arg187Gln (rs146886108-T) is an exception: it lowers citrate slightly and
glucose strongly. The regions were chosen after looking at the data.

Everything here is computed from public summary statistics, supplementary tables and web APIs.

## Inputs

| Input | Version | Used for | Fetched by |
|---|---|---|---|
| Pan-UK Biobank per-phenotype flat files: glucose (30740), HbA1c (30750), MCH (30050), ICD-10 E11 | as of 2026-12-25 | European-ancestry per-allele effects at rs190196077, rs17250977, rs146886108 | `fetch_data.sh` (remote tabix, chr16:0.2-0.4 Mb and chr5:14.6-15.4 Mb, GRCh37) |
| GWAS Catalog GCST90497196 (exome-wide citrate association, UK Biobank; harmonised) | as of 2026-12-25 | citrate effect of rs146886108 | `fetch_data.sh` (remote tabix, two positions) |
| MAGIC 2021 European fasting glucose and two-hour glucose (`MAGIC1000G_FG_EUR.tsv.gz`, `MAGIC1000G_2hGlu_EUR.tsv.gz`) | 2021 release | replication outside UK Biobank | `fetch_data.sh` (about 0.65 GB each, reduced to four variants; `MAGIC_CACHE` may point to local copies) |
| Supplementary Data of the metabolite study (MOESM4 workbook): Supplementary Tables 5 and 8 | as published | citrate fine-mapping (effects, PIP), the separate glucose signal, citrate gene burden | `fetch_data.sh` (38 MB; `SUPP_CACHE` may point to a local copy) |
| Genebass API: pLoF gene PheWAS of *FAM234A*, *ANKH*, *SLC13A5* | as of 2026-12-25 | UK Biobank exome burden on glucose, HbA1c, MCV, and MCH; rank among the gene's tests | `00_fetch_api.py` |
| All of Us all-by-all API: gene PheWAS of the same genes, list of analyses | as of 2026-12-25 | burden on blood glucose, HbA1c, MCV, MCH (pLoF and synonymous; meta-analysis; maximum allele frequency 1%) | `00_fetch_api.py` |

Downloads go to `${BB_DATA:-data}/citrate-glucose-split/dl/`. Files that exist are not downloaded again. The two APIs
are not versioned; `00_fetch_api.py` records the md5 of each cached response used here (fetched December 25, 2026) and
warns when a cached file differs.

## Run order

From the repository root (`BB_PYTHON` selects the interpreter; it needs pandas, scipy, openpyxl and matplotlib, and
tabix for the downloads). Every step is light and runs on one core.

```
bash analysis/citrate-glucose-split/run_all.sh all       # fetch (cached), results/, numbers.json, figures
bash analysis/citrate-glucose-split/run_all.sh figures   # numbers.json and figures from results/
```

| Step | What it does |
|---|---|
| `fetch_data.sh`, `00_fetch_api.py` | downloads the inputs |
| `01_compute.py` | per-allele effects oriented to the citrate-lowering allele (Pan-UK Biobank, MAGIC, Supplementary Table 5, exome citrate GWAS); contrast tests between the two alleles; gene burden from Genebass, All of Us and Supplementary Table 8 (about a minute, most of it reading the workbook) |
| `02_numbers.py` | every number on the page into `numbers.json` |
| `03_fig1.py`, `04_fig2.py` | figures 1 and 2 (also copied to `site/assets/figures/citrate-glucose-split/`) |

## Methods in brief

- Orientation: every per-allele effect is expressed for the allele that lowers citrate (rs190196077-A, rs17250977-G,
  rs146886108-T).
- Contrast: (b1 - b2) / sqrt(se1^2 + se2^2), two-sided, treating the two variants' estimates as independent. The
  corrected opposed-direction P is the larger of the two P values times the size of the family the comparison was
  drawn from, computed in `01_compute.py`: every pair of the fine-mapped citrate signals in Supplementary Table 5 within
  the three regions examined (the fine-mapping regions holding rs190196077 near *FAM234A*, rs218690 at *SLC13A5*, and
  rs17250977 at *ANKH*; 11 signals, 55 pairs, listed in `results/scan_family.tsv`), times 10 outcomes (Pan-UK Biobank
  glucose, HbA1c, MCH, MCV, alanine aminotransferase, and ICD-10 E11; MAGIC fasting glucose, two-hour glucose, fasting
  insulin, and HbA1c), so 550. The outcome list is a fixed design constant (`SCAN_OUTCOMES`), the outcomes examined
  when the two alleles were picked; four of them (MCV, alanine aminotransferase, MAGIC fasting insulin, and MAGIC
  HbA1c) are not downloaded here. The family does not count the choice of regions.
- Burden z: normal quantile of the two-sided burden P with the reported direction. Citrate burden values are the
  polygenic-score-adjusted estimates of each gene's strongest mask in Supplementary Table 8: M1 (high-confidence
  loss-of-function) for *FAM234A*, and M3a and M3b (masks that add missense variants to
  loss-of-function variants) for *ANKH* and *SLC13A5*. The glucose burdens are loss-of-function only. The same table's classifier
  names *HBA2* for the *FAM234A* row and *OTULIN* for the *ANKH* row.

## Controls and limits

- Comparator gene: rare damaging variants in *SLC13A5* raise citrate (Supplementary Table 8) and leave glucose unchanged (Genebass,
  All of Us).
- Red-cell control: the common *FAM234A*-region allele raises MCH, and the region's prioritized gene in the metabolite
  study is *HBA2*. In All of Us, *FAM234A* synonymous burden tracks MCV and MCH but not glucose, while loss-of-function
  burden lowers glucose and HbA1c with ordinary red-cell indices. In Genebass the same carriers have nominally higher
  MCH (P 0.0075) and MCV (P 0.021).
- Exception: *ANKH* p.Arg187Gln (rs146886108-T) lowers citrate slightly and glucose strongly, so the opposite direction
  holds for rs17250977-G and for loss-of-function burden only.
- Limits: the regions were chosen after a scan of the data (corrected P uses 550 combinations, which do not count the
  choice of regions); Pan-UK Biobank, Genebass
  and the citrate data share UK Biobank participants; MAGIC replication is nominal, and two-hour glucose runs the other
  way for rs190196077-A; type 2 diabetes codes do not move for rs190196077-A.

## Outputs

`results/`: `variants.tsv`, `burden.tsv`, `scan_family.tsv`, `summary.json`. `numbers.json`; `figures/fig1`, `figures/fig2` (PDF and
PNG). `cited_numbers.tsv` lists numbers taken from papers, parameters and identifiers; `refs.tsv` lists the references
for `shared/bibcheck.py`.
