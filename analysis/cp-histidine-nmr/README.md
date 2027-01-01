# The ceruloplasmin locus and NMR-measured histidine (cp-histidine-nmr)

Variants at *CP*, the ceruloplasmin gene, are among the strongest genetic associations with plasma histidine measured
by Nightingale NMR in UK Biobank. The bet is that these variants change the NMR histidine reading without changing
histidine itself, so they may not be valid genetic instruments for histidine. This analysis reads five histidine
genome-wide association studies (two Nightingale plasma NMR biobanks, a 33-cohort NMR meta-analysis of mostly serum, a
cross-platform meta-analysis, and CLSA plasma mass spectrometry), compares the *CP* lead variant (rs10935742) with
every other UK Biobank histidine lead (one per ±500 kb) in each study, reads the 249 NMR traits at three *CP* variants and
the *ATP7B* Wilson disease variant H1069Q in the UK Biobank and Estonian Biobank meta-analysis, and asks whether the
histidine effects follow ceruloplasmin amount. The web page text is `content/bets/cp-histidine-nmr.json`.

## Inputs

All inputs are public and open access. `fetch_data.sh` downloads them (run from the repository root;
`CHECK_ONLY=1` only checks that each source answers). Locations follow `shared/paths.py`: `DL` below means
`DATA/cp-histidine-nmr/dl/`, with `DATA` defaulting to `data/`.

| Input | Version used | Location |
|---|---|---|
| UK Biobank NMR histidine (Zoodsma et al. 2025), harmonized, whole file | GWAS Catalog GCST90501120 (md5 checked) | `DL/gwas/` |
| Estonian Biobank NMR histidine (Tambets et al. 2026), as submitted, whole file | GWAS Catalog GCST90449390 (md5 checked) | `DL/gwas/` |
| Cross-platform histidine meta-analysis (Lotta et al. 2021), harmonized, whole file, P values only | GWAS Catalog GCST90010730 (md5 checked) | `DL/gwas/` |
| NMR histidine meta-analysis of up to 33 cohorts (Karjalainen et al. 2024), harmonized, rows at the regions below | GWAS Catalog GCST90301974 | `DL/rows/` |
| CLSA plasma histidine, Metabolon mass spectrometry (Chen et al. 2023), harmonized, rows at the regions below | GWAS Catalog GCST90200377 | `DL/rows/` |
| UK Biobank and Estonian Biobank NMR meta-analysis PheWeb, variant records for five variants | nmrmeta.gi.ut.ee API, December 2026 | `DL/pheweb/` |

The regions are the UK Biobank leads and the named variants, written by `01_ukb.py` to `results/regions.txt`; the
rows of the two indexed files are read there by remote tabix, one region per request. Serum ceruloplasmin effects come
from Table 3 of Nurm et al. 2026 (Estonian Biobank, n = 4,964) and are listed in `04_numbers.py`. Sample sizes in
`common.py` are the GWAS Catalog initial sample sizes of each accession (UK Biobank 450,015; Estonian Biobank 185,352;
33 cohorts 136,016; cross-platform 80,809; CLSA 8,223); the cross-platform size enters its expected |z|. The serum
and plasma strata of the 33-cohort study (90,223 and 45,793 people) are from the text of Karjalainen et al. 2024.

## Run order

`bash analysis/cp-histidine-nmr/run_all.sh all` runs everything (downloads are cached).
`bash analysis/cp-histidine-nmr/run_all.sh figures` rebuilds `numbers.json` and the figure from `results/`.
`python3 tools/check_repro.py cp-histidine-nmr` deletes the outputs, re-runs the pipeline, and checks that
`numbers.json` and the figure come out identical. Set `BB_PYTHON` to choose the interpreter (default `python3`). The
analysis used Python 3.12 with pandas 3.0, numpy 2.3, scipy 1.16, and matplotlib 3.10.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh files` | downloads the whole files and the PheWeb records | network, about 1.3 GB |
| `01_ukb.py` | UK Biobank leads: variants with P < 5 × 10⁻⁸ and minor allele frequency of at least 1%, clumped by distance (strongest first, one lead per ±500 kb); rows at the named variants; the regions file | one core, about two minutes |
| `fetch_data.sh rows` | rows of the two indexed files at the regions | network, several minutes |
| `02_read.py` | rows of every study at the regions (the two unindexed files are read in full) | one core, about four minutes |
| `03_pheweb.py` | the 249 NMR traits at the five named variants; histidine rank and traits with P < 10⁻⁵ | seconds |
| `04_numbers.py` | allele alignment, expected and observed effects at every lead, slopes, a sensitivity analysis with one lead per locus (leads within 1 Mb merged, the extended MHC as one locus), the ceruloplasmin check, `numbers.json` | seconds |
| `05_fig1.py` | Figure 1 (copied to `site/assets/figures/cp-histidine-nmr/`) | seconds |

## Method in brief

- Effects are per allele in SD units and are aligned to the UK Biobank effect allele by GRCh38 position and both
  alleles.
- Expected effect in another study: the UK Biobank effect, so expected z = UK Biobank beta / that study's standard
  error. The cross-platform file has P values only; its expected |z| is |beta| × √(2f(1 − f)n) with the UK Biobank
  allele frequency f and its sample size n, and its observed |z| is unsigned.
- Leads counted in a replication summary are those outside the *CP* region (rs10935742 ± 500 kb) with expected |z|
  of at least 8; a lead replicates when its effect has the same sign and P < 5 × 10⁻⁸.
- Slope: regression through the origin of a study's effects on the UK Biobank effects across all leads outside the
  *CP* region, weighted by the inverse variance of the study's effects. The *CP* deviation is (observed − slope ×
  UK Biobank effect) divided by the standard error of that difference, which combines the study's standard error, the
  UK Biobank standard error, and the slope's standard error.
- Ceruloplasmin check: histidine change per SD of ceruloplasmin change (rank-normalized in the source study) at each
  *CP* variant, multiplied by the ceruloplasmin effect of rs190025003 (in the 3′ UTR of *SUGT1*; r² = 1 with the
  *ATP7B* variant H1069Q, rs76151636, in the Estonian Biobank, as reported by Nurm et al. 2026; its own histidine
  estimate is also null), gives the histidine effect H1069Q would have if histidine followed ceruloplasmin amount.

## Outputs

- `results/`: UK Biobank leads and named rows, the regions file, every study's rows, the replication table and
  summary, PheWeb traits and summary, and the ceruloplasmin ratios.
- `numbers.json`: every number on the page that comes from this analysis; `cited_numbers.tsv` lists the others.
- `figures/fig1.pdf` and `figures/fig1.png`.

## Limits

The analysis compares published summary statistics; no study measured histidine in the same samples by NMR and mass
spectrometry. The mass-spectrometry comparison rests on one cohort of 8,223 people. The 33-cohort meta-analysis mixes
serum and plasma, so the residual *CP* effect there may come from its plasma cohorts: its ratio to the UK Biobank
effect (0.31) is close to the plasma share of the sample (0.34), the ratio expected if only the plasma cohorts carried
the full effect and every person contributed equal information. The published files do not separate the two. Ceruloplasmin effects come from
one study of 4,964 people, and the expected *ATP7B* effect assumes that histidine would change in proportion to
ceruloplasmin.
