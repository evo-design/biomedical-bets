# dr13-ra-pleiotropy

Hypothesis: the strong protection from rheumatoid arthritis reported for an MHC-only polygenic score of natural
anti-IL-1α IgG may reflect pleiotropy of HLA-DRB1*13 alleles. DRB1*13:02 raises the antibody and DRB1*13:01 lowers
it, yet both protect equally against rheumatoid arthritis overall in FinnGen and UK Biobank (in FinnGen seropositive
arthritis DRB1*13:01 protects more, the opposite of what an antibody effect predicts), and across HLA class II alleles
antibody level does not track arthritis risk. These comparisons and the UK Biobank lookups are exploratory. The page
is `content/bets/dr13-ra-pleiotropy.json`; the figure is `figures/fig1.png`.

## What the code does

1. `01_tags.py` builds dosages of HLA-DRB1 and HLA-DQB1 two-field alleles (frequency at least 1% among samples typed
   at that locus) for the 503 European 1000 Genomes samples, correlates each with every biallelic MHC SNP (minor
   allele frequency at least 0.5%), lifts SNPs to GRCh38 with the UCSC chain (a small chain reader in `common.py`),
   and matches them to the DBDS anti-IL-1α IgG GWAS by position and alleles (palindromic pairs dropped). For each
   allele it records the best tag (largest r²; first maximum in 1000 Genomes order) and the tag's z aligned to the
   allele. It also writes the linkage of rs7451882 (DRB1*13:02), rs116067873 (DRB1*13:01) and rs13207893 (the
   strongest antibody SNP) with those alleles, and their DBDS rows.
2. `02_assoc.py` reads the three SNPs in 11 FinnGen release 12 endpoints and 9 Pan-UK Biobank phecodes (European
   ancestry), pools the two cohorts (fixed-effect inverse variance, with the z test of their difference), compares
   DRB1*13:02 with DRB1*13:01 (antibody difference in SD per allele against the arthritis log odds ratio
   difference, overall and in FinnGen seropositive and seronegative arthritis), and correlates antibody z with FinnGen arthritis log odds ratio across alleles whose best tag has
   r² ≥ 0.9, carries the same SNP identifier in 1000 Genomes and DBDS, and is present in FinnGen (alleles sharing a
   tag count once; a variant that drops the identifier rule is also reported). DRB1*13:02 has 31 SNPs tied at
   r² = 1 and its first-ranked tag is absent from FinnGen, so a sensitivity version enters it through rs7451882 in
   place of DQB1*06:04, which shares its haplotype (so that the haplotype counts once). DRB1 and DQB1 alleles on the
   same haplotype otherwise enter as separate points, so the points are not independent.
3. `03_numbers.py` writes `numbers.json`, including the primary checks of the competing antibody hypothesis in
   FinnGen at rs7451882-G (protection at one-sided P < 0.05 from at least two of gout, pericarditis, and hidradenitis
   suppurativa, as well as lower hidradenitis and coronary heart disease); `04_fig1.py` draws Figure 1 and copies it
   to the site.

## Inputs (`fetch_data.sh`, into `$BB_DATA/dr13-ra-pleiotropy`)

| Input | Source | Version / access |
|---|---|---|
| 1000 Genomes MHC genotypes, sample panel | ftp.1000genomes.ebi.ac.uk, release 20130502 (remote tabix 6:28477797-33448354) | phase 3 v5a |
| HLA types of 1000 Genomes samples | 20181129_HLA_types_full_1000_Genomes_Project_panel.txt (Abi-Rached et al. 2018) | 2018 |
| hg19 to hg38 chain | UCSC liftOver | sha256 3830230b... |
| DBDS anti-IL-1α IgG GWAS | Zenodo 10.5281/zenodo.19483219 (von Stemann et al. 2026), whole-cohort file, chr6 28.0-34.5 Mb | CC BY 4.0 |
| FinnGen release 12 | storage.googleapis.com/finngen-public-data-r12: manifest and 11 endpoints, remote tabix 6:32400000-32720000 (GRCh38) | R12 |
| Pan-UK Biobank | pan-ukb-us-east-1.s3.amazonaws.com: phenotype manifest and 9 phecode flat files, remote tabix at three SNPs (GRCh37) | 2024 release |

The 1000 Genomes, chain and DBDS files are the same as those of the sibling page anti-il1a-olink, so `fetch_data.sh`
copies them from `$BB_DATA/anti-il1a-olink` when present (override with `LOCAL_CACHE`).

## Run

```
bash analysis/dr13-ra-pleiotropy/run_all.sh all       # fetch (cached), steps 01-04 (about 2-5 min, 1 core, ~1.1 GB)
bash analysis/dr13-ra-pleiotropy/run_all.sh figures   # numbers.json and Figure 1 from results/
```

Python 3.12 with numpy, pandas, scipy and matplotlib (`BB_PYTHON`); htslib `tabix` and `bgzip` for the downloads.
No step needs SLURM.

## Outputs

- `results/allele_tags.tsv`: best tag and aligned antibody z for each DRB1/DQB1 allele.
- `results/snp_ld.tsv`, `results/dbds_snps.tsv`: linkage and DBDS rows of the three SNPs.
- `results/finngen_snps.tsv`, `results/panukb_snps.tsv`: disease associations of the three SNPs.
- `results/pooled.tsv`: two-cohort pooled estimates and heterogeneity.
- `results/allele_ra.tsv`, `results/assoc_summary.json`: across-allele comparison and the DRB1*13 contrast.
- `numbers.json`, `figures/fig1.{pdf,png}`.
