# or5m3-pineapple

Hypothesis: the ability to identify the pineapple odor of the Sniffin' Sticks smell test depends in part on the
olfactory receptor gene *OR5M3*. The strongest pineapple-identification locus of a genome-wide meta-analysis
(Förster et al. 2025; lead rs669453 at 11q12.1) is, in Europeans, the union of two mutually exclusive *OR5M3*
missense alleles, Leu84Phe (84F) and Asn3Ser (3S), with equal per-copy effects. Haplotypes carrying 84F without the
linked *OR5M10* and *OR5M1* alleles favor *OR5M3* on the 84F half; on the 3S half, *OR5M3* cannot be separated from
linked *OR5M9*, *OR5M11*, and *OR5M10* alleles.

## Inputs (all public; `fetch_data.sh` downloads them into `${BB_DATA:-data}/or5m3-pineapple/dl/`)

| Input | Version / access | Used for |
|---|---|---|
| Odor-identification GWAS meta-analysis (Förster et al. 2025), 12 odors and total score, "all" stratum | Leipzig Health Atlas data files 628-640 (GRCh38); chr11:55.55-57.25 Mb rows kept | z, P, and joint and conditional tests |
| 1000 Genomes phase 3 phased genotypes | release 20130502, AWS mirror, chr11:55.4-57.0 Mb (GRCh37), remote tabix | haplotypes and linkage (LD) |
| UCSC hg38ToHg19 liftOver chain | hgdownload.soe.ucsc.edu | GRCh38 to GRCh37 positions |
| Ensembl GRCh37 REST (overlap and VEP) | grch37.rest.ensembl.org, December 2026 | gene positions, protein-altering variants |
| UniProt Q8NGP4 (OR5M3) | rest.uniprot.org, December 2026 | predicted N-glycosylation site at Asn3 |
| Pan-UK Biobank coffee intake (field 1498, both sexes) | pan-ukb-us-east-1 flat file, chr11:56.2-56.45 Mb by remote tabix | UK Biobank check of the two-allele model |
| May-Wilson et al. 2022 strawberry liking | GWAS Catalog GCST90094849, harmonized file, chr11:56.4-56.6 Mb | strawberry liking |

## Run order (from the repository root)

```
bash analysis/or5m3-pineapple/run_all.sh all       # fetch (cached), steps 1-3, numbers, figures (about 3 minutes)
bash analysis/or5m3-pineapple/run_all.sh figures   # numbers.json and figures from existing results/
```

All steps are light (one core, under 2 GB of memory) and run without SLURM.

1. `00_fetch_ensembl.py` (called by `fetch_data.sh`): Ensembl gene/CDS features and VEP of every 1000 Genomes variant
   within 2 bases of a CDS.
2. `01_haplotypes.py`: r² between the lead and carrying 84F or 3S in each superpopulation; European lead haplotypes
   grouped by coding alleles; every protein-altering variant and the best two-allele union within each gene.
3. `02_forster.py`: lead, 84F, and 3S in the 13 traits; joint per-allele effects and heterogeneity (per-allele scale
   from each allele's meta-analysis standard error, with 1000 Genomes frequency scaling as a sensitivity column); 3S
   conditional on the lead; joint chi-square of competing coding models, including one-allele additions with the other
   half of the locus held fixed; quality of the model variants; conditional residual scan; the second 11q12.1 signal.
4. `03_ukb.py`: Pan-UK Biobank coffee intake (union and 84F-only predictions for 3S; model comparisons) and strawberry
   liking (lead, 3S, and 3S conditional on the lead).
5. `08_numbers.py` writes `numbers.json`; `09_fig1.py` and `10_fig2.py` draw the figures and copy them to
   `site/assets/figures/or5m3-pineapple/`.

## Outputs

`results/` (small TSV tables), `numbers.json`, `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}`.

## Methods and controls

- z-scores are per 1000 Genomes alt allele, which for the lead, both *OR5M3* alleles, and the neighboring coding alleles
  is the minor allele carried on the lead haplotype. Forster positions are lifted to GRCh37 and matched on the exact
  allele pair; palindromic sites with European frequency 0.4-0.6, or any site whose frequency differs from 1000 Genomes
  Europeans by more than 0.2 (0.15 for palindromic sites), are dropped.
- Joint chi-square of a model = zᵀR⁻¹z with R from 1000 Genomes European haplotypes; conditional z of each variant
  given a set S = (z_j − r_jSᵀR_SS⁻¹z_S) / sqrt(1 − r_jSᵀR_SS⁻¹r_jS). The residual scan uses well-imputed variants
  (info ≥ 0.9, n ≥ 0.9 × 18,700, all four studies, European frequency 1-99%); variants with less than 5% of their
  variance left after conditioning (near-perfect proxies of the model variants) are not tested. Fig. 1B plots the same
  set.
- Internal controls: the two-allele model must reproduce the lead's z; an 84F-only model makes an opposite-sign
  prediction for 3S (+1.57), which the data reject; the lead is null for the 11 other odors; competing coding models
  in *OR5M10*, *OR5M1*, *OR5M9*, and *OR5M11* are scored the same way; UK Biobank coffee intake is an independent
  cohort for the union test.
- What fails or stays open: on the 3S half, *OR5M3* is inseparable from four *OR5M9* missense alleles (r² 1.000) and
  the *OR5M11* stop and *OR5M10* frameshift (r² 0.955); 3S has coffee and rose effects that 84F lacks; the pineapple
  pen lists no furaneol (the coffee pen lists it at under 0.1%); the 84F-only contrast rests on 22 reference
  haplotypes; the coffee-intake replication of that contrast has P = 0.058; in Africans, 27 of 68 lead haplotypes carry
  neither allele.
