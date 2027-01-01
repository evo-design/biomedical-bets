# anti-il1a-olink

Hypothesis: the HLA-DRB1*13:02–DQB1*06:04 haplotype raises natural IgG against IL-1α, and these antibodies may explain
why carriers show lower plasma IL-1α on the Olink platform while SomaScan and a bead immunoassay show no decrease.
The page is `content/bets/anti-il1a-olink.json`; the figure is `figures/fig1.png`.

## What the code does

1. `01_ld.py` builds HLA allele dosages (two-field alleles and one-field groups of HLA-A, -B, -C, -DQB1 and -DRB1)
   for 1000 Genomes samples from the published HLA types and correlates each with every biallelic MHC SNP
   (minor allele frequency at least 0.5%). Panels: 503 Europeans, the 387 Europeans with complete two-field DRB1
   and DQB1 types, and 504 continental Africans (YRI, LWK, GWD, MSL, ESN). SNP positions are lifted from GRCh37 to
   GRCh38 with the UCSC chain (a small chain reader in `common.py`). One residue marker is added: the dosage of DQB1
   alleles with alanine or aspartate at mature-protein position 71 (the conditional IL-1α marker
   AA_DQB1_71_..._AD of Krishna et al.), read from the IPD-IMGT/HLA 3.66.0 DQB1 protein alignment; in the European
   panel these are the DQB1*05 and DQB1*04 alleles (`results/dqb1_residue71_eur.tsv`).
2. `02_assoc.py` matches every summary-statistic file to the 1000 Genomes SNPs (position and alleles; palindromic
   SNPs dropped; DBDS rows with info below 0.8 dropped), then computes
   - the aligned z of the DRB1*13:02 tag rs7451882 (r² 1.00) in seven DBDS anti-cytokine autoantibody GWAS;
   - the mean aligned z over the 127 European DRB1*13:02 tags (r² ≥ 0.8) in each IL-1α dataset, with the z
     expected if carriers truly had less IL-1α: −β √(2pqN) × mean |r|, where β = √(VE / 2pq) is the per-allele
     effect in SD implied by the variance explained (VE) in Krishna et al. Supplementary Data 11, and N is the mean
     per-SNP sample size over the matched tags where the file reports one (UK Biobank, SCALLOP, Knight ADRC, and KORA)
     and otherwise the study's initial sample size in its GWAS Catalog record (hard-coded in `DATASETS`, checked
     against the GWAS Catalog REST API on 28 December 2026 and listed in `cited_numbers.tsv`); for the African
     cohort, 152 African tags (r² ≥ 0.5) and the African allele frequency;
   - Stouffer combinations (√N weights, with the same N) of the SomaScan cohorts;
   - the same mean z for 15 IL-1-family proteins (UK Biobank Olink) and 3 (SCALLOP);
   - the cross-allele test (the 11 of the 19 two-field DRB1 alleles in the European panel whose best non-palindromic
     tag among SNPs present in both the antibody and the UK Biobank file reaches r² ≥ 0.8; the selection uses no
     UK Biobank effect estimates; Spearman ρ of antibody z against UK Biobank Olink IL-1α z, with and without DRB1*13:02);
   - MHC profile correlations between anti-IL-1α IgG and Olink IL-1α (SNPs with |z| ≥ 4 in either; also restricted
     to SNPs with |r| ≤ 0.1 to both DRB1*13:02 and DQB1*06:04), and the same against the six other antibodies;
   - single-marker fits of each MHC z-profile (387 fully typed Europeans);
   - the IL-1α rows of the Krishna et al. tables (read from the original Excel files with a pinned xlrd wheel).
3. `03_numbers.py` writes `numbers.json`; `04_fig1.py` draws Figure 1 and copies it to the site.

## Inputs (`fetch_data.sh`, into `$BB_DATA/anti-il1a-olink`)

| Input | Source | Version / access |
|---|---|---|
| 1000 Genomes MHC genotypes, sample panel | ftp.1000genomes.ebi.ac.uk, release 20130502 (remote tabix 6:28477797-33448354) | phase 3 v5a |
| HLA types of 1000 Genomes samples | 20181129_HLA_types_full_1000_Genomes_Project_panel.txt (Abi-Rached et al. 2018) | 2018 |
| hg19 to hg38 chain | UCSC liftOver | downloaded 26 Dec 2026 |
| HLA-DQB1 protein alignment | IPD-IMGT/HLA (github.com/ANHIG/IMGTHLA, tag v3.66.0-alpha, `alignments/DQB1_prot.txt`) | release 3.66.0, sha256 9a0e4819... |
| DBDS anti-cytokine autoantibody GWAS | Zenodo 10.5281/zenodo.19483219 (von Stemann et al. 2026), whole-cohort files, chr6 28.0-34.5 Mb | CC BY 4.0 |
| Krishna et al. 2024 Supplementary Data 1-21 | Nature Communications, MOESM4 zip | sha256 1b00fe5f... |
| UK Biobank Olink (Loya et al. 2025) | GWAS Catalog GCST90469564-GCST90469595, harmonised | remote tabix |
| SCALLOP Olink (Zhao et al. 2023) | GCST90274803, -804, -805, -812 | remote tabix |
| Continental African Olink (Soremekun et al. 2026) | GCST90648194 | remote tabix |
| Pregnancy bead immunoassay (Cakir et al. 2026) | GCST90809104, GCST90809151 | remote tabix |
| Qatar SomaScan (Thareja et al. 2023) | GCST90162159 | remote tabix |
| Knight ADRC SomaScan (Yang et al. 2025) | GCST90621891 | full file, filtered |
| KORA SomaScan (Suhre et al. 2017) | GCST90101160 | full file, filtered |
| AGES SomaScan (Gudjonsson et al. 2022) | GCST90088784 | full file, filtered |
| INTERVAL SomaScan (Sun et al. 2018) | GCST90241573 | full file, filtered |
| xlrd 2.0.1 wheel | PyPI | sha256 6a33ee89... |

## Run

```
bash analysis/anti-il1a-olink/run_all.sh all       # fetch (cached), SLURM job for steps 01-02 (~10 min, <3 GB), numbers, figure
bash analysis/anti-il1a-olink/run_all.sh figures   # numbers.json and Figure 1 from results/
```

Python 3.12 with numpy, pandas 3, scipy and matplotlib (`BB_PYTHON`). Steps 01 and 02 run in one SLURM job
(`compute.sbatch`, partition cpu or cpu_preemptible, 1 core, 8 GB).

## Outputs

`results/ld_summary.json`, `hla_markers_eur.tsv`, `dqb1_residue71_eur.tsv`, `antibody_specificity.tsv`, `platform_tests.tsv`,
`il1_family_ukb.tsv`, `cross_allele.tsv`, `mirror_scallop.tsv.gz`, `haplotype_fits.tsv`, `krishna_rows.tsv`,
`assoc_summary.json`; `numbers.json`; `figures/fig1.{pdf,png}`.

## Controls and what fails

- Antibody specificity: the tag barely moves six other anti-cytokine antibodies (z −1.09 to 2.69).
- Protein specificity: 14 other IL-1-family proteins on Olink stay within |z| ≤ 2.47 at the tags.
- Profile controls: the MHC profile of Olink IL-1α correlates with the six other antibodies at |r| 0.06-0.47,
  against −0.92 for anti-IL-1α.
- Known positive: Krishna et al. report DRB1*13:02 as the IL-1α lead; our SNP-level UK Biobank analysis reproduces
  the expected size (z −14.37 against −14.79 expected).
- Not resolved: no IL-1α assay in the datasets analyzed here has a cis association at p < 5e-8, so masking (an Olink
  artifact) and true depletion (with insensitive non-Olink assays) cannot be separated. The continental African Olink cohort
  (525 people) points the same way but is underpowered. DRB1*13:02 and DQB1*06:04 cannot be separated.
- The Qatar Genome Programme cohort (Arab ancestry) and the mixed-ancestry pregnancy cohort are scored with European
  tags and the European allele frequency, so their expected z values are approximate; the four-cohort European
  SomaScan combination excludes both.
