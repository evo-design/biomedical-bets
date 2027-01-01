# kyat3-hmtb

Analysis behind the bet that KYAT3 may supply the last step of methionine salvage in people: common variants that
lower *KYAT3* expression raise 2-hydroxy-4-(methylthio)butanoate (HMTB, the methionine hydroxy analog) in blood and
cerebrospinal fluid, raise imidazole lactate, and lower α-ketoglutaramate, the product of glutamine transamination,
while kynurenate does not change.

Everything is computed from public summary statistics and expression data; nothing here needs individual-level data.

## Inputs

| Input | Version / access | Used for |
|---|---|---|
| GWAS Catalog harmonized summary statistics | read by remote tabix, December 2026 | effects of the *KYAT3* haplotype on metabolites and KYAT3 protein |
| CLSA plasma metabolome (Chen et al. 2023, PubMed 36635386) | 1,091 European-ancestry metabolite studies, no ratios | metabolome-wide scan at rs2765527 |
| GCKD plasma and urine (Schlosser et al. 2023) | GCST9026xxxx | HMTB, imidazole lactate, α-ketoglutaramate, kynurenate, methionine |
| Knight ADRC CSF and brain (Wang et al. 2024) and plasma (Yang et al. 2025) | GCST9031xxxx, GCST906xxxxx | same metabolites (no α-ketoglutaramate study in Knight ADRC plasma); KYAT3 protein in plasma (GCST90617717) |
| KYAT3 protein: INTERVAL (Sun et al. 2018), Knight ADRC CSF (Western et al. 2024) | GCST90241722 (no tabix index on the server; downloaded whole, 305 MB), GCST90421872 | protein QTL |
| eQTLGen phase I cis-eQTLs (Võsa et al. 2021) | 2019-12-11 release, FDR < 0.05 | blood *KYAT3* mRNA |
| GTEx v8 single-tissue eQTLs | GTEx API v2 | *KYAT3* mRNA in 43 tissues |
| Ensembl REST | GRCh38, 1000 Genomes phase 3 EUR | linkage with rs2765527, variant consequences, genes in the window |

`fetch_data.sh` documents and downloads every input (`CHECK_ONLY=1` only checks that each service answers). Downloads
go to `${BB_DATA:-data}/kyat3-hmtb/dl/` and are kept, so a second run only checks them.

## Run order

```
bash analysis/kyat3-hmtb/run_all.sh all       # fetch (SLURM job, about an hour when the EBI server is slow), then the steps below
bash analysis/kyat3-hmtb/run_all.sh figures   # numbers.json and figures from existing results/
```

| Step | What it does | Resources |
|---|---|---|
| `00_fetch_catalog.py` | GWAS Catalog study records; the CLSA scan set; `requests.tsv` | network, seconds |
| `01_fetch_rows.py` | records in the locus window, at the haplotype markers, or at rs2765527, by remote tabix | network, 1 core |
| `02_fetch_apis.py` | GTEx and Ensembl records; *KYAT3* rows of eQTLGen | network, 1 core |
| `03_assoc.py` | aligns every record to the HMTB-raising allele; CLSA scan; regional records and leads | 1 core, seconds |
| `04_gene.py` | GTEx, eQTLGen, protein, linkage, and consequences | 1 core, seconds |
| `05_numbers.py` | `numbers.json` | 1 core, seconds |
| `06_fig1.py`, `07_fig2.py` | figures (also copied to `site/assets/figures/kyat3-hmtb/`) | 1 core, seconds |

## Outputs

`results/cohort_panel.tsv` (each cohort look-up, aligned), `results/clsa_scan.tsv` (1,091 CLSA studies),
`results/locus.tsv` and `results/leads.tsv` (regional records), `results/gtex_kyat3.tsv`, `results/eqtlgen_kyat3.tsv`,
`results/ld_vep.tsv`, `results/locus_genes.tsv`, `results/gene.json`, `numbers.json`, `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}`.

## Methods in brief

Every effect is given per copy of the allele that raises HMTB in CLSA (rs2765527-T; for studies without rs2765527 the
first marker present among rs1409152-T, rs3753683-C, rs12144640-A, and rs3738055-A, all in near-complete linkage with
it in Europeans, r² 0.97 to 0.98). z is beta divided by its standard error. The Sun et al. 2018 file is in the older
harmonized format, so its harmonized GRCh38 position, alleles, beta, and rsID columns are used. The CLSA scan reads rs2765527 in every
European-ancestry metabolite study of Chen et al. with full summary statistics (named and unnamed metabolites, no
ratios) and uses a Bonferroni threshold of 0.05 divided by the number of studies read. GTEx effects are normalized
effect sizes of significant single-tissue eQTLs; eQTLGen effects are z scores (rows matched on the Ensembl gene ID,
because eQTLGen lists *KYAT3* under its old symbol *CCBL2*). Variant consequences (VEP, canonical transcripts) are
kept only for the alleles present at each position in the HMTB summary statistics, because VEP called by rsID reports
every dbSNP allele (rs3738055 has rare alleles that would be missense; its common A/G change is synonymous).

## Controls

- Chemistry controls: kynurenate (the product named in KYAT3's kynurenine aminotransferase activity), methionine, and
  other 2-hydroxy acids made by reduction of keto acids (phenyllactate, indolelactate, 4-hydroxyphenyllactate,
  α-hydroxyisovalerate, 2-hydroxy-3-methylvalerate) are read in the same people.
- The metabolome-wide CLSA scan is the background against which HMTB and imidazole lactate stand out.
- Gene assignment rests on eQTLs in 43 GTEx tissues and blood, three protein QTL studies, and the absence of
  protein-altering variants on the haplotype.

## What fails or stays open

The keto acid KMTB is not measured in any cohort read here; GTEx shows no significant *KYAT3* eQTL in liver or kidney;
the direction of effect and the α-ketoglutaramate and kynurenate results are exploratory. One variant in linkage with
rs2765527 (rs71921972) has a retired identifier and no VEP record. Colocalization was not run.
