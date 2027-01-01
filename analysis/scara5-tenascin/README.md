# scara5-tenascin: alleles that lower SCARA5 raise plasma tenascin-C, tenascin-N, and matrilin-2

The bet: at four variants in and near *SCARA5*, the allele that lowers plasma SCARA5 raises plasma tenascin-C (TNC), tenascin-N
(TNN), and matrilin-2 (MATN2) in UK Biobank, and the rise in TNC replicates on SomaScan and by mass spectrometry, so the
scavenger receptor SCARA5 may clear these matrix proteins from blood. This folder reproduces every number and the
figure on the page from public summary statistics and public APIs.

## Inputs

| Input | Version / accession | Used for |
|---|---|---|
| UKB-PPP Olink Explore GWAS (Loya et al. 2025), GWAS Catalog harmonized files | GCST90470533 (SCARA5), GCST90470895 (TNC), GCST90469864 (MATN2), GCST90470927 (TNN), GCST90470930 (TNXB), GCST90470929 (TNR), GCST90471065 (VWF), GCST90468793 (CLU), GCST90470321 (PRELP); chr8:27.55-28.10 Mb | allelic series, ratios, coloc, locus |
| Replication GWAS, GWAS Catalog harmonized files | GCST90161997 (Qatar SomaScan TNC), GCST90453210 (mass-spectrometry TNC, Niu et al. 2025), GCST90616955 (Knight ADRC SomaScan SCARA5), GCST90425965 and GCST90421103 (CSF SomaScan TNC and SCARA5), GCST90945061, GCST90944550, GCST90944923, GCST90944417 (CSF Olink Explore HT TNC, SCARA5, TNN, MATN2); chr8:27.80-28.00 Mb | replication, CSF |
| GWAS Catalog associations and study records | rs2685412 and rs2685417 (Fenland GCST90249798; AGES-Reykjavik GCST90088611, whose harmonized file has no tabix index); sample sizes | cataloged replication, n |
| GTEx Portal API v2 | gtex_v8 and gtex_v10 single-tissue eQTLs of chr8_27953086_C_G_b38 | expression direction |
| Ensembl REST | 1000 Genomes phase 3 EUR LD between rs2685412 and rs2685421, rs2685417, rs2726951, rs1996775, rs11783561, and between rs1996775 and rs11783561; protein-coding genes in chr8:27.55-28.10 Mb | LD, figure gene track |
| 1000 Genomes phase 3 (release 20130502, GRCh37), AWS copy | phased genotypes of 8:27,700,000-27,830,000 (remote tabix), the VCF column header, and the sample panel | signed LD among the leads in Europeans, joint model |

`fetch_data.sh` downloads everything to `${BB_DATA:-data}/scara5-tenascin/dl/` (about 50 MB). Windows of the GWAS files
are read by remote tabix (`fetch_regions.py`, listed in `regions.tsv`); the APIs are queried by `fetch_api.py`; the
1000 Genomes window is read with the `tabix` command.

The GWAS Catalog association and study records, the GTEx API, and the Ensembl REST endpoints are live services, so a
fresh download into an empty folder can differ if a record is re-curated. The files used for the page have these
sha256 values (`cd ${BB_DATA:-data}/scara5-tenascin/dl && sha256sum -c` with the block below saved to a file confirms
that a new download matches):

```
71edac5322d11aa75088de93896bbe490ab653b4d8c38880533fe7e2090556da  1kg/header.vcf
b4023dc6ee2d62ee89c8d4d347db4d348e65518d66d346574cdae7a4bbd76858  1kg/integrated_call_samples_v3.20130502.ALL.panel
dec77b02ab0061faaf7a885152e1d65b7d1433759d59f0730202c1287ab04f74  1kg/region_chr8_27700000_27830000.vcf
0550a83d638c93e8a291010e6ac3081200fafa4ad7aaa33e6aef27026a43b3aa  ensembl/genes_chr8_27550000_28100000.json
09f2f48d23b5bbc47897b3e6ce11f44152347bd3a71f0829dae44d3df7f9b2aa  ensembl/ld_rs1996775_rs11783561.json
a10d15d9b69748308b132fea67272cea6dd43429e3f03f680c741a98998ed1d9  ensembl/ld_rs2685412_rs11783561.json
fab063c538e5fd0ccffe691e45db0bed728f9781c08b4f759e5908cab9e5095d  ensembl/ld_rs2685412_rs1996775.json
bb45818fc67bf38bb2e4179947c5af9d3af1fc5bc430ee3794f78389af8a23fc  ensembl/ld_rs2685412_rs2685417.json
598cb41b9d0e71ec50c32c9d133ca6075950c117f6c1b02ac20c71fbdfa69416  ensembl/ld_rs2685412_rs2685421.json
0ff4a42ec0819700ab1da6ec62359a7564633ea7677b2b8d3c0566b5af116d72  ensembl/ld_rs2685412_rs2726951.json
899fc4c801fbc3fd7d1c78f1721e4df87b6b62f0b1843cb7e43d51a44163fb63  gtex/rs2685412_v10.json
c3394b722c8a4017dffefabe5d9b3939ba1fa61c31d561463bd73c6f45e940b5  gtex/rs2685412_v8.json
85ffd698eb22391497543ec1eaacf5ea30d1d75e7b8200202fc8fa6127f999f7  gwascat/assoc_rs2685412.json
f733e8e98eb4aa7a0315f9ca88ef4083bd3c7d0154f8dc5d5e356d1720f11754  gwascat/assoc_rs2685417.json
d9e281887ada4ed29a9961f98e7e38cdfa193782b3010c7c7a5a681b55fc6ca0  gwascat/study_records.json
87c93071e59ad4754f23916d9a9d0b672766f98a4125d743df498875482fff13  rows/GCST90161997__8_27800000_28000000.tsv
4bf52e39f7b4bb5567ad7d21a24207d641a1f5c024f267019279cbf7f69a8df8  rows/GCST90421103__8_27800000_28000000.tsv
708c94b67a509978aaa7315c0b53f94d6814ad95f4db4d85ed936b743e183bd4  rows/GCST90425965__8_27800000_28000000.tsv
bae40a4c4b430cb858d96da653bad3aad58cccff42a428720e2613e3b8a17169  rows/GCST90453210__8_27800000_28000000.tsv
d9c1be035b2b3c47dba96c7fbf75b541c9c13312ace70b5ff678d46ef22c838b  rows/GCST90468793__8_27550000_28100000.tsv
35f605d4daca2f08a5dee9a295d7d1fc4c980f4e3a089ded6b75711633fc5206  rows/GCST90469864__8_27550000_28100000.tsv
c829080797b2690c2bffdd5293d4312f381cb69adf8b981f4c79e2d8e2dd72ca  rows/GCST90470321__8_27550000_28100000.tsv
8da88e2d7640158700a1ff817f078008c6acedf4adf7d418de879a9333bc7f51  rows/GCST90470533__8_27550000_28100000.tsv
0051bdd744d62a049e6c903341b70c495e76a766483f0a65642bc71bcf1b197a  rows/GCST90470895__8_27550000_28100000.tsv
529a17d30a3eae4ba70cfd1a4c53986de8288f9f550fc93d8c384dd431533566  rows/GCST90470927__8_27550000_28100000.tsv
1f74fddce56a58c2d4e3d54418dd464d38bc538e69ce05cb768340fd5216b07f  rows/GCST90470929__8_27550000_28100000.tsv
0503d67936e058540805abb7c3e68c041fe4e49476d2bb32934ec79af7192b45  rows/GCST90470930__8_27550000_28100000.tsv
51aa08183578639793f1caa5066becd5c4b1e4d027ae9a550503f5898202bce7  rows/GCST90471065__8_27550000_28100000.tsv
c604c7aaaa3ae856a26670531287917f0d4cf0cd72f65c544416244766963060  rows/GCST90616955__8_27800000_28000000.tsv
d0785848d4c9d127d698e06e742ee9a96d4dda891934c5ffcfc023fa65ca3b95  rows/GCST90944417__8_27800000_28000000.tsv
f44b9d7939e0eece8dc1633e42f158072325446368e7cec16f62049dcd386cd3  rows/GCST90944550__8_27800000_28000000.tsv
7b949982088633a52482a69696debcd43b606a877e8cb7bbafc6bf41e810e61d  rows/GCST90944923__8_27800000_28000000.tsv
6ce33ea72f0072cdf6ae976be939bc87d8060f3de81a13eb8cf1114b2d8408a3  rows/GCST90945061__8_27800000_28000000.tsv
```

## Run order

`bash analysis/scara5-tenascin/run_all.sh all` (from the repository root; seconds per step, one core, no SLURM):

1. `fetch_data.sh`: downloads (cached).
2. `01_plasma.py`: nine UKB-PPP proteins at the four leads (rs2685412, rs1996775, rs11783561, rs77422482), oriented to
   the allele that lowers SCARA5; Wald ratios of TNC, MATN2, and TNN on SCARA5 (second-order delta-method SE) with
   their inverse-variance mean and Cochran's Q; coloc.abf (priors 1e-4, 1e-4, 5e-6); the strongest variant per protein; the locus table.
3. `02_replication.py`: the same alleles in the other plasma and CSF studies; the cataloged Fenland and AGES rows.
4. `03_annot.py`: GTEx eQTLs, LD, genes; signed LD among the leads from 1000 Genomes European haplotypes, an
   approximate joint model of the four leads (z_joint = (R^-1 z)_j / sqrt((R^-1)_jj), as in GCTA-COJO), and the ratio
   heterogeneity test by generalized least squares allowing for LD between the leads.
5. `04_numbers.py`: `numbers.json`.
6. `05_fig1.py`: `figures/fig1.{pdf,png}`, copied to `site/assets/figures/scara5-tenascin/`.

`run_all.sh figures` reruns steps 5 and 6 only.

## Outputs

`results/`: `allelic_series.tsv`, `ratios.tsv`, `coloc.tsv`, `top_variants.tsv`, `locus.tsv`, `replication.tsv`,
`catalog_rows.tsv`, `study_n.tsv`, `gtex_eqtl.tsv`, `ld.tsv`, `genes.tsv`, `ld_1kg_eur.tsv`, `joint.tsv`,
`ratios_ld.tsv`. `numbers.json` holds every number shown on the page;
`cited_numbers.tsv` lists parameters, identifiers, and the numbers cited from Deming et al. 2016.

## Controls and caveats

- Specificity: tenascin-R, clusterin, and PRELP, measured in the same window, as comparisons; VWF, a known SCARA5 ligand,
  as a positive control. No panel-wide scan was run at rs2685412.
- Replication of TNC on SomaScan and by mass spectrometry; MATN2 and TNN have UKB-PPP Olink data only.
- The ratios are heterogeneous across signals, coloc of TNC with SCARA5 gives PP4 0.67 (the locus has several signals),
  and CSF directions do not follow plasma; all are reported.
- The leads are in partial LD (rs2685412-G lies almost only on rs11783561-C haplotypes, D' = 1.00). In the joint model
  with 1000 Genomes European LD, rs2685412, rs77422482, and rs1996775 keep inverse SCARA5 and TNC effects (rs1996775
  with both signs reversed), while the SCARA5 effect of rs11783561 is explained by LD with rs2685412. The reference LD
  comes from 503 people, so the joint model is approximate; no in-sample LD matrix was available.
- The heterogeneity test does not model the correlated errors of SCARA5 and the ligands, which were measured in the
  same people.
