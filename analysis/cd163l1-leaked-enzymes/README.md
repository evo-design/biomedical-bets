# cd163l1-leaked-enzymes

The bet: the *CD163L1* haplotype that carries the Asp588Asn missense variant (rs4072797-T), known to lower serum
lactate dehydrogenase (LDH), may also lower the blood levels of other enzymes that leak from cells, among them
glucose-6-phosphate isomerase (GPI) and sorbitol dehydrogenase (SORD), while sparing serum AST and ALT activity.

## Inputs

| Input | Version or access date | Used for |
|---|---|---|
| UK Biobank Olink summary statistics as reanalyzed by Loya et al. 2025 (GWAS Catalog harmonized files of GPI, SORD, GSR, ASS1, DNPEP, BLMH, CD163, NPTX2, PCBD1, and NADK) | downloaded December 29, 2026 | rows at rs4072797 and rs76502535 (Fig. 1B) |
| GWAS Catalog REST API v2: study list of PubMed 39789286; associations of rs4072797 and its proxies | December 29, 2026 | study accessions; catalogued effects in other cohorts (Fig. 1C to E) |
| Ensembl REST: linkage disequilibrium with rs4072797 in 1000 Genomes phase 3 Europeans (r² of at least 0.8), pairwise r² with rs76502535, variant alleles | December 29, 2026 | the haplotype's proxies and allele alignment |
| Pan-UK Biobank flat files (2021 release): serum AST (30650), ALT (30620), GGT (30730), and ALP (30610), inverse-rank-normalized, both sexes | December 29, 2026 | rows at both variants (Fig. 1E) |
| UniProt reviewed human proteome | release 2026_04 | EC numbers, signal peptides, transmembrane segments |

`fetch_data.sh` downloads everything into `${BB_DATA:-data}/cd163l1-leaked-enzymes/dl/` and keeps existing files.
Summary-statistics rows are read by remote tabix, so only the rows at the two variants are stored.

## Run order

`bash analysis/cd163l1-leaked-enzymes/run_all.sh all` from the repository root (all steps take seconds on one core):

1. `fetch_data.sh`: downloads (cached).
2. `01_olink.py`: UK Biobank Olink effects at both variants, aligned to the T allele, with UniProt annotation
   (`results/olink_rows.tsv`).
3. `02_catalog.py`: catalogued associations of rs4072797 and its 40 proxies aligned to the haplotype allele, with
   standard errors derived from the reported P values (`results/catalog_rows.tsv`, with European r² as `r2_eur`), and
   the linkage disequilibrium quoted on the page (`results/haplotype_ld.tsv`: European r² of every queried variant, and
   pairwise r² and D' with rs4072797 for rs76502535 in Europeans, the AASK leads in Africans, and the Korean LDH lead in
   East Asians).
4. `03_panukb.py`: Pan-UK Biobank enzyme activities in the European-ancestry analysis (`results/panukb.tsv`), and the
   same rows for every ancestry group and the cross-ancestry meta-analysis (`results/panukb_ancestry.tsv`).
5. `08_numbers.py`: `numbers.json`, every number shown on the page.
6. `09_fig1.py`: `figures/fig1.{pdf,png}`, copied to `site/assets/figures/cd163l1-leaked-enzymes/`.

`run_all.sh figures` runs steps 5 and 6 from existing results.

## Controls and caveats

- The two variants are in complete linkage disequilibrium in Europeans (r² = 1, D' = 1) and give the same Olink effects.
- Plasma CD163, encoded next to *CD163L1*, is not moved by the haplotype (P = 0.06).
- The same allele raises NADK, PCBD1, and NPTX2, so the haplotype does not lower every intracellular enzyme.
- Catalogued effects come from different platforms (Olink, SomaScan, clinical chemistry), fluids, and ancestries and are
  not on a common scale. Proxies were chosen in Europeans; the AASK leads have D' of at least 0.99 with rs4072797 in
  1000 Genomes Africans (r² 0.62 to 1), and the Korean lead r² 0.99 in East Asians.
- The two cerebrospinal fluid rows (2024 and 2026) are analyses of the same SomaScan samples, not two cohorts.
- The aminotransferase null (Pan-UK Biobank) and the LDH effect (Iceland) come from different cohorts. In Iceland the
  same allele also left serum AST unchanged (effect -0.001, P = 0.95; Kristjansson et al. 2016, Supplementary Table 6).
  In the African-ancestry group of Pan-UK Biobank, where the allele is common (0.32) and the haplotype differs, AST is
  nominally lower (-0.045 SD, P = 0.015); the cross-ancestry meta-analysis shows no change (P = 0.30).
- UK Biobank Olink P values are as deposited (Quickdraws mixed-model test) and are smaller than beta/SE implies;
  intervals use the deposited standard errors.
