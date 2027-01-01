# ctsh-coronary-locus

**Hypothesis.** The genetic link between plasma cathepsin H (CTSH) and coronary heart disease at 15q25 may come from a
regulatory signal shared with the neighboring genes MORF4L1 and ADAMTS7 rather than from the amount of cathepsin H in
blood. The Olink CTSH pQTL rs7165139 colocalizes with FinnGen coronary heart disease (Open Targets H4 0.975), but the
four main CTSH pQTL signals, which change the protein 1.6 to 2.2 times as much per allele and are unlinked to
rs7165139, give 4.8 to 6.7 times smaller coronary effects per SD of CTSH in FinnGen and mostly null or opposite effects in
Pan-UK Biobank. rs7165139 tags the second FinnGen coronary signal at the locus, which colocalizes equally well with
MORF4L1 and ADAMTS7 expression. Web copy: `content/bets/ctsh-coronary-locus.json`.

Every number on the page is regenerated from public data by the scripts below and stored in `numbers.json`; analysis
parameters, identifiers, and literature values are listed in `cited_numbers.tsv`. References are checked with
`python3 shared/bibcheck.py analysis/ctsh-coronary-locus/refs.tsv`.

## Inputs (all public; `fetch_data.sh` downloads them)

| Input | Version / access | Used for |
|---|---|---|
| Open Targets Platform (Buniello et al. 2025) | release 26.12 bulk parquet: `study`, `credible_set`, `credible_set_variant`, `colocalisation`, `l2g_prediction`, `target` (about 16 GB; EBI FTP over HTTP) | Olink CTSH study `UKB_PPP_EUR_CTSH_P09668_OID20113_v1` (credible sets, lead betas), INTERVAL SomaScan CTSH study, FinnGen `I9_CHD` chromosome 15 credible sets, their colocalization rows and locus-to-gene scores |
| FinnGen release 12 (Kurki et al. 2023) | `I9_CHD`, chr15:77.90-79.95 Mb by remote tabix; release manifest | coronary heart disease effects at every cis CTSH lead |
| Pan-UK Biobank (Karczewski et al. 2025) | phecode 411.4 (coronary atherosclerosis), GRCh37 15:78.19-80.25 Mb by remote tabix; EUR columns | replication |
| eQTL Catalogue QTD000584 (Sun et al. 2018, INTERVAL SomaScan) | CTSH aptamer rows at six lead positions, remote tabix | Olink against SomaScan |
| 1000 Genomes phase 3 | chromosome 15 genotype rows of eight lead variants (GRCh37) by remote tabix, and the sample panel | haplotype r2 among 503 Europeans |
| Ensembl REST (GRCh38) | gene lookups (ADAMTS7, MORF4L1, CTSH, RASGRF1, CHRNA5, PSMA4); pairwise LD with rs7165139 (kept for reference). The endpoint is unversioned; the copies used (December 27, 2026) give CTSH as ENSG00000103811.20, chr15:78,921,058-78,949,574, which sets the 1 Mb cis window | locus panel; cis window |
| UCSC liftOver chain | `hg38ToHg19.over.chain.gz` | GRCh38 to GRCh37 positions |

The Open Targets datasets may be symbolic links to an existing complete copy of the same release; `fetch_data.sh`
only checks them.

## Run order (from the repository root)

```
bash analysis/ctsh-coronary-locus/run_all.sh all       # everything (cached downloads; step 1 on SLURM)
bash analysis/ctsh-coronary-locus/run_all.sh figures   # numbers.json and the figure from existing results/
```

Steps 4 and 5 read only committed files (`results/` and `numbers.json`), so `figures` needs no downloads.

| Step | Script | Resources | Output |
|---|---|---|---|
| 0 | `fetch_data.sh` | network, a few MB beyond the cached release | `DATA/ctsh-coronary-locus/dl/` |
| 1 | `01_ot_extract.py` (in `compute.sbatch`) | SLURM, about 10 minutes, under 24 GB | `results/ot_ctsh_sets.tsv`, `ot_ctsh_members.tsv.gz`, `ot_chd_sets.tsv`, `ot_chd_members.tsv.gz`, `ot_coloc_chd.tsv`, `ot_coloc_ctsh.tsv`, `ot_partner_members.tsv.gz`, `ot_l2g_chd.tsv` |
| 2 | `02_lookups.py` | seconds | `results/instruments.tsv`, `ld_1000g_eur.tsv`; extracts for steps 4 and 5: `finngen_chd_15q25.tsv.gz` (FinnGen I9_CHD position and −log10 P in the window), `locus_annotation.json` (FinnGen I9_CHD case and control counts, Ensembl gene coordinates, number of 1000 Genomes Europeans) |
| 3 | `03_tests.py` | seconds | `results/wald.tsv`, `dose_response.tsv`, `ivw.tsv`, `series.tsv`, `series_vs_lead.tsv`, `platforms.tsv`, `coloc_genes.tsv`, `coloc_named.tsv`, `gwas_signal2.tsv`, `pip_coloc_lead.tsv`, `l2g_signal2.tsv` |
| 4 | `04_numbers.py` | seconds | `numbers.json` |
| 5 | `05_fig1.py` | seconds | `figures/fig1.{pdf,png}`, copy in `site/assets/figures/ctsh-coronary-locus/` |

## Methods in brief

- **Instruments.** The leads of the 18 Olink CTSH credible sets (SuSiE-inf) within 1 Mb of CTSH. The four main
  signals are the sets with log Bayes factors above 1,000 (12,593, 7,747, 2,469, and 1,360; the next is 249). Each has
  a larger per-allele effect than rs7165139 (-0.63 SD). The rs7165139 set is the shared (colocalizing) signal.
- **Wald ratios.** Outcome beta / Olink reported (marginal) beta; SE = outcome SE / |Olink beta|. Alleles are matched by
  position and ref/alt on the forward strand of each build (swapped alleles are flipped); Pan-UK Biobank positions are
  lifted to GRCh37 with the UCSC chain (all on the + strand). Because Pan-UK Biobank and the Olink pQTLs both come
  from UK Biobank Europeans, a Pan-UK Biobank row is used only if its European-control alt-allele frequency is within
  0.05 of the Olink frequency (step 2). This leaves out the main lead at 15:78,945,802 (Olink 0.087, Pan-UK Biobank
  0.166, probably a different call at a tandem repeat); step 3 also reports the pooled Pan-UK Biobank ratio with it.
- **Dose-response test (exploratory).** For each main signal, the observed outcome effect is compared with the effect predicted from
  the rs7165139 ratio: z = (observed - t0 x Olink beta) / sqrt(SE_obs^2 + (Olink beta x SE_t0)^2), treating the Olink
  effects as fixed; `z_diff_full` adds their estimation variance by the delta method (FinnGen 5.5 to 7.2 instead of
  5.6 to 7.3). Fold = t0 / ratio.
  Fixed-effect IVW of the main-signal ratios per cohort, its z against t0, and the share of the rs7165139 coronary
  effect that the pooled ratio would explain.
- **Allelic series.** Signs of the ratios (P < 0.05) of the other cis leads present in each cohort.
- **Other leads against rs7165139.** Each other cis lead's outcome effect is compared with the effect predicted from
  the rs7165139 ratio, with the same test as for the main signals (`series_vs_lead.tsv`). In FinnGen, 5 of the 12
  leads outside the four main signals raise coronary risk (P < 0.05) at ratios that do not differ from that of
  rs7165139 (ranks 5, 6, 7, 9, and 10; rank 9 is rs79123103, and ranks 6, 7, and 10 lie 380 to 470 kb from *CTSH*),
  and 6 differ from it; in Pan-UK Biobank only rank 7 does so.
- **Platforms.** Olink against SomaScan (INTERVAL, aptamer CTSH.8465.52.3, the aptamer Open Targets carries) per allele
  at each lead with a SomaScan row.
- **Colocalization.** All Open Targets rows of the FinnGen chromosome 15 coronary credible sets; partner QTL studies with
  H4 >= 0.8 per gene and trait type, with the sign of the beta ratio; posterior probability of rs7165139 in the partner
  sets; locus-to-gene scores of the second coronary set. GWAS partners are grouped into publications by their PubMed ID
  in the Open Targets study table.
- **LD.** Haplotype r2 among the 503 Europeans of 1000 Genomes phase 3. The main lead at 15:78,945,802 (C/G, in a
  tandem repeat) is not in 1000 Genomes or FinnGen.

## Controls and checks

- The rs7165139 set is linked to the second FinnGen coronary credible set (r2 0.98 with its lead rs147228279), and the
  two coronary sets are largely independent (r2 0.12); step 3 stops if the first link fails.
- The main-signal rule is checked in step 3 (all four have larger effects than rs7165139 and are the only sets with log
  Bayes factors above 1,000).
- Allele frequencies (`results/instruments.tsv`): Pan-UK Biobank agrees with the Olink (UK Biobank) frequency to within
  0.003 at every matched main lead, rs7165139, and rs79123103 (`pk_af_diff`), including the C/G variant rs12442870;
  the one row that does not (15:78,945,802, 0.166 against 0.087) is left out of the Pan-UK Biobank tests. FinnGen
  and 1000 Genomes frequencies are listed for comparison but not used as a filter (Finnish frequencies differ).
- The one CTSH signal partly linked to rs7165139 (rs79123103, r2 0.36) gives a FinnGen ratio close to it (0.123),
  as expected if it partly tags the same coronary signal.

## Limitations

Three FinnGen and three Pan-UK Biobank instruments (with the frequency-mismatched fourth, the pooled Pan-UK Biobank
ratio is -0.008, z 3.6); ratios assume linear scaling in Olink SD units; UK Biobank supplies
both the protein and the Pan-UK Biobank outcome data; SomaScan disagrees with Olink at most CTSH leads, so platform
discordance does not single out rs7165139; the FinnGen allelic series (8 of 15 positive at P < 0.05) leaves room for a
small plasma-CTSH effect; colocalization cannot say whether MORF4L1, ADAMTS7, or CTSH made in macrophages carries the
coronary signal.
