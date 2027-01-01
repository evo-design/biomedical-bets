# cntn2-coloc-sign

**Hypothesis.** The protective direction that Open Targets gives for contactin-2 (CNTN2) and FinnGen hard
cardiovascular disease (colocalization sign -1 at two cis CNTN2 pQTL signals, H4 0.871 and 0.849) may come from
conditional fine-mapping effects rather than from the protein's marginal genetic association. At both lead variants
the conditional pQTL effect is positive while the reported (marginal) effect is negative, and marginal FinnGen Wald
ratios are +0.21 and +0.26 log odds per SD higher CNTN2. Across all 51,749 FinnGen R12 x UKB-PPP colocalizations with
H4 >= 0.8 (each Olink assay counted once), the stored sign equals the documented conditional recomputation in every
row and reverses with marginal effects in 85 (29 Olink assays); every reversed lead carries the variant-level
opposite-sign flag, which the
colocalization table does not show. Web copy: `content/bets/cntn2-coloc-sign.json`.

Every number on the page is regenerated from public data by the scripts below and stored in `numbers.json`; analysis
parameters, identifiers, and literature values are listed in `cited_numbers.tsv`. References are checked with
`python3 shared/bibcheck.py analysis/cntn2-coloc-sign/refs.tsv`.

## Inputs (all public; `fetch_data.sh` downloads them)

| Input | Version / access | Used for |
|---|---|---|
| Open Targets Platform (Buniello et al. 2025) | release 26.12 bulk parquet: `study`, `credible_set`, `credible_set_variant`, `colocalisation`, `target` (about 16 GB; EBI FTP over HTTP) | CNTN2 credible sets (reported and conditional betas, quality flags), all FinnGen R12 x UKB-PPP colocalization rows with H4 >= 0.8 and the credible-set variants behind them |
| FinnGen release 12 (Kurki et al. 2023) | `I9_CVD_HARD`, chr1:204.40-205.70 Mb by remote tabix; release manifest (reference copy; the endpoint's case and control counts are read from the colocalization rows, which match it) | Wald ratios at the cis CNTN2 leads |
| Pan-UK Biobank (Karczewski et al. 2025) | phecode 411 (ischemic heart disease), GRCh37 1:204.35-205.70 Mb by remote tabix; EUR columns | Wald ratios, including the strongest CNTN2 lead (missing from FinnGen) |
| Ensembl REST (GRCh38) | CNTN2 gene lookup | reference copy of the gene coordinates only; no script reads it (the FinnGen and Pan-UKB region windows are set in `fetch_data.sh`) |
| UCSC liftOver chain | `hg38ToHg19.over.chain.gz` | GRCh38 to GRCh37 positions |

The Open Targets datasets may be symbolic links to an existing complete copy of the same release; `fetch_data.sh`
only checks them.

## Run order (from the repository root)

```
bash analysis/cntn2-coloc-sign/run_all.sh all       # everything (cached downloads; step 1 on SLURM)
bash analysis/cntn2-coloc-sign/run_all.sh figures   # numbers.json and the figure from existing results/
```

| Step | Script | Resources | Output |
|---|---|---|---|
| 0 | `fetch_data.sh` | network, a few MB beyond the cached release | `DATA/cntn2-coloc-sign/dl/` |
| 1 | `01_ot_extract.py` (in `compute.sbatch`) | SLURM, a few minutes, about 32 GB peak | `results/cntn2_sets.tsv`, `cntn2_members.tsv.gz`, `cntn2_coloc_finngen.tsv`, `cvd_chr1_sets.tsv`, `cvd_chr1_members.tsv.gz`, `cntn2_cvd_shared.tsv`, `sign_pairs.tsv.gz`, `sign_leads.tsv.gz`, `sign_flags.tsv.gz` |
| 2 | `02_lookups.py` | seconds | `results/instruments.tsv` |
| 3 | `03_tests.py` | seconds | `results/coloc_cntn2_h4.tsv`, `cvd_pairs.tsv`, `wald.tsv`, `wald_summary.tsv`, `sign_summary.tsv`, `sign_reversed.tsv`, `sign_proteins.tsv` |
| 4 | `04_numbers.py` | seconds | `numbers.json` |
| 5 | `05_fig1.py` | seconds | `figures/fig1.{pdf,png}`, copy in `site/assets/figures/cntn2-coloc-sign/` |

## Methods in brief

- **Colocalization sign.** For each colocalization row (FinnGen credible set on the left, UKB-PPP credible set on the
  right), the mean over shared credible-set variants of sign(left beta / right beta), with beta = conditionalBeta when
  present and reportedBeta otherwise (the definition in the Open Targets documentation), and again with reportedBeta
  only. A pair is reversed when the two means have opposite signs.
- **One count per assay.** Open Targets lists an Olink assay that measures several gene products (one assay ID, OID,
  for example OID21327, the IL-12 heterodimer, under both IL12A and IL12B) once per gene, with identical credible sets
  and colocalizations. Rows that share the OID, the FinnGen credible set, and the protein lead are collapsed (480 of
  52,229 rows, from 10 such assays), as are leads and variant rows that share the OID and the variant. Fig. 1D names
  each assay by its genes.
- **Instruments.** The leads of the 10 UKB-PPP CNTN2 credible sets on chromosome 1 (cis), ranked by log Bayes factor.
- **Wald ratios.** Outcome beta / reported pQTL beta; SE = outcome SE / |pQTL beta|; alleles matched by position and
  ref/alt (swapped alleles flipped); Pan-UK Biobank positions lifted to GRCh37 (all on the + strand). Fixed-effect IVW
  and Cochran's Q over the FinnGen leads are approximate because the leads are not fully independent.
- **Flags.** The quality flag "Reported and conditional effects have opposite signs" on every member of the protein
  credible sets in reversed pairs and of the CNTN2 sets, compared with the signs of the two betas.

## Controls and checks

- The recomputed conditional sign equals the stored `betaRatioSignAverage` in all 51,749 rows (absolute difference
  below 1e-5), so the rule is the documented one.
- The flag is present exactly when the reported and conditional betas have opposite signs (530 of 530 rows).
- rs1668868 (G/T) is not strand-ambiguous and gives the same result as rs1042831 (G/C, allele frequency 0.464 in the
  protein study and 0.427 in FinnGen).

## Limitations

One release and one study pairing (FinnGen R12 x UKB-PPP); the marginal effect at a minor signal includes linkage
with the main signal, so neither sign is automatically right for the signal itself; the cis CNTN2 signals disagree in
FinnGen (Q 92.0 on 8 degrees of freedom) and none is associated with ischemic heart disease in Pan-UK Biobank, so the
data give no direction for CNTN2.
