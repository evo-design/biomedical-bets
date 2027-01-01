# nox4-pulse-mertk: two *NOX4* signals may each raise pulse pressure and plasma MERTK

**Hypothesis.** Two separate, weakly correlated variant signals in *NOX4* (lead rs494144, r² 0.99 with rs564699; and rs2289125;
r² 0.078 between them) each raise pulse pressure together with plasma MERTK, and the first also shifts plasma SEMA3F,
SEMA4C and CLEC4G. In Open Targets Platform 26.12, the allele that raises pulse pressure raises MERTK at both signals
(pulse pressure P 5.4e-29 and 1.4e-65; MERTK P 2.0e-31 and 1.2e-26; COLOC H4 0.998 and 0.999). At rs2289125 the allele
that raises both lowers the arterial *NOX4* transcript ENST00000393282 (aorta -0.38, P 7.2e-16), in line with a published
endothelial-cell eQTL, so NOX4 inhibitors might raise these markers.

Page: `content/bets/nox4-pulse-mertk.json`. Figure: `figures/fig1.png` (copied to `site/assets/figures/nox4-pulse-mertk/`).

## Inputs (all public; `fetch_data.sh` downloads them into `data/nox4-pulse-mertk/dl/`)

| Input | Version / file | Used for |
|---|---|---|
| Open Targets Platform | release 26.12 parquet outputs: `target`, `study`, `credible_set`, `credible_set_variant`, `colocalisation` (http://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output/) | credible sets within 500 kb of *NOX4* (pulse-pressure GWAS of Keaton et al. 2024, `GCST90310296`; UK Biobank Pharma Proteomics Project plasma proteins; GTEx release 10 QTLs), lead-variant effects and P values, precomputed COLOC H4 and CLPP |
| Ensembl REST | `/ld/human/pairwise/<rs1>/<rs2>?population_name=1000GENOMES:phase_3:EUR` for rs564699/rs2289125, rs494144/rs2289125, rs494144/rs564699 | r² and D′ between the leads |

A dataset directory may be a symbolic link to an existing complete mirror of release 26.12; `fetch_data.sh` only checks
such links and never writes into them. `ot_files.tsv` lists the Open Targets parquet files used (name and size per
dataset); when all of them are present with those sizes, `fetch_data.sh` skips the server listing, so a re-run from
cached inputs needs no network. Literature values and parameters are in `cited_numbers.tsv`; references in
`refs.tsv` (`python3 shared/bibcheck.py analysis/nox4-pulse-mertk/refs.tsv`; trial records are listed as comments).

## Run order

From the repository root: `bash analysis/nox4-pulse-mertk/run_all.sh all` (or `figures` to redo `numbers.json` and the
figure). Set `BB_PYTHON` to an interpreter with pandas, pyarrow, numpy and matplotlib.

| Step | Script | Resources | Output |
|---|---|---|---|
| 0 | `fetch_data.sh` | network; about 16 GB on first download, cached afterwards | `data/nox4-pulse-mertk/dl/` |
| 1 | `01_ot_nox4.py` (SLURM job `compute.sbatch`, 4 CPUs, 48 GB) | under 1 min, peak memory about 15 GB | `results/sets_with_leads.tsv`, `ukbppp_proteins.tsv`, `window_sets.tsv`, `pp_clpp.tsv`, `pp_coloc_ot.tsv`, `nox4_qtl_sets.tsv`, `locus_pips.tsv`, `locus_genes.tsv`, `ot_nox4.json` |
| 2 | `02_ld.py` (same job) | seconds | `results/ld.tsv` |
| 3 | `03_numbers.py` | seconds | `numbers.json` |
| 4 | `04_fig1.py` | seconds | `figures/fig1.{pdf,png}`, site copy |

## Methods in brief

- Window: *NOX4* (ENSG00000086991, chr11:89,321,829-89,498,187, minus strand, GRCh38) ± 500 kb.
- Signals: the two pulse-pressure credible sets of `GCST90310296` that contain rs494144 (signal 1) and rs2289125 (signal 2),
  and the two plasma MERTK credible sets (`UKB_PPP_EUR_MERTK_Q12866_OID20657_v1`) led by the same variants.
- Effects are reported for the alternative allele (rs494144 C, rs2289125 C); they are aligned to the allele that raises pulse
  pressure (rs494144 T, rs2289125 C) and shown as z = effect / standard error, because the platform's effect units differ
  between studies.
- Proteins: every UK Biobank plasma-protein credible set that contains a lead variant. The platform also holds three
  circulating-protein credible sets from Koprulu et al. 2026 (Cell; a meta-analysis that includes UK Biobank) that
  contain a lead: MERTK (`GCST90859786`, rs494144, n 76,892, P 3e-57), SEMA4C (`GCST90860568`), and GDNF
  (`GCST90859835`, rs2289125). They are GWAS Catalog top hits fine-mapped with PICS, and the catalog records give no
  effect allele ("?" for every association), so the platform's sign for them cannot be interpreted; for MERTK it runs
  opposite to UK Biobank's at the first signal (betaRatioSignAverage -1). They are recorded in `numbers.json`
  (`koprulu_*`, `gcst_protein_studies`) and are not used for direction. The catalog record also lists rs2289125 for
  MERTK (P 5e-54), with no credible set in the platform.
- Other signals in the window: `results/window_sets.tsv` lists every pulse-pressure set of `GCST90310296` and every UK
  Biobank set of MERTK, SEMA3F, SEMA4C, CLEC4G, and VSNL1 that overlaps the window, with the variants and CLPP it shares
  with the four signal sets and whether it shares any variant with a pulse-pressure or MERTK set. MERTK has three
  further sets led elsewhere in the window that share no variant with a pulse-pressure set, and SEMA3F and SEMA4C share
  one of them; CLEC4G has a second set whose lead also belongs to the second MERTK set; the third pulse-pressure set
  shares no variant with a MERTK set (`mertk_other_*`, `pp_other_*`, `sema_*`, `clec4g_set2_*` in `numbers.json`).
- Colocalisation: the platform's `COLOC_PIP_ECAVIAR` rows between the pulse-pressure sets and all other credible sets:
  H3 and H4 of a COLOC test computed from the credible-set posterior inclusion probabilities (default COLOC priors;
  H3 + H4 = 1, so H4 weighs one shared variant against two distinct ones) and the eCAVIAR CLPP;
  the H4 and CLPP values shown for the plasma proteins (MERTK CLPP 0.33 and 0.52) are the platform's. CLPP (sum of
  products of posterior inclusion probabilities) is also computed here between each pulse-pressure set and every other
  set in the window (`results/pp_clpp.tsv`, which lists only pairs that share at least one variant); these values are
  used for the *NOX4* QTL sets (for example the aorta transcript QTL) and for the count of *NOX4* QTL sets that share
  any variant with the first signal (none). They agree with the platform's CLPP where both exist.
- *NOX4* QTLs: GTEx release 10 expression, exon and transcript-usage credible sets for *NOX4* in the window; effect of
  rs2289125 C where it is a member.

## Caveats

- The first signal has no *NOX4* expression partner; its assignment to *NOX4* is positional.
- The rs2289125 C allele lowers one *NOX4* transcript and raises relative use of an alternative 5′ transcript start (the
  txrevise "upstream" event group shared with ENST00000531342), so net protein
  direction is inferred from a published endothelial-cell eQTL (Warren et al. 2017), not measured here.
- Both signals also colocalise with height; the protein directions are trans effects measured on one platform in one
  cohort (the larger Koprulu et al. meta-analysis gives no effect allele).
- Only the Keaton et al. fine-mapping has a pulse-pressure credible set at the first signal; the second signal recurs in many
  other pulse-pressure studies in the platform.
- Liver and kidney expression analyses of the original idea are not part of this page.
