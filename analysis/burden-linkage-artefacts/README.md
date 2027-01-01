# burden-linkage-artefacts: three FinnGen loss-of-function burden signals may be linkage artefacts

**Hypothesis.** The FinnGen release 12 gene-level loss-of-function associations of *PLEKHH2* with fewer gallstones,
*C2* with less type 1 diabetes, and *VARS1* with more lichen sclerosus may be linkage artefacts of nearby *ABCG8* and
HLA class II alleles. Each burden test holds a single rare variant, and in each case a stronger linked variant accounts
for the single-variant signal (approximate summary-statistic conditioning, both directions), while the reverse does not
hold. For *PLEKHH2*, FinnGen's SuSiE fine-mapping puts the top variant of every credible set of the region within 250 kb
of *ABCG5*/*ABCG8* (9 of 10 inside the two genes, the tenth 5.9 kb from *ABCG5*) and gives the *PLEKHH2* variant a
posterior probability of 4.4e-11. The *C2* row is the 28-bp deletion that causes type I C2
deficiency, which sits on the HLA-B18, DR2 (DR15-DQ6) haplotype. A fourth row, *DHPS* with familial
hypercholesterolaemia, is a rare-haplotype signal that no typed variant explains; it is reported but left out of the
claim.

Page: `content/bets/burden-linkage-artefacts.json`. Figures: `figures/fig1.png`, `figures/fig2.png` (copied to
`site/assets/figures/burden-linkage-artefacts/`).

## Inputs (all public, fetched by `fetch_data.sh`)

| Input | Version / file | Used for |
|---|---|---|
| FinnGen release 12 gene burden results | `lof/data/finngen_R12_lof.txt.gz` (9,027,551 rows), `finngen_R12_lof_variants.txt` | the four burden rows, mask composition, other endpoints of the four genes |
| FinnGen release 12 manifest | `summary_stats/finngen_R12_manifest.tsv` | case and control counts |
| FinnGen release 12 summary statistics | `finngen_R12_<ENDPOINT>.gz`, remote tabix, +/- 1 Mb around each variant (K11_CHOLELITH, T1D, L12_LICHENSCLERATROPH, E4_FH; G6_MS for chr6:31.9-32.5 Mb) | single-variant z, allele frequencies |
| FinnGen release 12 SuSiE fine-mapping | `finngen_R12_<ENDPOINT>.SUSIE.snp.bgz`: K11_CHOLELITH chr2:36,639,093-45,776,386; E4_FH chr19:10,285,495-15,389,877; T1D and L12_LICHENSCLERATROPH chr6:28-34 Mb (no rows: the MHC is not fine-mapped) | posterior inclusion probabilities, credible sets |
| FinnGen LD server, SISu v4.2 panel | `api.finngen.fi/api/ld?panel=sisu42&window=2000000&r2_thresh=0.01` for the four variants and ABCG8 p.Trp361Ter | r2 and D' to every linked variant within 1 Mb |
| Genebass (UK Biobank exomes) | `main.genebass.org/api/phewas/<ENSG>?burdenSet=pLoF` | pLoF burden P and beta for the four genes |
| GENCODE v44 | `gencode.v44.annotation.gtf.gz` | gene spans for the locus maps |

All FinnGen files are in FinnGen's public Google Cloud bucket (`storage.googleapis.com/finngen-public-data-r12`) or its
public LD API and need no login. The 360 MB burden file may be linked from a local copy into
`data/burden-linkage-artefacts/dl/finngen/` to avoid a download; `fetch_data.sh` downloads it when absent. Literature
values are listed in `cited_numbers.tsv`; references in `refs.tsv`.

## Run order

From the repository root: `bash analysis/burden-linkage-artefacts/run_all.sh all` (or `figures` to redo only
`numbers.json` and the figures). Set `BB_PYTHON` to an interpreter with pandas, scipy and matplotlib; `tabix` is taken
from the same environment or from `PATH`. Every step runs on one core with under 2 GB of memory; step 1 streams the
burden file in about three minutes and step 2 takes about a minute. There are no SLURM steps.

| Step | Script | Output |
|---|---|---|
| 0 | `fetch_data.sh` | `data/burden-linkage-artefacts/dl/` (about 480 MB with the burden file) |
| 1 | `01_lof_rows.py` | `results/lof_rows.tsv`, `results/lof_targets.tsv`, `results/lof_masks.tsv`, `results/manifest_counts.tsv`, `results/numbers_01.json` |
| 2 | `02_locus.py` | `results/conditional.tsv`, `results/conditional_all_<gene>.tsv`, `results/regional_<gene>.tsv`, `results/susie_cholelith_cs.tsv`, `results/susie_cholelith_window.tsv`, `results/numbers_02.json` |
| 3 | `03_replication.py` | `results/genebass.tsv`, `results/c2_dr15_pattern.tsv`, `results/genes.tsv`, `results/numbers_03.json` |
| 4 | `04_numbers.py` | `numbers.json` |
| 5 | `05_fig1.py` | `figures/fig1.{pdf,png}` |
| 6 | `06_fig2.py` | `figures/fig2.{pdf,png}` |

## Methods in brief

- Burden rows: odds ratio = exp(BETA); P = 10^-LOG10P as reported by FinnGen (REGENIE). Carrier fraction =
  2p(1 - p) from the mask frequency.
- Two-variant conditioning from summary statistics: z(L | X) = (z_L - r z_X) / sqrt(1 - r2) and the reverse
  z(X | L), for every linked variant X with r2 >= 0.01 within 1 Mb and with FinnGen statistics. The LD server reports
  r2 without a sign; the sign of r is taken as the only one compatible with the two allele frequencies (called when the
  observed r2 exceeds 1.5 times the other sign's maximum and is within 3 times its own maximum; all partners were
  called). Reported partners: the linked variant that leaves the smallest |z(L | X)|, the most strongly associated
  linked variant, and named variants (rs3135388, the DR15 tag, for *C2*; rs112457525, the MHC lead of a lichen
  sclerosus meta-analysis, for *VARS1*). Expected z of L if X were the only cause = r z_X. Because the panel r2 can
  exceed the largest r2 that the FinnGen allele frequencies allow for the called sign (as for *VARS1*, where the panel
  gives 0.11 and the frequencies allow at most 0.050), each reported pair is also conditioned with r2 capped at that
  maximum (`*_capped` keys in numbers.json).
- The LD server lists only partners with r2 >= 0.01 inside the queried window and omits partners in perfect linkage
  (r2 = 1); for example, the *HOOK2* variant that shares the *DHPS* signal is absent from the *DHPS* partner list.
  A named pair absent from the output is recorded as missing (NaN), not as unlinked, and a perfect proxy would not
  appear in the conditioning scans.
- Fine-mapping test for *PLEKHH2* (the primary test): artefact if the *PLEKHH2* variant is in
  no 95% credible set, or has PIP < 0.2, while the top variant of the credible sets lies within 250 kb of
  *ABCG5*/*ABCG8*. Positive control: *ABCG8* p.Asp19His (rs11887534) must be in a credible set with PIP >= 0.1.
  The stricter version of the rule (also r2 >= 0.1 with a credible-set top) is evaluated in `04_numbers.py` from the
  LD partners of the *PLEKHH2* variant. rs55726838 is itself in no credible set (`susie_rs55726838_pip`), so the
  fine-mapping points to the *ABCG5*/*ABCG8* locus rather than to that variant.
- UK Biobank: Genebass pLoF burden from the Genebass API (pLoF phewas per gene), first-occurrence fields 131674 (K80),
  130706 (E10), 131822 (L90), 130814 (E78);
  signed z from P and the sign of beta; the SKAT-O P is also kept (`genebass_<gene>_p_skato`).

## Controls

- Fine-mapping positive control: *ABCG8* p.Asp19His recovered (PIP 0.78, credible set 1).
- Conditioning control: *ABCG8* p.Trp361Ter, a rare stop-gain in the gallstone gene itself (PIP 0.99), keeps z -4.01
  after conditioning on the linked variant that best explains it (from -8.36), and *DHPS* keeps z 6.00; the method
  does not remove every rare signal near a strong locus.

## What fails or stays open

- *C2*: conditioning on the single most strongly associated linked variant (a common class II variant, r2 0.012)
  leaves z -2.93; the haplotype is not captured by one common variant. The DR15 tag (-1.44) and a rare same-haplotype
  variant (-0.68) explain it.
- *PLEKHH2*: the strongest common *ABCG8* partner leaves z -2.14 (-2.77 with r2 capped at the allele-frequency
  maximum); the rare *ABCG8* variant rs55726838 explains it.
- *DHPS*: unresolved (shares its signal exactly with a *HOOK2* variant; *LDLR* lies 1.6 Mb away, outside the +/- 1 Mb
  window of the LD queries, so linkage with the *LDLR* deletion was not measured).
- All conditioning is approximate (summary statistics, external reference panel) and exploratory; the *PLEKHH2*
  fine-mapping test is the primary test. A stricter version of that rule, which also
  requires r2 >= 0.1 with a credible-set lead, scores it inconclusive: the *PLEKHH2* variant has r2 below 0.03 with
  every credible-set top, common or rare (`susie_PLEKHH2_max_r2_cs_top`).
