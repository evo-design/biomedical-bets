# PGP loss and genetic OXPHOS defects (pgp-oxphos-defects)

PGP (phosphoglycolate phosphatase) is a metabolite-repair enzyme that removes toxic side products of glycolysis
(Collard et al. 2016). Its loss was already known to worsen growth under respiratory-chain inhibitors (To et al. 2019)
and to cause energy stress in PGP-knockout cells treated with complex I, III or V inhibitors (Brenner et al. 2026).
This analysis asks whether genetic defects of oxidative phosphorylation (OXPHOS) do the same. In the HAP1 genetic
interaction map of Billmann et al. 2026 (222 HAP1 query-gene knockout lines, each screened genome-wide with CRISPR;
scores deposited in BioGRID ORCS), *PGP* knockout is a negative interactor (qGI < −0.3, FDR < 0.1) in 8 of the 10 query
lines lacking an OXPHOS-related gene (complex I, ATP synthase, CoQ synthesis, mitochondrial DNA and RNA) and in 17 of 190
lines lacking a non-mitochondrial gene (one-sided Fisher P = 7.5 × 10⁻⁷). No other gene of 17,687 reaches 8 of 10. A
HEK293 chloramphenicol screen (GEO GSE261899) points the same way for mitochondrial translation block, while several
other mitochondrial lesions leave PGP loss neutral or protective. Figure 3 follows the calibrator *PFKP* in the same
map: it ranks 6th of 17,687 genes with both complex I query knockouts (*NDUFA2*, *FOXRED1*), below its own minimum over
the 190 non-mitochondrial queries, while the other phosphofructokinase-1 isoforms, *PFKL* and *PFKM*, are called with
none of the ten OXPHOS-related queries. This is the genetic form of the isoform selectivity To et al. 2019 found under
OXPHOS inhibitors in K562 cells; in DepMap lines with low complex I protein, *PFKP* is slightly more essential and
*PFKL* and *PFKM* are not. The web page text is `content/bets/pgp-oxphos-defects.json`.

## Inputs

All inputs are public and open access. `fetch_data.sh` downloads them; run it from the repository root
(`CHECK_ONLY=1` only checks that each URL answers). Locations follow `shared/paths.py`: `DATA` defaults to `data/`,
`PUBLIC` to `data/public/`, and `DL` below means `DATA/pgp-oxphos-defects/dl/`.

| Input | Version used | Location |
|---|---|---|
| BioGRID ORCS screens: 222 HAP1 query screens of Billmann et al. 2026 (IDs 2695, 2698 to 2918); K562 screens of To et al. 2019 (1364, 1367 to 1372; for Figure 3 the five respiratory-chain and ATP synthase inhibitors 1364, 1367, 1370, 1371, 1372); NALM-6 mubritinib (2002, Baccelli et al. 2019), ONC201 and ONC212 (1365, 1366, Jacques et al. 2020); RKO IMT1 (2573, Mennuni et al. 2022) | release 2.0.19 | `PUBLIC/data/biogrid_orcs/screens/` |
| HEK293 chloramphenicol and actinonin screens (Monteuuis et al. 2025), MAGeCK MLE gene summary | GEO GSE261899 supplementary file | `DL/geo/` |
| MitoCarta3.0 human inventory (HTML table with Entrez IDs) and MitoPathways (GMX) | MitoCarta3.0 (Rath et al. 2021) | `DL/mitocarta/` |
| DepMap Chronos CRISPR gene effects, model annotation, and RNA expression (log2 TPM + 1; Figure 3) | DepMap Public 24Q4 (figshare 27993248) | `PUBLIC/data/depmap_24q4/` |
| ProCan-DepMapSanger proteomics (Gonçalves et al. 2022) | averaged matrix, 8,498 proteins (figshare 19345397) | `DL/procan/` |
| HGNC complete set (UniProt accession to symbol) | copy of 22 December 2026 | `PUBLIC/data/hgnc/` |

## Run order

`bash analysis/pgp-oxphos-defects/run_all.sh all` runs everything (downloads are cached). The compute steps 01 to 03,
07 and 08 are light (one core, under 1 GB each, about 20 minutes together on the login node, under a minute for 07
and 08 on a compute node) and run in place; set `BB_SLURM=1` to submit them as one SLURM job (`01_compute.sbatch`,
`sbatch --wait`) instead. Then `04_numbers.py` and `09_pfk_numbers.py` write `numbers.json`, and `05_fig1.py`,
`06_fig2.py` and `10_fig3.py` the figures. Steps 07 to 10 make Figure 3. `bash analysis/pgp-oxphos-defects/run_all.sh
figures` rebuilds only `numbers.json` and the figures from `results/`. `python3 tools/check_repro.py pgp-oxphos-defects`
deletes the outputs, re-runs the pipeline, and checks that `numbers.json` and all three figures come out identical.

Set `BB_PYTHON` to choose the Python interpreter (default `python3`). The analysis used pandas 3.0, scipy 1.16 and
matplotlib 3.10.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads the inputs above | network, about 2 GB |
| `01_hap1.py` | reads the 222 HAP1 query screens; negative calls of *PGP*, *GOT1*, *PFKP*, *PC* and *CLPP* in the 10 OXPHOS-related, 22 other mitochondrial and 190 non-mitochondrial queries; fitness (log2 fold change minus screen median); a MitoCarta pathway-defined query set; the self-query sensitivity; genome-wide counts and Fisher P for every gene scored in all 200 OXPHOS-related and non-mitochondrial queries; frequency- and knockout-cost-matched comparisons; a complex I masking check per query; negative calls per query | about 4 minutes, 0.6 GB |
| `02_screens.py` | HEK293 drug-specific scores (treatment minus vehicle beta) with the mitochondrial ribosome control and absolute betas; *PGP* scores and percentiles in the K562, NALM-6 and RKO screens | under a minute |
| `03_depmap.py` | complex I protein score per line (ProCan), lowest 15% after lineage centring; one-sided Mann–Whitney tests on lineage-centred ranks of gene effects for *PGP*, *GOT1*, *PFKP*, *PC* and the complex I gene set; base rate over all genes | about 4 minutes, 0.9 GB |
| `07_pfk_hap1.py` | the three phosphofructokinase-1 isoforms (*PFKP*, *PFKL*, *PFKM*; *GOT1* and *PGP* for context) in the HAP1 map: qGI, FDR and rank in each OXPHOS-related query, distribution over the 190 non-mitochondrial queries, negative calls, knockout cost; genes whose complex I interactions are called and below their own non-mitochondrial minimum; dZ of the isoforms in five K562 inhibitor screens | about 7 minutes on the login node, 0.6 GB |
| `08_pfk_depmap.py` | the DepMap test of step 03 for the three isoforms; positive control; base rate; 10% and 25% cut-offs; two other residualisations; isoform mRNA in HAP1 and K562; *PFKP* mRNA and mRNA share in complex I-low lines | about 3 minutes, 0.9 GB |
| `04_numbers.py` | collects and rounds the values shown on the page into `numbers.json` | seconds |
| `09_pfk_numbers.py` | adds the Figure 3 values to `numbers.json` (key `pfk`); run after `04_numbers.py` | seconds |
| `05_fig1.py`, `06_fig2.py`, `10_fig3.py` | Figures 1, 2 and 3 | seconds |

## Gene identifiers

Library genes are keyed by the Entrez IDs of the ENTREZ_GENE rows in the ORCS screen files (`common.orcs_screen`),
which gives 17,687 genes per query screen. The files list *TAFAZZIN* (Entrez 6901) under the placeholder identifier
101565U (type UNKNOWN); that row is left out in every step, so *TAFAZZIN* is not among the 17,687 library genes. Query
genes take the Entrez ID in the screen's condition name ("Mutation: TAFAZZIN (ETG6901) KO"), so the *TAFAZZIN* query
is classed with the 32 MitoCarta3.0 queries. A duplicated Entrez ID in a screen keeps its first row (logged). Ranks
in Figure 3 are among all library genes scored in a query, lowest qGI first; restoring the *TAFAZZIN* row would make
the denominator 17,688 and leave *PFKP*'s rank (6th) unchanged.

## Outputs

- `numbers.json`: every number quoted in the web text.
- `results/`: `hap1.json`, `hap1_queries.tsv` (per query: scores of the five genes), `hap1_gene_stats.tsv` (per gene:
  OXPHOS-related and non-mitochondrial call counts, Fisher P, knockout cost), `screens.json`, `hek293_betas.tsv`,
  `hek293_hist.tsv`, `depmap.json`, `depmap_pgp.tsv`; for Figure 3, `pfk_hap1.json`, `pfk_hap1_by_query.tsv` (qGI
  and FDR of the three isoforms, *GOT1* and *PGP* in all 222 queries), `pfk_hap1_ci_qgi.tsv` (qGI of every library
  gene with the two complex I knockouts), `pfk_depmap.json`, `pfk_depmap_isoforms.tsv`.
- Figures: `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}` and `figures/fig3.{pdf,png}`, copied to
  `site/assets/figures/pgp-oxphos-defects/`.

## Controls

- Calibrators in the HAP1 test: two published aggravators of respiratory-chain inhibition, *GOT1* (7 of 10 against 8 of
  190) and *PFKP* (6 of 10 against 26 of 190), show the same pattern.
- Frequent-interactor control: among all 17,687 genes scored in all 200 queries, *PGP* is the only gene with 8 or more
  OXPHOS-related calls (rank 3 by Fisher P, after *GOT1* and *HADHA*). Among 432 genes with a non-mitochondrial call rate
  within a factor of 1.5 of *PGP*'s, the median is 1 of 10; among 569 genes with a knockout cost within 0.25 of *PGP*'s,
  the median is 0.
- Query-set definition: a MitoCarta pathway rule (OXPHOS, CoQ metabolism, mitochondrial central dogma) gives 8 of 10
  again; leaving out *PGP*'s own query screen gives 17 of 189.
- Lesion check: complex I subunits and assembly factors are masked (higher qGI) in 8 of the 10 OXPHOS-related query
  screens (one-sided P < 0.01); *PGP* interacts with 7 of these 8. *TMEM126A*, a complex I assembly factor that is not
  among the 10, shows no masking and no *PGP* interaction.
- HEK293: mitochondrial ribosome genes score higher under chloramphenicol (P = 1.5 × 10⁻²¹), as expected for an
  OXPHOS lesion; *PFKP* moves with *PGP*.
- DepMap: complex I genes are less essential in complex I-low lines (P = 0.0062).
- Figure 3, known positive: the K562 drug screens of To et al. 2019 give *PFKP* dZ between −4.77 and −3.73 under five
  respiratory-chain and ATP synthase inhibitors, *PFKL* between 0.01 and 0.75 and *PFKM* between −1.30 and −0.20.
- Figure 3, promiscuity: *PFKP* is called in 26 of 190 non-mitochondrial queries, but both complex I values lie below
  its minimum over them (−0.93, with the *PIGA* knockout). Only 7 of 17,687 genes are called with both complex I
  queries with both values below their own non-mitochondrial minimum.
- Figure 3, floor effect: *PFKP* knockout carries no cost in HAP1 (+0.13 relative to the median gene); *PFKM*
  knockout costs more (−0.39) and still does not interact.
- Figure 3, isoform supply: in HAP1 RNA (DepMap), *PFKM* is the most abundant of the three isoforms and *PFKP* makes
  up 31%.

## What did not hold up or is weak

- The HAP1 pattern was noticed after the fact, in one map from one laboratory; the grouping of the ten OXPHOS-related
  queries is not the source authors'.
- *PGP* is not called with *MPV17* or *NSUN3*, and not with 20 of the 22 other mitochondrial queries.
- HEK293: the calibrator *GOT1* (19th percentile) did not move; *PC*, a third candidate calibrator computed in the code, did not either (72nd) and is not shown.
- Lesions of mitochondrial DNA or transcription (ethidium bromide, IMT1) leave *PGP* loss neutral, as do ClpP activators
  (ONC201, ONC212; *PGP* guides slightly enriched, not a hit in either screen), and ironomycin made it protective in a
  published screen.
- DepMap complex I-low lines: *PGP* P = 0.029, but the calibrator *GOT1* failed (P = 0.45), 4.6% of genes reach P < 0.05,
  and *PGP* ranks 474th of 17,916. "Natural" complex I deficiency is therefore not claimed.
- PGP-inactive mouse cells grow normally in hypoxia (Segerer et al. 2016); the mechanism is untested here.
- Figure 3 was planned after the *PFKP* results of Figure 1C had been seen. It rests on one map with two complex I
  queries, and *NDUFA2* is one of the map's hyper-connected queries. *PFKP* also interacts with all three ATP synthase
  knockouts and with *FASTKD3*, so the effect is not specific to complex I; phosphofructokinase-1 inhibition was
  already linked to ATP synthase loss in HeLa cells (Kobayashi et al. 2023).
- DepMap, Figure 3D: the *PFKP* effect is small (median gene effect 0.016 in complex I-low lines against 0.060 in the
  others; *PFKP* is close to non-essential in both). *PFKP* mRNA is slightly higher in complex I-low lines (median
  6.98 against 6.56 log2 TPM + 1, P = 0.041); the difference in dependence holds within both halves of *PFKP*'s share
  of the isoform transcripts (P = 0.038 and 0.030).
- Contrary models for Figure 3: complex I-mutant Hürthle carcinoma cells did not deplete phosphofructokinase genes in a
  CRISPR screen (Frank et al. 2023), and a HeLa RNA interference screen with a phosphofructokinase-1 inhibitor found
  ATP synthase but no other respiratory-chain complex (Kobayashi et al. 2023).
