# TGFA genetics and fepixnebart (tgfa-fepixnebart-joints)

Fepixnebart (LY3016859) is an antibody that neutralizes TGFA and epiregulin (EREG) and has been tested for
osteoarthritis pain. This analysis checks the direction of effect at the *TGFA* osteoarthritis locus in public data:
Open Targets colocalizations between *TGFA* QTLs and osteoarthritis or hip joint-space GWAS, our own colocalization of
eQTL Catalogue *TGFA* QTLs with FinnGen R12 arthrosis, and the registered outcomes and results of the fepixnebart
trials. In Open Targets, 592 of 600 signed eQTL and osteoarthritis pairs outside testis (H4 at least 0.8) have the
*TGFA*-lowering allele raising risk (all 8 exceptions from one study), and the variant that lowers *TGFA* narrows the
hip minimal joint space (H4 0.995). In our colocalization, 7 of 151 *TGFA* QTL traits share the FinnGen hip arthrosis
signal at PP4 of at least 0.8 (six brain, one NK-cell), all with the *TGFA*-raising allele protective. Cartilage and
synovium eQTL sets are uninformative, and testis and iPSCs carry a distinct gene-level eQTL of the opposite sign, while
in Open Targets a testis transcript-usage QTL for one TGFA isoform (ENST00000418333) colocalizes with osteoarthritis
in the opposite direction. The completed phase 2 osteoarthritis trial dosed for 8 weeks with symptom outcomes only
(adverse events followed to week 26); it is one appendix of the chronic pain master protocol NCT05986292. The bet is that long-term TGFA neutralization may harm joint
structure. The web page text is `content/bets/tgfa-fepixnebart-joints.json`.

## Inputs

All inputs are public. `fetch_data.sh` downloads them (calling `fetch_ot_coloc.py`, `fetch_eqtlcat.py`, and
`fetch_finngen.py`). Run from the repository root (`CHECK_ONLY=1` only checks that each source answers). `OWN` means
`DATA/tgfa-fepixnebart-joints/` (`shared/paths.py`; `DATA` defaults to `data/`).

| Input | Version used | Location |
|---|---|---|
| Open Targets Platform GraphQL API: credible sets containing five locus variants, their colocalizations with *TGFA* QTLs, and credible-set variants | data version 26.09, retrieved December 26, 2026 (`fetch_ot_coloc.py` now writes the version to `ot_tgfa_coloc.meta.json`, and `01_ot_signs.py` stops if it is not 26.09; for the cached copy the version was added on December 28, 2026, when the API still answered 26.09) | `OWN/ot/` |
| eQTL Catalogue dataset metadata and *TGFA*-region summary statistics (chr2:70,240,000-70,740,000) for the 126 datasets in `eqtlcat_datasets.txt` (rule below) | release 8 | `OWN/eqtlcat/` |
| FinnGen summary statistics, same region: M13_ARTHTROSIS_COX, M13_ARTHROSIS_KNEE, M13_ARTHROSIS | R12 | `OWN/finngen/` |
| ClinicalTrials.gov records NCT04456686 and NCT05986292 | API v2, retrieved December 26, 2026 | `OWN/ctgov/` |
| Ensembl REST lookup of *TGFA* (gene track of Figure 2) | GRCh38 | `OWN/ensembl/` |

`eqtlcat_datasets.txt` lists the datasets read by `fetch_eqtlcat.py`. The rule is: every bulk dataset of release 8
(`study_type` bulk) quantified as gene expression, microarray, or aptamer that has at least one *TGFA* row in the
window; `list_eqtlcat_datasets.py` implements it by remote tabix. The metadata hold 171 such datasets; the 45 not
listed are QTD000036, QTD000056, QTD000061, QTD000085, QTD000095, QTD000110, QTD000216, QTD000221, QTD000281, QTD000464, QTD000474, QTD000499, QTD000539, QTD000764, QTD001000, QTD001003, QTD001006, QTD001030, QTD001036, QTD001042, QTD001055, QTD001061, QTD001067, QTD001073, QTD001079, QTD001085, QTD001091, QTD001097, QTD001103, QTD001109, QTD001115, QTD001121, QTD001127, QTD001133, QTD001139, QTD001145, QTD001151, QTD001157, QTD001163, QTD001169, QTD001175, QTD001181, QTD001187, QTD001193, QTD001271. On December 28, 2026, 13 of them (QTD000036, QTD000056, QTD000061, QTD000085, QTD000095, QTD000110, QTD000216, QTD000221, QTD000281, QTD000464, QTD000474, QTD000499, QTD000539) returned rows for other genes in the window but none for
*TGFA*, and QTD000764 (MAGE) is not on the FTP host (HTTP 404); the host then stopped answering, so the other 31
were not re-checked at that time.

The Open Targets API serves the current release, so a fresh query may return a somewhat different set of pairs than the
cached copy; the eQTL Catalogue and FinnGen files are fixed releases. The EBI FTP host that serves the eQTL Catalogue
files is sometimes unreachable; the fetch retries each dataset six times and then stops.

## Run order

`bash analysis/tgfa-fepixnebart-joints/run_all.sh all` runs everything (downloads are cached). `bash
analysis/tgfa-fepixnebart-joints/run_all.sh figures` rebuilds `numbers.json` and the figures from `results/`.
`python3 tools/check_repro.py tgfa-fepixnebart-joints` deletes the outputs, re-runs the pipeline, and checks that
`numbers.json` and both figures come out identical. Set `BB_PYTHON` to choose the interpreter.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` and the three fetch scripts | downloads the inputs above | network, under 50 MB |
| `01_ot_signs.py` | signs of the Open Targets colocalizations (H4 at least 0.8) by trait class, biosample, and study | seconds |
| `02_coloc.py` | ABF colocalization of every *TGFA* QTL trait with FinnGen hip, knee, and any arthrosis; rs3771501 effects; the Figure 2A locus tracks (`results/fig2_locus.tsv`) and *TGFA* gene span (`results/tgfa_gene.json`) | about 30 seconds |
| `03_trial.py` | trial design, registered outcomes, primary result, and arthralgia counts | seconds |
| `04_numbers.py` | collects displayed values into `numbers.json` | seconds |
| `05_fig1.py`, `06_fig2.py` | Figures 1 and 2 (copied to `site/assets/figures/tgfa-fepixnebart-joints/`) | seconds |

## Method in brief

- Osteoarthritis class: GWAS traits matching osteoarthritis, arthrosis (including the FinnGen spelling "artrosis"), or
  joint replacement (`OA_RE` in `common.py`).
  Two composite traits match as well (GCST90129429 arthrosis and/or arthritis; GCST90833065 developmental dysplasia of
  the hip or hip osteoarthritis; 24 pairs, 22 concordant and 2 unsigned); `01_ot_signs.py` also reports the counts
  without them (570 of 578 signed pairs concordant).
- Signs: for osteoarthritis, sign(GWAS beta x QTL beta) = -1 means the allele that raises *TGFA* lowers risk (lower
  *TGFA*, more disease); for hip minimal joint-space width, +1 means lower *TGFA* goes with a narrower joint. Each
  pair is signed at the shared credible-set variant with the largest product of posterior probabilities.
- Colocalization: Wakefield approximate Bayes factors, coloc default priors (p1 = p2 = 1e-4, p12 = 1e-5), prior SD
  0.15 for expression and 0.2 for log odds ratios; variants matched on chr:pos:ref:alt with allele swaps handled.
- Risk allele: the reference allele at rs3771501 (A), rs2862851 (T), and rs7571789 (T) raises osteoarthritis risk;
  `beta_risk` in `results/leads.tsv` is the effect of that allele on *TGFA*.
- Trials: every registered outcome is searched for imaging, cartilage, joint-space, and structural terms; the trial
  length (week 8) is read from the primary outcome's time frame and the adverse-event follow-up (week 26) from the
  adverse-event time frame.
- Open Targets QTL types: Open Targets labels gene-level (`_ge_`), exon-level (`_exon_`), and transcript-usage (`_tx_`)
  QTLs all as eQTLs. Outside testis the colocalizing eQTLs are gene- or exon-level (`01_ot_signs.py` reports both;
  355 of 360 and 237 of 240 signed pairs agree); every testis pair is the transcript-usage QTL of ENST00000418333.

## Controls and limitations

- Controls: the hip and knee FinnGen signals colocalize with each other (PP4 0.973); our pair signs agree with the
  Open Targets sign in all 660 signed eQTL pairs.
- Limitations: all colocalizing eQTLs are brain or NK-cell data, used as proxies for joint tissue; the cartilage and
  synovium eQTL sets (69 to 72 donors) show no association; testis and iPSC gene-level eQTLs of the opposite sign are
  distinct signals, but a testis transcript-usage QTL colocalizes with osteoarthritis in the opposite direction; 31
  bulk release-8 datasets that meet the selection rule (`EQTLCAT_NOT_READ` in `common.py`) could not be read; the Open Targets pairs are repeated tests of one locus; lifelong genetic effects may differ from adult
  blockade, which also removes EREG.
