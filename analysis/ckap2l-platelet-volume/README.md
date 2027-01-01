# CKAP2L dose and platelet size (ckap2l-platelet-volume)

The bet: carriers of one protein-truncating *CKAP2L* variant have a lower mean platelet volume (MPV) and a higher
platelet distribution width (PDW), and the gene's known MPV-lowering missense allele p.Arg729Cys (rs76036957) acts
by partial loss of function. In UK Biobank exomes (Genebass), 46 truncating variants (267 alleles) lower MPV by
0.54 SD per allele and raise PDW by 0.34 SD; MPV and PDW are the only two of the 4,523 phenotypes with *CKAP2L*
results in Genebass whose truncating burden passes P < 6.7e-7. p.Arg729Cys lowers MPV by 0.28 SD and leaves PDW unchanged, while three rarer missense
variants behave like truncations. The web page text is `content/bets/ckap2l-platelet-volume.json`.

Credit: Astle et al. 2016 (Cell) named *CKAP2L* as a platelet-index gene and proposed a tubulin/megakaryopoiesis
mechanism; the MPV effect of p.Arg729Cys is a row in its supplementary tables and in later GWAS tables (Vuckovic
2020, Chen 2020, Barton 2021), that of p.Arg689His in Barton 2021, and that of p.Arg729His (rs35691553, same codon) in
the Million Veteran Program (Verma 2024). The burden values used here are public in Genebass and other browsers of largely the same exomes.
What this analysis adds is the direction and size of the truncating effect, the comparison with the missense
alleles, and the PDW contrast.

## Inputs

All inputs are public results served by the Genebass web API (UK Biobank 394,841 exomes of European ancestry;
Karczewski et al. 2022, Cell Genomics). `fetch_data.sh` (which calls `00_fetch_genebass.py`) downloads them to
`DATA/ckap2l-platelet-volume/dl/genebass/` (`DATA` defaults to `data/`, see `shared/paths.py`); responses were
retrieved on 25 December 2026 and are cached, so re-runs use the same files (about 7 MB).

| Input | Endpoint | File |
|---|---|---|
| Gene-burden results for every phenotype, pLoF, missense\|LC and synonymous masks | `api/phewas/ENSG00000169607?burdenSet=<mask>` | `phewas_<mask>.json` |
| Variant annotation and QC records (VEP, LOFTEE, HGVS) | `api/gene/ENSG00000169607/variant-qc` | `variant_qc.json` |
| Gene QC per mask (carrier frequency, lambda) | `api/gene/ENSG00000169607/gene-analysis-qc` | `gene_analysis_qc.json` |
| Single-variant results for MPV (field 30100) and PDW (30110), inverse-normal transformed | `api/gene/ENSG00000169607/variant-associations/<analysis id>` | `varassoc_<analysis id>.json` |
| Burden rows with the variant ids of each mask, same two traits | `api/gene/ENSG00000169607/analysis/<analysis id>` | `analysis_<analysis id>.json` |

## Run order

`bash analysis/ckap2l-platelet-volume/run_all.sh all` runs everything (downloads are cached); `run_all.sh figures`
rebuilds `numbers.json` and the figure from `results/`. `python3 tools/check_repro.py ckap2l-platelet-volume` deletes
the outputs, re-runs the pipeline and checks that `numbers.json` and the figure come out identical. Every step runs
on one core in seconds, so there are no SLURM steps. Set `BB_PYTHON` to choose the interpreter (default `python3`;
the analysis used Python 3.12 with numpy 2, scipy 1.16 and matplotlib 3.10).

| Step | What it does |
|---|---|
| `fetch_data.sh` → `00_fetch_genebass.py` | caches the Genebass API responses |
| `config.py`, `gb_common.py` | gene settings; shared loaders, SE recovery, IVW pooling and leave-out checks |
| `01_burden.py` | burden rows for platelet count, plateletcrit, MPV and PDW in three masks; phenome-wide count of phenotypes below P 6.7e-7; every pLoF burden P value (`results/phewas_plof.tsv`) and the coding length, for the figure |
| `02_allelic_series.py` | per-variant table of the pLoF burden variants; pooled per-allele effects; leave-one-out, leave-strongest-out, leave-most-carried-out and allele-count-3 fits |
| `03_missense.py` | p.Arg729Cys and rare missense variants with MPV P < 1e-6 (AF < 1%, AC ≥ 20) on MPV and PDW; differences from the pooled truncating effect |
| `05_numbers.py` | merges the per-step number files into `numbers.json` with derived values (intervals, percentages) |
| `06_fig1.py` | Figure 1 (PNG copied to `site/assets/figures/ckap2l-platelet-volume/`) |

## Method in brief

- Truncating variants are those Genebass placed in the pLoF burden test of each trait (LOFTEE high-confidence
  stop-gained, frameshift and splice-acceptor variants, allele frequency below 1%); 48 records for MPV and PDW. Three records within 10 bases of each other with identical
  allele count, coefficient and P value (2-112757206-TC-T, 2-112757209-AATAGT-A, 2-112757215-CTG-C; probably one
  deletion in the same two carriers) are pooled as one variant (`collapse_split_records`), leaving 46 variants.
- Per-variant SE = |beta| / Φ⁻¹(1 − P/2); fixed-effect inverse-variance weighted pooling; 95% intervals as
  beta ± 1.96 SE. Leave-out fits: every single variant, the variant with the smallest P, the two with the smallest
  P, the variant with the most alleles, and variants with allele count at least 3.
- Differences between the pooled truncating effect and p.Arg729Cys use the two SEs in quadrature.

## Controls

- Negative control: the synonymous burden (MPV z −0.19, PDW z +0.29).
- Specificity: MPV and PDW are the only phenotypes of 4,523 below the Genebass burden threshold.
- Known positive at the variant level: p.Arg729Cys, the published MPV-lowering allele, lowers MPV (P 1.6e-90).
- Single-variant dominance: leave-one-out over all 46 variants.

## Outputs

`numbers.json`; `results/burden.tsv`, `results/phewas_summary.tsv`, `results/phewas_plof.tsv`, `results/variants_30100.tsv`,
`results/variants_30110.tsv`, `results/missense.tsv` and per-step number files; `figures/fig1.{pdf,png}`.

## Limitations

One cohort (UK Biobank, European ancestry); other public analyses of largely the same exomes are not replications. The truncating burden shows no significant change in platelet count (P = 0.28), but its interval includes the missense-burden coefficient for count. Standard
errors are recovered from P values. No conditional analysis on nearby common variants. The rare missense variants
were selected on MPV, so their PDW comparison is exploratory.
