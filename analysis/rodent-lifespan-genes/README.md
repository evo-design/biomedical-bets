# Most lifespan-correlated genes in a 26-species atlas may be chance hits from treating samples as independent

Web page: `content/bets/rodent-lifespan-genes.json`. Figure: `figures/fig1.png` (copied to `site/assets/figures/rodent-lifespan-genes/`).

Lu et al. 2022 (Cell Metabolism) sequenced six tissues from 26 mammals, mostly rodents (GEO GSE190756; blind mole rat
samples in GSE181413), and listed per tissue the genes whose Spearman correlation with maximum lifespan has |rho| > 0.4
at a Benjamini-Hochberg-adjusted P < 0.05 (Table S2). This analysis reads Table S2 (counts, the number of observations
implied by the published P values, and the phylogenetic independent contrast sheets), recomputes the counts from the
deposited Salmon tables, compares them with random traits simulated on the mammal tree under the same rule, and repeats
the analysis on species means and with phylogenetic regression.

## Inputs (all public; `fetch_data.sh`)

| File | Source | Used for |
|---|---|---|
| `GSE190756_RAW.tar`, `sm/GSE190756-GPL*_series_matrix.txt.gz` | GEO GSE190756 | per-sample Salmon gene counts (522 samples); species and tissue |
| `GSE181413_RAW.tar` | GEO GSE181413 | 20 blind mole rat samples (kidney, liver, lung, skin); the 40 mouse samples there use transcript IDs and are not used |
| `lu2022_mmc3.xlsx` | Lu et al. 2022 Table S2 (Elsevier supplementary file mmc3) | published per-gene Spearman and contrast results per tissue |
| `anage_data.txt` | AnAge (`dataset.zip`; build 15 in the copy used) | maximum lifespan and adult weight |
| `MamPhy_5911sp_NDexp_MCC.tre` | Upham et al. 2019, GitHub n8upham/MamPhy_v1 | maximum clade credibility tree |
| `GSE223748_series_matrix.txt.gz` | GEO GSE223748 (Mammalian Methylation Consortium) | lifespan or weight of three species absent from AnAge |

AnAge is updated in place, so a later download may hold a newer build. Three species absent from AnAge (*Neotoma
cinerea* lifespan, *Ondatra zibethicus* lifespan, *Cricetulus barabensis* weight) take values from the Mammalian
Methylation Consortium metadata (GEO GSE223748), read by `02_counts.py` from the series matrix that `fetch_data.sh` downloads; two take AnAge values of a close
relative (*Acomys russatus* lifespan from *A. cahirinus*; *Ellobius lutescens* lifespan and weight from *E. talpinus*),
and *Fukomys damarensis* is listed in AnAge as *Cryptomys damarensis*. GEO lists the 19 rat samples (platform
GPL31083) as *Rattus rattus*, but Lu et al. Table S1 lists them as "Rat" mapped to the *R. norvegicus* reference genome
(mRatBN7.2), so they take the AnAge *R. norvegicus* values (3.8 years, 300 g; *R. rattus* would give 4.2 years and
200 g). All sources are recorded in `results/traits.tsv`.

## Run order and resources

`bash analysis/rodent-lifespan-genes/run_all.sh all` from the repository root:

1. `fetch_data.sh`: downloads (about 180 MB; cached).
2. `compute.sbatch` (SLURM, 4 CPUs, 32 GB; about 15 minutes):
   - `01_extract.py`: extracts the per-sample tables to `data/rodent-lifespan-genes/work/` and writes `results/samples.tsv`.
   - `02_counts.py`: traits (`results/traits.tsv`), counts under the published rule, species-mean counts, phylogenetic
     regression (`results/counts.tsv`), and 200 tree-simulated traits per tissue (`results/null_counts.tsv`).
   - `03_lu_table.py`: Table S2 counts, the number of observations implied by the published P values, and contrast
     results (`results/lu_table.tsv`).
3. `04_numbers.py`: `numbers.json` (every number on the page).
4. `05_fig1.py`: `figures/fig1.{pdf,png}`.

`run_all.sh figures` repeats steps 3 and 4 from existing results.

## Methods

- Normalization: median-of-ratios size factors from genes counted in every sample of the tissue; log2(normalized + 1).
  Genes not annotated in a species are missing for that species; genes must be annotated in at least 10 species.
- Published rule: Spearman rho over samples, each sample carrying its species' maximum lifespan; t-approximation P values;
  Benjamini-Hochberg adjustment; |rho| > 0.4 and adjusted P < 0.05.
- Brain and heart use GSE190756 only (no blind mole rat samples); kidney, liver, lung, and skin add GSE181413.
- Random traits: Pagel's lambda fitted to log maximum lifespan on the tree by maximum likelihood on a grid of 23 values
  from 0 to 1 (0.99 to 1.0); 200 traits drawn from the
  multivariate normal with that covariance, assigned to samples by species, and counted with the same rule (100 more
  under Brownian motion as a check).
- Species level: species means of genes annotated in all species of the tissue; the same rule on species means; and
  phylogenetic GLS with lambda fitted per gene (same grid) on log lifespan, and on log lifespan plus log adult weight (BH < 0.10).
- Implied observations: the n (5 to 300) whose t-approximation P values, BH-adjusted for the Spearman sheets, best match
  the published values.

## Caveats

- Recomputed counts are higher than the published ones in every tissue (normalization and sample differences, and more
  genes tested in five of six tissues: 13,228 to 15,831 against 11,985 to 14,092), and the null is computed on the
  recomputed data. Random-trait medians are 51% to 73% of the recomputed counts and 58% to 82% of the published ones.
- Random-trait counts estimate what the rule yields without lifespan signal, which is not the same as the number of
  false positives among the published genes when real signal is present.
- Recomputed counts exceed the 90th percentile of random traits in 5 of 6 tissues, and species means find 9 to 143
  genes per tissue (of the 3,376 to 4,687 genes annotated in every species) against 2 to 14 for random traits, so
  lifespan signal is present.
- 17 to 26 species per tissue give limited power at the species level, especially with body mass in the model.
