# SCN1A in the developing prefrontal cortex

How does the share of nuclear RNA from *SCN1A* change in excitatory and inhibitory neurons between infancy and childhood? The main estimate compares the two cell groups from each of 21 prefrontal cortex donors. We use a ratio within each donor to distinguish an age difference between neuron types from a shift common to both.

## Running the analysis

From the repository root, using the environment in [environment.yml](../../environment.yml), run

```sh
bash analysis/scn1a-developing-cortex/run_all.sh all
```

The pipeline uses one CPU and about 500 MB of input files. It takes a few minutes with downloads cached. `run_all.sh figures` regenerates the estimates and figures from existing donor tables. To verify an existing run, use `python3 tools/check_repro.py scn1a-developing-cortex` from the repository root.

[fetch_data.sh](fetch_data.sh) retrieves the files in [sources.tsv](sources.tsv) under `data/scn1a-developing-cortex/` or the corresponding directory under `BB_DATA`. It checks the SHA-256 of each input, including cached files. Each UCSC row is a byte range in a binary file. The manifest's URL fragment names the index key, and the checksum covers the compressed row. If a provider replaces an input, check its version before changing the manifest.

| Public inputs, accessed December 27, 2026 | Files used |
|---|---|
| Herring et al. 2022, [GSE168408](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE168408), [Table S1](https://ars.els-cdn.com/content/image/1-s2.0-S0092867422012582-mmc1.xlsx) | All 22 filtered single-nucleus RNA libraries from postnatal donors under 18 years, plus donor and library metadata from sheets B and C. |
| Velmeshev et al. 2023, [Human Cortical Development](https://cells.ucsc.edu/pre-postnatal-cortex/all/rna/) | All Cells RNA metadata, expression index, and two gene rows in the UCSC Cell Browser. We use only samples assigned to Velmeshev. Samples from Herring also appear in this resource and are excluded. |
| Jeffries et al. 2025, [human prefrontal cortex profiles](https://publications.wenglab.org/SomaMut/Jeffries_Yu_BrainAging_2025/) | `pfc.clean.cpm.tar.gz` and `sample_information.xlsx`. Four donors under age 18. |

## Processing and outputs

1. [01_profiles.py](01_profiles.py) reads each Herring matrix separately. It writes integer sums by library in [libraries.tsv](results/libraries.tsv) and donor-level counts per million (CPM) in [herring.tsv](results/herring.tsv). It also reads the Jeffries cell-class tables, where the unlogged columns sum to 10,000, into [jeffries.tsv](results/jeffries.tsv).
2. [02_velmeshev.py](02_velmeshev.py) uses the published excitatory and interneuron labels, requiring *LHX6* detection in interneurons. [velmeshev.tsv](results/velmeshev.tsv) lists the cell counts and *SCN1A* totals for prefrontal samples from donors under 18. This comparison uses mean counts per nucleus, which can vary with sequencing depth.
3. [03_contrasts.py](03_contrasts.py) writes [donor_ratios.tsv](results/donor_ratios.tsv), [contrasts.tsv](results/contrasts.tsv), and [numbers.json](numbers.json). In the first table, `ex` and `lx` are log₂(CPM + 1). The second gives back-transformed medians, fold changes, percentile bootstrap intervals, and two-sided exact Mann–Whitney P values. The seed is 919. Estimates from very small subgroups are descriptive, and their bootstrap intervals can be too narrow. All P values are nominal.
4. [04_figure.py](04_figure.py) reads only the result tables and produces [Figure 1](figures/fig1.pdf) and its PNG copy in both the analysis and site directories.

## Donors and controls

We use ages from Table S1B. In particular, library RL2986 is labeled `1y_c` in GEO but corresponds to an infant aged 261 days. We match by library identifier because the tables number the individuals differently. We use age in days divided by 365.25 where available, then reported years otherwise. RL1786 and RL1613 are two libraries from the same child, so their counts are combined before normalization. For the main age comparison, infants are under one year and older children are at least three and under 18. The four intermediate donors appear in the continuous age analysis and in Figure 1A–B.

Excitatory nuclei have at least two counts summed over *SLC17A7*, *SATB2*, and *NEUROD6*, with no *GAD1* or *GAD2* counts. Inhibitory nuclei satisfy the reverse, with at least one count of *LHX6* for the main comparison. Cells satisfying neither rule still enter the all-nucleus pool. Within each donor and class we divide total *SCN1A* counts by the sum of counts across all genes. We compare the median log ratio of excitatory to inhibitory CPM plus one between age groups, resampling donors separately within each group. This keeps both measurements from an individual together. The cross-group comparisons share donors.

Sensitivity analyses include the broader inhibitory class, alternate marker thresholds, excitatory subgroups, cell count and capture thresholds, area 9 alone, the two library preparation batches that span both age groups (lot 7: two infants and four older donors from three areas; lot 5: one of each), alternate sodium channels, raw counts per nucleus, and the fraction of nuclei detecting *SCN1A*. The latter two depend on capture depth. For the alternate markers, `simple` uses *SLC17A7* or *GAD1* with exclusion of opposite markers as specified in the script. `loose` uses one count, and `deep` requires at least 2,000 total counts per nucleus. Cortical layer markers can themselves vary with age.

The Velmeshev and Jeffries comparisons use published labels and do not necessarily sample the same inhibitory subtypes. The possible overlap sensitivity analysis removes Velmeshev donors matching a Herring child on age in completed years, sex, and postmortem interval. Such a match cannot establish sample identity. We do not combine the three series into one estimate. The RNA measurements do not specify an absolute channel abundance, an electrical response, or a dose.
