# sema6a-neo-exon

**Hypothesis.** The *SEMA6A* neo-exon that the SNAF study (Li et al. 2024, Sci Transl Med) nominated as a
tumor-specific extracellular target in melanoma is spliced into as large a share of *SEMA6A* transcripts in normal
tibial nerve as in metastatic melanoma. Melanoma carries more junction reads, but roughly in proportion to its higher
total *SEMA6A*, so an antibody against the isoform may add little selectivity over an antibody against total SEMA6A.
All data are RNA.

The junction in SNAF's analysis code (uid `ENSG00000092421:E22.1-E24.1_116468915`) is J1 below. With J2 it defines a
66-nt in-frame cassette exon (chr5:116468850-116468915, minus strand) between exons 17 and 18 of the MANE Select
transcript ENST00000343348. It replaces G577 with 23 residues in the extracellular segment (UniProt Q9H2E6, residues
19-649), is in CHESS 2.2 and in neither GENCODE v44 nor CHESS 3.1.3.

| junction | GRCh38 intron (minus strand) | meaning |
|---|---|---|
| J1 | chr5:116468916-116473072 | exon 17 -> cassette (SNAF's junction) |
| J2 | chr5:116467748-116468849 | cassette -> exon 18 |
| S | chr5:116467748-116473072 | exon 17 -> exon 18 (skips the cassette) |
| J1b, Sb | ...-116472884 | the same from an alternative upstream donor |

Usage = J1 / (J1 + S) in libraries with J1 + S >= 20 reads.

## Inputs

| input | version / access | source | used for |
|---|---|---|---|
| Snaptron junctions, region chr5:116466000-116475000, minus strand | gtexv2 (GTEx v8), tcgav2 (TCGA), srav3h (SRA human); recount3 alignments; fetched 25 December 2026 | https://snaptron.cs.jhu.edu/ | per-library junction counts |
| Snaptron gene coverage, *SEMA6A* and *PMEL* | gtexv2, tcgav2 (recount3 gene sums, GENCODE v26) | Snaptron `genes` endpoint | total-gene abundance and positive control |
| Snaptron sample metadata | gtexv2, tcgav2, srav3h `samples.tsv` | https://snaptron.cs.jhu.edu/data/ | tissue, donor, project, sample type, junction totals, mapped reads, read length, SRA text fields |
| GENCODE v44 annotation | release 44 | EBI FTP | MANE exons and coding sequence; cassette absent |
| CHESS 2.2 and 3.1.3 (GRCh38) | GitHub releases v2.2, v.3.1.3 | github.com/chess-genome/chess | cassette annotation |
| hg38 | UCSC | hgdownload.soe.ucsc.edu | splice-site motifs, translation |
| UniProt Q9H2E6 | entry version 191, last updated 4 November 2026 (REST, 25 December 2026; recorded in `results/structure.json`) | rest.uniprot.org | topology and canonical sequence |
| GTEx v8 median gene TPM | RNASeQC v1.1.9 | storage.googleapis.com/adult-gtex | context only |
| SNAF `analysis_new.py` | commit e0cce1b | raw.githubusercontent.com/frankligy/SNAF | uid of the SEMA6A event (read as text, never executed) |

`fetch_data.sh` downloads everything except the Snaptron junction and gene queries, which `01_fetch_snaptron.py`
fetches and caches. Downloads go to `$BB_DATA/sema6a-neo-exon/` (default `data/sema6a-neo-exon/`) and the shared
`data/public/` (GENCODE, hg38).

## Run order

```
bash analysis/sema6a-neo-exon/run_all.sh all       # about 10 minutes, mostly downloads on a first run
bash analysis/sema6a-neo-exon/run_all.sh figures   # numbers.json and figures from results/
```

| step | what it does | resources |
|---|---|---|
| `fetch_data.sh` | public downloads (cached) | network |
| `01_fetch_snaptron.py` | Snaptron junction and gene queries (cached) | network |
| `02_structure.py` | exon structure, annotation check, motifs, translation, UniProt topology, SNAF uid | 1 CPU, 1 GB, about 1.5 min |
| `03_tcga_gtex.py` | per-library metrics, group summaries, artefact checks, RNA window test, depth strata, tissue table | 1 CPU, 2 GB, under 1 min |
| `04_sra.py` | SRA classes from metadata text, per-study medians | 1 CPU, 2 GB, under 1 min |
| `05_numbers.py` | `numbers.json` | seconds |
| `06_fig1.py`, `07_fig2.py` | figures 1 and 2, copied to `site/assets/figures/sema6a-neo-exon/` | seconds |

Steps 02-04 run in one SLURM job (`step.sbatch`, submitted with `sbatch --wait`); `BB_LOCAL=1` runs them in the shell.

## Outputs

- `results/structure.json`: exon numbers and residues, cassette length and frame, annotation sets containing the
  exon, motifs, translated insert, UniProt topology, SNAF uid line.
- `results/persample_tcga_gtex.tsv.gz`: one row per GTEx or TCGA library (junction counts, usage under three
  definitions, abundance normalisations, gene coverage).
- `results/groups.tsv`: every GTEx tissue and TCGA project x sample type; `results/atlas.tsv`: groups with at least 20
  libraries, sorted by mean cassette inclusion per million junction reads.
- `results/window_test.tsv`: melanoma/normal ratios for the junction, total *SEMA6A* and *PMEL*, medians and means.
- `results/depth_bins.tsv`: libraries with at least 5 J1 reads by local depth.
- `results/sra_classes.tsv`, `results/sra_by_study.tsv`, `results/sra_informative.tsv.gz`, `results/sra.json`.
- `results/tcga_gtex.json`: headline statistics and bootstrap intervals (an unbounded limit, from resamples with a
  zero denominator, is written as null; `*_ror_n_inf` counts those resamples).
- `numbers.json`: every number on the page; `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}`.

## Controls and checks

- Positive control for the abundance comparison: *PMEL*, a melanocyte gene, is 2,749 times higher in metastatic
  melanoma than in tibial nerve (medians), so the normalisation detects a melanoma-restricted transcript.
- Artefact checks: canonical GT-AG motifs at J1, J2 and S; nerve libraries with J1 reads come from 179 donors; J2 is
  detected in 149 of 181 J1-positive nerve libraries; J1 and J2 counts correlate (Spearman 0.47 nerve, 0.83 melanoma).
- Alternative usage definitions (J1 over all reads from the exon 17 donor; mean inclusion over inclusion plus both
  skipping junctions) give nerve/melanoma ratios of 1.05 and 1.12.
- Count thresholds by depth: the share of libraries with at least 5 J1 reads is the same in melanoma and nerve at
  equal local depth (20-49 reads: 7.1% and 7.2%; Mantel-Haenszel OR 0.86, 95% CI 0.37-1.96).
- Normalisers: TCGA (2x48 nt) and GTEx (2x76 nt) differ in junction reads per uniquely mapped read (0.176 against
  0.249); junction counts are therefore normalised to junction reads and gene coverage to mapped bases.

## What fails or stays open

- The mean-based junction/gene ratio against nerve is 1.56 (95% CI 1.31-1.86): the junction's window is somewhat
  wider than the gene's in the upper tail of melanomas, though below the twofold margin used for a wider window. The
  page therefore says "little" added selectivity, not none.
- The median-based junction/gene ratio against nerve (0.84) has no upper confidence limit: 48% of nerve libraries
  have no J1 reads, so the nerve median is zero in 351 of the 2,000 bootstrap resamples, which give an infinite
  ratio. These resamples are kept (as +inf), and the interval is reported as 0.64 to unbounded; the bounded
  comparison with nerve rests on the means.
- Against adult skin the isoform does widen the RNA window (mean-based ratio of ratios 3.47 and 4.51).
- Peripheral nerve outside GTEx could not be tested (3 informative SRA libraries). The adult dorsal root ganglion
  result is one patient (6 libraries with technical replicates); adult trigeminal ganglia (5 shallow libraries) give
  0%. Cultured Schwann-cell models and fetal spinal cord barely use the exon, so the cell of origin in nerve is open.
  SRP125441 matches the ganglion regex through its title, but its 18 informative libraries are undifferentiated
  induced pluripotent stem cells (sample attribute "cell type: IPSC"), so the page reports the two adult ganglion
  studies separately; the DRG row of `sra_classes.tsv` still pools all three studies.
- Short reads show junctions, not the full-length isoform; no protein was measured.
