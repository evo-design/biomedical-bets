# A RAC1 splice junction as a tumor-selective splicing gate

Splicing gates switch a therapeutic gene on only where a cell splices an intron in a particular way. The concept is
published (CD44 variant introns, synthetic introns keyed to *SF3B1* mutations, natural cryptic exons, a trans-splicing
ribozyme keyed to AIMP2-DX2, designed splicing elements; see the prior art on the web page). This analysis asks whether any natural
junction made by many carcinomas, independently of a splicing-factor mutation, is rare enough in normal tissue to
serve as such a gate. Of three candidate junctions, one survives: a junction in *RAC1* that joins a
donor 16 nt inside exon 3b (the exon that defines the RAC1b isoform) to an acceptor at the 136th nucleotide of exon 5
(chr7:6,398,678-6,402,002, Snaptron intron coordinates, GRCh38). Normal tissues include exon 3b at levels close to
tumors, but they rarely make this junction, even where they include the exon. Splice models predict that compact
constructs carrying the junction default to normal splicing. Whether tumor cells still make the junction from a
compact construct is the experiment. The web page text is `content/bets/splice-junction-gates.json`.

The other two candidates were dropped. The *TPM1* junction starts at the donor of an alternative first exon, so its
tumor bias comes from transcription start rather than splicing. The *SEPTIN9* junction is made in most adequately
sequenced samples of several normal blood, T cell and fibroblast studies, so it is not rare in normal tissue.

## Inputs

All inputs are public. `fetch_data.sh` downloads them (run from the repository root; `CHECK_ONLY=1` only checks the
URLs); `01_fetch_snaptron.py` fetches junction counts from the Snaptron web API. `PUBLIC` and `DATA` follow
`shared/paths.py`; `OWN` below is `DATA/splice-junction-gates/`.

| Input | Version | Location |
|---|---|---|
| Junction counts, TCGA (tcgav2), GTEx v8 (gtexv2), SRA human (srav3h) | Snaptron web API over recount3 alignments, queried 24 December 2026 | `OWN/snaptron/junctions/` |
| Snaptron sample metadata for the three compilations | `https://snaptron.cs.jhu.edu/data/<comp>/samples.tsv` | `OWN/snaptron/` |
| GENCODE gene annotation | release 44 (GRCh38) | `PUBLIC/raw/gencode_v44_annotation.gtf.gz` |
| Human reference genome | UCSC hg38 | `PUBLIC/hg38/hg38.fa` |
| TCGA PanCanAtlas ABSOLUTE purity and ploidy (Taylor et al. 2018) | `TCGA_mastercalls.abs_tables_JSedit.fixed.txt`, GDC file 4f277128-f793-4354-a13d-30cc7fe9f6b5 | `OWN/raw/` |
| SpliceAI (five-model ensemble) and Pangolin (heart, liver, brain, testis models) | SpliceAI 1.3.1 and Pangolin v1.0.1, with the model weights bundled in each package, run through the `proto_tools` wrappers (proto-tools 0.1.0, github.com/evo-design/proto-tools, commit 2d6a7fd), CPU | local install |

Snaptron's junction tables are not versioned; the queries are cached and every later step reads the cache.

## Run order

`bash analysis/splice-junction-gates/run_all.sh all` runs everything; downloads and Snaptron responses are cached.
Steps 01, 02, 05, 06 and 08 run in order inside one SLURM job (`step.sbatch`, submitted with `sbatch --wait`; 8 CPUs,
32 GB), because the cluster caps running jobs per user; the other steps run interactively in seconds. With
`BB_LOCAL=1`, `run_all.sh` runs that same script in the current shell instead (same thread settings; about 30
CPU-minutes and 6 GB), for when the queue is blocked.
`run_all.sh figures` rebuilds `numbers.json` and the figures from `results/`. `python3 tools/check_repro.py
splice-junction-gates` deletes the outputs, re-runs the pipeline and checks that `numbers.json` and the figures come
out identical. Set `BB_PYTHON` to the interpreter (Python 3.12 with pandas 3, numpy 2, scipy, pyarrow, pyfaidx,
matplotlib; `proto_tools` for step 05). The partition in `step.sbatch` belongs to our cluster.

| Step | What it does | Where |
|---|---|---|
| `fetch_data.sh` | GENCODE v44, hg38, Snaptron sample tables, TCGA ABSOLUTE purity | network, about 5 GB |
| `03_pseudogenes.py` | compares each *RAC1* junction sequence (spliced, continuing into the next exon where an exon ends) with the nine *RAC1* processed pseudogenes; microhomology at the neojunction ends | interactive, seconds |
| `04_constructs.py` | native gene windows (calibration), neojunction minigenes, compact *RAC1* cassettes, mutant controls (140 sequences, 2.2 Mb) | interactive, seconds |
| `01_fetch_snaptron.py` | junctions inside the *RAC1*, *TPM1* and *SEPTIN9* loci and around the control junctions (EGFRvIII, d16HER2) in the three compilations | SLURM job, network, minutes |
| `02_tables.py` | sample metadata subsets and one row per (sample, junction) | SLURM job, minutes |
| `05_score.py` | SpliceAI and Pangolin on every construct (CPU) | SLURM job |
| `06_tcga_gtex.py` | tumor share at a self-consistent depth, tumor prevalence, depth-aware GTEx comparison (observed/expected), pooled shares, sensitivity grid, leave-one-type-out, per type and tissue | SLURM job, about a minute |
| `06b_oe_prevalence.py` | prevalence-aware GTEx observed/expected (expected shares drawn from all well-powered tumors, positive or not) | interactive, seconds |
| `08_sra.py` | srav3h runs labeled by keyword rules (cancer, cell line, CCLE, fetal, inflamed, inflamed bowel, primary culture, immune, placenta); observed/expected positives, well-powered prevalence, and pooled shares per label and per study | SLURM job, minutes |
| `07_structure.py` | *RAC1*: exon 3b inclusion, neojunction per exon 3b mRNA, pairing of the internal donor, organ-matched tumor/normal ratios, internal-donor pairing per GTEx tissue, reading frames of the four exon 3b-related mRNAs (where each stops, NMD status), TCGA plates and sequencing centers; *TPM1*: cassette exon or first exon | interactive, seconds |
| `07b_purity.py` | neojunction share by ABSOLUTE tumor purity | interactive, seconds |
| `09_models.py` | site scores, calibration, new sites created by compaction | interactive, seconds |
| `10_numbers.py` | merges everything into `numbers.json` with derived values | interactive |
| `11_fig1.py`, `12_fig2.py` | Figures 1 and 2 | interactive |

## Definitions

- Share of a junction in a sample = junction reads / (junction reads + host reads). The host for *RAC1* is the
  exon 5 -> 6 junction. The MANE exon 4 -> 5 junction is identical over 2 x 38 nt to the processed pseudogene
  *RAC1P2*, so its reads can be lost as multi-mappers (`results/rac1_pseudogene_identity.tsv`); it is kept only as a
  sensitivity analysis.
- Positive: at least 2 junction reads. A 2-read call floors a positive sample's share at 2 / (2 + host reads), so
  shallow positives overstate the share. Tumor share s_T: median share among positive TCGA primary tumors (at least
  20 host reads) with at least D host reads, where D is the smallest depth at which a sample with D host reads shows
  at least 2 reads with probability >= 0.9 at that median, keeping at least 20 positives (for *RAC1*: 53 tumors with
  at least 3,149 exon 5 -> 6 reads, s_T 0.0012). Where no depth meets the condition (the dropped *TPM1* and *SEPTIN9*
  candidates), the depth that comes closest is used and a warning is printed. Well-powered: P(at least 2 reads)
  >= 0.9 at s_T given the host reads (Poisson; 3,120 exon 5 -> 6 reads for *RAC1*). Expected positives = sum of
  that probability over the samples of a set, i.e. as if every sample used the junction at s_T; the same observed /
  expected is reported for GTEx, TCGA tumors and adjacent normal tissue, and each SRA label. The prevalence-aware
  version averages each GTEx sample's probability over the shares of all well-powered tumors, zeros included
  (`06b_oe_prevalence.py`).
- Exon 3b inclusion = exon 3 -> 3b reads / exon 5 -> 6 reads; neojunction per exon 3b mRNA = neojunction reads /
  exon 3 -> 3b reads. No junction in these ratios has an exact copy in the nine *RAC1* processed pseudogenes
  (`results/rac1_pseudogenes.tsv`); exon 5 -> 6 differs from *RAC1P2* at one base.
- Within-tumor correlation of the neojunction share with exon 3b inclusion: tumors with at least 200 exon 5 -> 6
  reads. Purity terciles: tumor types with at least 60 tumors with ABSOLUTE purity calls.
- Organ-matched ratios: 14 tumor types against 12 GTEx tissues (COAD and READ share transverse colon, LUAD and LUSC
  share lung). The lower 95% bound is the smaller of the bootstrap bound (2,000 resamples) and the exact Poisson bound;
  resamples with no normal neojunction reads count as infinite, so the upper bound is infinite when they pass 2.5%.
  Pairs whose normal tissue has no neojunction reads have no finite ratio, so the median ratio is taken over the
  pairs with normal reads.
- SRA labels: cancer includes any cancer word and cancer cell lines named without one (HeLa, MCF-7, K562, HepG2,
  A549, HCT116, U2OS, Jurkat, LNCaP, SH-SY5Y, Caco-2, T84, SW480, SW620, HT-29, Calu-3, THP-1); the non-cancer cell
  line label keeps immortalized, transformed non-tumor, and stem cell lines. Pooled shares of SRA labels get bootstrap
  intervals resampling studies (lines within CCLE, a single study).
- SRA studies: `results/sra_studies.tsv` keeps studies with at least 10 well-powered runs or at least 10 expected
  positives; a study is labeled cancer, cell line, or with a keyword label when the majority of its runs are. The
  page quotes the highest observed / expected among non-cancer primary studies with at least 10 expected positives.
- New splice sites in compact constructs: `results/model_new_sites.tsv` gives, for every site scoring at least 0.5,
  its signed distance from the nearest joint between the two kept ends of a shortened intron.
- TCGA: one primary tumor (or one solid-tissue normal) per patient, lowest barcode; the patient is the first 12
  characters of the barcode (the GDC case ID is missing for some samples). GTEx: K562 runs excluded.

## Outputs

- `numbers.json`: every number quoted on the page; `cited_numbers.tsv`: the numbers on the page that are analysis
  parameters, identifiers or values from cited papers; `refs.tsv`: references (checked with `shared/bibcheck.py`).
- `results/`: `power_summary.tsv`, `power_sensitivity.tsv`, `power_leave_one_type_out.tsv`, `tcga_by_type.tsv`,
  `gtex_by_tissue.tsv`, `rac1_by_group.tsv`, `rac1_organ_matched.tsv`, `sra_categories.tsv`, `sra_studies.tsv`,
  `ccle_by_lineage.tsv`, `rac1_pseudogene_identity.tsv`, `rac1_neojunction_ends.tsv`, `rac1_purity_bins.tsv`,
  `rac1_purity_by_type.tsv`, `rac1_gtex_pairing.tsv`, `model_calibration.tsv`, `model_calibration_by_gene.tsv`, `model_calibration_hist.tsv`,
  `model_sites.tsv`, `model_new_sites.tsv`, `rac1_pseudogenes.tsv` and the per-step `numbers_*.json`.
- `DATA/splice-junction-gates/intermediate/` (not in the repository): per-sample tables; `model/`: constructs and
  scores.
- `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}`, copied to `site/assets/figures/splice-junction-gates/`.

## Controls

- Positive control for the matched-power test: EGFRvIII, a deletion junction absent from normal tissue, is called
  absent from GTEx (observed/expected 0). Negative control: d16HER2, an exon skip that normal tissue makes, gives
  observed/expected near 1.
- Sensitivity: read thresholds 2, 3 and 5 and power 0.8, 0.9 and 0.95 (s_T and D re-estimated for each setting),
  tumor share divided by 4 (at 3 and 5 reads too few GTEx positives are then expected to be informative), leave one
  tumor type out (s_T re-estimated each time), and the exon 4 -> 5 host.
- GTEx samples are not independent (several tissues per donor): `results/numbers_gtex_donors.json` gives the GTEx
  observed / expected with 2,000 bootstrap resamples of donors, the number of donors among the positives, and the
  ratio over primary tissues only (cultured cells left out).
- Cancer cells versus stroma: the Cancer Cell Line Encyclopedia (CCLE) lines in srav3h. Brain and blood tumors, which
  barely include exon 3b, serve as an internal negative. Solid-tumor line counts leave out the CCLE fibroblast lines.
- Normal states beyond GTEx: fetal tissue, inflamed tissue (including inflammatory bowel and celiac biopsies),
  primary cell culture, blood and immune cells, placenta, TCGA adjacent normal tissue.
- Splice models: annotated sites in the same constructs (positive), neojunction dinucleotides mutated (negative),
  in-locus calibration over annotated and unannotated GT/AG positions, three backbones, two compaction splits.

## What did not hold up

The *TPM1* and *SEPTIN9* junctions were dropped; inflamed bowel makes
the *RAC1* junction at about a third of the average tumor rate; immortalized non-cancer cell lines make it too;
kidney, thyroid and prostate cancers make little of it; per exon 3b transcript inflamed bowel makes it as often as
tumors; the switch of the internal donor toward exon 4 is weak in stomach, transverse colon, cultured fibroblasts,
and non-cancer primary samples outside GTEx (14-23% of its reads go to exon 5, against 32% in tumors), although
skin, lung, breast, tibial artery, and the tissues that include exon 3b most send 3.2% or less; even in tumors that make it, the junction accounts for well
under 1% of *RAC1* mRNA, so a gate copying it would have a low on-state unless the construct is tuned; and cutting
the introns of a compact cassette to 300 nt creates new predicted splice sites at the joints (500 nt or more did
not).
