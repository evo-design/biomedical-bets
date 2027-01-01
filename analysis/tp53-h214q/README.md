# tp53-h214q

**Hypothesis.** The human germline variant *TP53* c.642T>G (p.His214Gln; ClinVar VCV000140943) may be benign:
glutamine, the residue it introduces, is the wild-type p53 residue at this position in sharks and rays, most ray-finned
fishes, turtles, marsupials, and monotremes (as in human p63 and p73), and, separately, in all sampled mustelids, whose
residues 209-219 match human except at 214 and whose raw genome sequence carries the codon CAG that c.642T>G creates.

## Inputs

| Input | Version | Source | Used for |
|---|---|---|---|
| NCBI Datasets gene package (protein FASTA, gene report) for the 669 TP53 orthologs in `ortholog_genes.tsv` | NCBI ortholog set of GeneID 7157, December 26, 2026 (274,256-byte zip) | api.ncbi.nlm.nih.gov/datasets/v2/gene/download | residue at human 214 |
| NCBI Datasets taxonomy reports of the 669 species | as served on December 27, 2026 | api.ncbi.nlm.nih.gov/datasets/v2/taxonomy/dataset_report | clades |
| NCBI nucleotide segments spanning TP53 (human GRCh38 and four mustelid assemblies) and proteins CAD10682.1, NP_003713.3, NP_005418.1 | accessions and coordinates in `fetch_data.sh` | eutils.ncbi.nlm.nih.gov | mustelid codon; p63, p73, opossum cDNA |
| MaveDB score sets 00000068-a/b/c-1, 00001235-a-1, 00001234-0-1, 00001213-a-1, 00001277-a-1 | as served on December 26, 2026 (byte sizes in `fetch_data.sh`) | api.mavedb.org | functional scores |
| ClinVar VCV000140943 | version 75 | eutils.ncbi.nlm.nih.gov (db=clinvar, rettype=vcv) | germline classifications |
| cancerhotspots v2 (`hotspots_v2.xls`) | v2 | cancerhotspots.org/files | tumor counts at residue 214 |

`ortholog_genes.tsv` is the gene and taxonomy ID of every report returned by the NCBI Datasets v2 ortholog query
`https://api.ncbi.nlm.nih.gov/datasets/v2/gene/id/7157/orthologs?page_size=1000`; the query returned the same 669
pairs on December 26 and December 28, 2026. NCBI updates its ortholog sets, so a later query may differ.

## Run order (from the repository root)

```
bash analysis/tp53-h214q/run_all.sh all       # fetch (cached), steps 01-02 through SLURM, numbers, figure
bash analysis/tp53-h214q/run_all.sh figures   # numbers.json and figure from results/
```

Python 3 with pandas, xlrd (for the `.xls` file), Biopython, scipy, and matplotlib; set `BB_PYTHON` to the interpreter.
The committed figure was rendered with matplotlib 3.10.7 (pandas 3.0, Arial). The figure code has no typed-in values
and only seeded jitter, but other matplotlib versions antialias text differently: matplotlib 3.11.2 changes about 4% of
the pixels (text edges only), which `tools/check_repro.py` reports as a difference. Use matplotlib 3.10.7 to reproduce
the PNG pixel for pixel.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads the inputs (about 10 MB) | network |
| `01_orthologs.py` | aligns every ortholog protein to human p53, keeps the best per gene, applies the DNA-binding-domain filter (coverage at least 0.9, identity at least 0.5 over human residues 94-292), counts the residue at 214 by clade; p63, p73, opossum cDNA; six-frame search of the genomic segments for the motif around 214 and its codon | under a minute |
| `02_function.py` | MaveDB scores of all substitutions at residue 214 (rank of p.His214Gln, rescaled scores for the figure), Funk et al. 2025 scores per nucleotide change at codon 214 with synonymous and nonsense medians, ClinVar classification counts, cancerhotspots counts at 214 | seconds |
| `03_numbers.py` | collects the values shown on the page into `numbers.json` | seconds |
| `04_fig1.py` | Figure 1 | seconds |

`01_compute.sbatch` runs steps 01 and 02 (job name `bb_tp53-h214q_compute`, log in `data/logs/`).

## Outputs (`results/`)

`orthologs_res214.tsv`, `clade_res214.tsv`, `extra_res214.tsv`, `mustelid_codon214.tsv`, `mavedb_res214.tsv`,
`mavedb_summary.tsv`, `funk_codon214.tsv`, `clinvar_140943.tsv`, `hotspots_214.tsv`, `numbers_01.json`,
`numbers_02.json`.

## Controls and checks

- Human numbering check (H214, R175) before mapping; the opossum p53 cDNA (independent of genome annotation) and the
  raw genomic codon in four mustelid assemblies confirm the gene models.
- Orientation of each MaveDB set from R175H, R248Q, and R273H; the pathogenic p.His214Arg is shown for comparison.
- The two MaveDB deposits of the endogenous-locus screen must agree for c.642T>G (checked in step 02).

## What fails or limits the result

Glutamine outside mustelids reflects one ancestral state on a different local sequence; mustelid p53 differs from
human at up to 11.6% of DNA-binding-domain positions; non-primate tolerance is weaker evidence than primate tolerance;
one ClinVar submitter applies the TP53 expert-panel PM1 and PM5 criteria (PM5 from the pathogenic p.His214Arg) and keeps the variant uncertain; carriers with cancer exist
without segregation data; possible hyperactivity is untested here.
