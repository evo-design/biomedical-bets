# nell3-placental-loss

**Hypothesis.** A probably secreted protein with two TNF-receptor cysteine-rich domains and a calcium-binding EGF domain
(opossum LOC103093635, XP_007504908.2; called nell3 in fish and frogs) is conserved from lamprey to marsupials and
monotremes but may have been lost in all placental mammals, which keep at most disabled remnants in the conserved
*GAD2*–*APBB1IP* interval (in human, the transcribed unitary pseudogene ENSG00000284951 on chromosome 10).

## Inputs

| Input | Version / accession | Used for |
|---|---|---|
| Query proteins (NCBI Protein) | opossum XP_007504908.2; *Xenopus tropicalis* XP_031760004.1; human GAD2 NP_000809.1, APBB1IP NP_061916.3, NELL1 NP_006148.2, NELL2 NP_006150.1 (`queries.tsv`) | searches, synteny anchors, homology check |
| NCBI proteomes | 76 vertebrates: 55 placental, 2 marsupial, 2 monotreme, 17 other (`proteomes.tsv`); RefSeq except the humpback whale (GenBank GCA_041834305.1) | BLASTP, reciprocal best hits |
| Genome assemblies | 22 (`genomes.tsv`): human hg38 (UCSC); mouse GCF_000001635.27, rabbit GCF_009806435.1, dog GCF_011100685.1, pig GCF_000003025.6, shrew GCF_027595985.1, pangolin GCF_014570535.1, bat GCF_014108235.1, elephant GCF_030014295.1, tenrec GCF_000313985.2, aardvark GCF_000298275.1, manatee GCF_000243295.1, golden mole GCF_000296735.1, sloth GCF_015220235.1, armadillo GCA_030445035.2, tamandua GCA_023851605.1; opossum GCF_027887165.1, Tasmanian devil GCF_902635505.1, monito del monte GCF_019393635.1, koala GCF_002099425.1; platypus GCF_004115215.2, echidna GCF_015852505.1 | miniprot and tblastn in the syntenic interval |
| Pfam-A | 38.0 (EBI) | domain architecture |
| Ensembl REST | gene ENSG00000284951, GAD2, APBB1IP; Compara homology of zebrafish nell3 ENSDARG00000096932 and lookup of ENSG00000165973 | annotation of the human remnant; database orthology call |

`fetch_data.sh` downloads everything (about 24 GB) into `data/nell3-placental-loss/dl/`.

## Run order

```
bash analysis/nell3-placental-loss/run_all.sh all       # fetch (cached), step 01 via sbatch --wait, steps 02-04
bash analysis/nell3-placental-loss/run_all.sh figures   # numbers.json and the figure from results/
```

| Step | What | Resources |
|---|---|---|
| `fetch_data.sh` | downloads | network, about 24 GB |
| `00_queries.py` | query FASTA files from the downloaded records | seconds |
| `01_compute.sbatch` (`01_compute.py`) | BLASTP of the opossum and Xenopus proteins against the 76 proteomes (E < 1e-5) and reciprocal BLASTP of each best hit against the opossum proteome; hmmscan against Pfam-A; pairwise BLASTP against human NELL1 and NELL2; miniprot 0.18 of the opossum and Xenopus proteins plus the GAD2 and APBB1IP anchors against each genome; tblastn of the opossum protein against the GAD2–APBB1IP interval plus 300 kb on each side (in pangolin and koala, whose flanking genes lie on different contigs, 300 kb around each flanking gene) | SLURM, 16 cores, 64 GB, about 30 to 40 minutes |
| `02_summarize.py` | per-genome status: intact (a miniprot alignment in the interval covering at least 70% of the protein with no frameshift or stop), remnant (any alignment or tblastn HSP at E < 1e-5 in the interval), or none; frameshift and stop positions; non-redundant tblastn HSPs; the query length and Ensembl records used by `03_numbers.py` | 1 core, a minute |
| `03_numbers.py` | `numbers.json`, including lesion positions shared between genomes (within 2 residues) | seconds |
| `04_fig1.py` | Figure 1 | seconds |

Tools on PATH: BLAST+ (blastp, makeblastdb, tblastn), HMMER 3 (hmmscan, hmmpress), miniprot 0.18 (or `MINIPROT`),
seqkit; Python 3 with pandas and matplotlib (`BB_PYTHON`).

## Outputs

- `results/panel_hits.tsv` (best hit per proteome and reciprocal status), `results/pfam.tsv`, `results/nell.tsv`
- `results/genomes.tsv` (status per genome), `results/lesions.tsv` (frameshifts and stops), `results/hsps.tsv`
- `results/external.json` (opossum query length; Ensembl gene ENSG00000284951 and the Compara orthologue of zebrafish nell3)
- `numbers.json`, `figures/fig1.{pdf,png}` (copied to `site/assets/figures/nell3-placental-loss/`)

## Notes

- Lesion counts differ between miniprot (spliced, frameshift-aware) and tblastn (unspliced HSPs, which can read into
  introns); both are reported. Stops counted from tblastn are those inside non-redundant HSPs at E < 1e-5.
- The human remnant lies at chr10:26,379,026-26,387,360 (miniprot), nearly the same span as the Ensembl gene
  ENSG00000284951 (26,379,034-26,387,374).
