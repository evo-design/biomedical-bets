# Unlike mice and rats, guinea pigs may retain an expressed DcR3 decoy, and squirrels IL-26, S100A12, and MCHR2

Mice and rats lack *TNFRSF6B*, the gene for decoy receptor 3 (DcR3), so TL1A antibodies designed to spare DcR3 cannot
be tested in them. This analysis aligns human proteins to 17 rodent genome assemblies, keeps gene models whose best
match in the human proteome is the query gene, and checks synteny, assembly gaps, guinea pig colon RNA-seq, NCBI RefSeq
support statements, and TOGA gene-loss classes across 115 rodent assemblies. Guinea pigs (two assemblies) carry a
full-length, syntenic, spliced and transcribed *TNFRSF6B*; squirrels and marmots carry intact *MCHR2*, *S100A12*,
*IL37*, and mostly *IL26*; mouse, rat, hamster, and deer mouse carry no intact copy of any of the five.

## Inputs (downloaded by `fetch_data.sh` into `$BB_DATA/guinea-pig-dcr3/`, default `data/guinea-pig-dcr3/`)

| File | Source | Version or date |
|---|---|---|
| `genomes/<accession>_<name>_genomic.fna.gz` (17 files) | NCBI Genomes FTP | assemblies listed in `common.py` and `fetch_data.sh`; downloaded December 27, 2026 |
| `ref/MANE.GRCh38.v1.5.{summary.txt,ensembl_protein.faa}.gz` | NCBI RefSeq MANE | release 1.5 |
| `ref/rat_GULO_P10867.fasta` | UniProt REST | retrieved December 27, 2026 |
| `toga/overview.table.tsv`, `toga/<assembly>/loss_summ_data.tsv.gz` (115 rodent assemblies, `toga_rodent_assemblies.txt`) | TOGA download server, human hg38 reference | downloaded December 26, 2026 |
| `refseq/<accession>.gb` (XM_003462829.6, XM_005335882.5, XM_021728691.3, XM_005331250.5, XM_005340256.3) | NCBI E-utilities (GenBank records) | retrieved December 27, 2026 |
| `sra/SRR18919721_1.fastq`, `sra/SRR18919723_1.fastq` | NCBI SRA via `fastq-dump -X 4000000` (read 1) | retrieved December 27, 2026 |

`results/input_sha256.tsv` records the SHA-256 of every input except the 115 per-assembly TOGA loss tables.

## Run order

`bash analysis/guinea-pig-dcr3/run_all.sh all` from the repository root. Set `BB_PYTHON` to a Python with pandas, numpy,
and matplotlib, and `MINIPROT`, `DIAMOND`, `MINIMAP2`, `SAMTOOLS`, and `FASTQ_DUMP` to the binaries (versions used:
miniprot 0.18-r281, DIAMOND 2.2.9, minimap2 2.31-r1302, samtools 1.25, SRA Toolkit 3.4.1).

1. `fetch_data.sh` downloads the inputs (cached; about 14 GB, almost all genomes).
2. `compute.sbatch` (one SLURM job, 32 cores, 120 GB, about 10 minutes):
   - `01_queries.py`: query FASTA (the five claim genes, the controls *TNFRSF11B*, *MCHR1*, *CETP*, rat *GULO*, and the
     human neighbors of each claim gene) and the reference proteome (all MANE Select proteins plus rat GULO).
   - miniprot (`--gff --trans --outs=0.3 --outn=10 -p 0.3 -N 30`) against each assembly, four at a time.
   - `02_models.py`: parses the alignments and writes the translated models.
   - DIAMOND blastp (`--more-sensitive -k 5 -e 1e-5`) of every model against the reference proteome.
   - `03_calls.py`: calls, synteny, and the *RTEL1*-*ARFRP1* interval (length and unknown bases).
   - minimap2 (`-ax splice:sr`) of the guinea pig colon reads to mCavPor4.1; samtools counts over each region.
   - `04_toga.py`, `05_refseq.py`, `06_rna.py`: TOGA classes by species and group, RefSeq support statements, and read
     counts, junctions, and coverage.
3. `07_numbers.py` writes `numbers.json`; `08_figures.py` draws `figures/fig1` and `figures/fig2` and copies the PNGs to
   `site/assets/figures/guinea-pig-dcr3/`.

`run_all.sh figures` reruns only step 3.

## Definitions

- Ortholog model: a miniprot model whose best DIAMOND match among MANE Select proteins is the query gene.
- Call: the best ortholog model (intact models first, then by miniprot score) is intact (at least 90% of the human
  protein aligned, no frameshift, no in-frame stop), disrupted (a frameshift or stop), or partial (less than 90%
  aligned); absent means no ortholog model.
- Synteny: human neighbors whose best model lies on the same sequence within 1 Mb.
- TOGA species class: the most intact class over a species' assemblies (I, PI, UL, L, M, PM, PG). The gray squirrel
  appears in the TOGA table as both *Sciurus* and *Neosciurus carolinensis*; the two assemblies count as one species.

## Outputs (`results/`)

`calls.tsv`, `alignments.tsv`, `alignments_rbh.tsv`, `anchors.tsv`, `tnfrsf6b_interval.tsv`, `rna_regions.tsv`,
`rna_counts.tsv`, `rna_junctions.tsv`, `rna_coverage.tsv`, `refseq_support.tsv`, `toga_assemblies.tsv`,
`toga_species.tsv`, `toga_groups.tsv`, `queries.tsv`, `input_sha256.tsv`.

## Controls

- *TNFRSF11B* (osteoprotegerin, the closest relative of DcR3) and *MCHR1* are intact in all 17 assemblies.
- Known losses are recovered: *CETP* is absent from mouse and disrupted in rat; *GULO* is disrupted in both guinea pig
  assemblies (2 frameshifts, 2 stops) and intact in mouse and rat.
- Paralog guard: the guinea pig DcR3 model matches DcR3 (402 bits) far better than osteoprotegerin (156 bits).
- Assembly gaps: 9 of the 10 assemblies without a *TNFRSF6B* model have no unknown bases between *RTEL1* and *ARFRP1*.

## What fails or is left open

- No protein or binding data: whether guinea pig DcR3 binds guinea pig TL1A, FAS ligand, or LIGHT is untested.
- *GULO* is also called disrupted in the gray squirrel and beaver assemblies, and *IL26* in two squirrel assemblies,
  by single frameshifts; single-assembly lesions may be sequencing errors.
- TOGA calls *MCHR1* an uncertain loss in 71 of 96 rodent species although every assembly here carries it intact, so
  TOGA loss calls are noisy; the intact calls carry the argument.
- The RNA evidence is one tissue (colon), two runs, read 1 only.
