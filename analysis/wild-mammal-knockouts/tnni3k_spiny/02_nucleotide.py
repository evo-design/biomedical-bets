"""Search for each mouse coding segment at the corresponding genomic locus.

Collect all local BLAST hits before thresholding. No spliced target model
or protein alignment is used to score an individual segment in this step.
"""
from pathlib import Path
import gzip
import subprocess
import sys

import pandas as pd
from Bio.Seq import Seq

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "shared"))
from paths import DATA

WORK = DATA / "wild-mammal-knockouts" / HERE.name
RESULTS = HERE / "results"
PAD = 10000


def interval(filename, contig, start, end):
    """Take a zero-based, half-open interval without indexing the whole genome."""
    chunks = []
    with gzip.open(filename, "rb") as stream:
        for line in stream:
            if line.startswith(b">") and line[1:].split()[0].decode() == contig:
                break
        offset = 0
        for line in stream:
            if line.startswith(b">"):
                break
            bases = line.strip()
            if offset + len(bases) > start:
                chunks.append(bases[max(start-offset, 0):end-offset])
            offset += len(bases)
            if offset >= end:
                break
    seq = b"".join(chunks).decode().upper()
    if not seq:
        raise ValueError(f"No target sequence from {filename} on {contig}")
    return seq


def extract(label):
    # Read the first mouse query hit on the genomic sequence.
    blocks = (WORK / "alignments" / (label + ".gff")).read_text().split("##PAF\tmouse\t")[1:]
    top = max((["mouse"] + b.splitlines()[0].split("\t") for b in blocks),
              key=lambda row: int(next(t[5:] for t in row if t.startswith("AS:i:"))))
    start, end = max(0, int(top[7]) - PAD), min(int(top[6]), int(top[8]) + PAD)
    seq = interval(WORK / "genomes" / (label + ".fna.gz"), top[5], start, end)
    assert len(seq) == end - start
    if top[4] == "-":
        seq = str(Seq(seq).reverse_complement())
    (WORK / (label + ".fa")).write_text(f">{label}\n{seq}\n")


def compare():
    segments = pd.read_table(RESULTS / "segments.tsv")
    queries = segments.loc[segments.label == "Mus_musculus", "dna"].to_list()
    queryfile = WORK / "mouse_coding.fa"
    queryfile.write_text("".join(f">{i}\n{s}\n" for i, s in enumerate(queries, 1)))
    rows = []
    for label in pd.read_table(RESULTS / "loci.tsv").label:
        cmd = ["blastn", "-task", "blastn", "-dust", "no", "-word_size", "9",
               "-query", str(queryfile), "-subject", str(WORK / (label + ".fa")),
               "-strand", "plus", "-evalue", "1", "-outfmt",
               "6 qseqid qstart qend sstart send pident bitscore evalue"]
        best = {}
        for line in subprocess.check_output(cmd, text=True).splitlines():
            n, begin, end, lo, hi, pct, score, e = line.split()
            i = int(n)
            if i not in best or best[i]["bits"] < float(score):
                best[i] = dict(qstart=int(begin), qend=int(end), start=int(lo), end=int(hi),
                               pct=float(pct), bits=float(score), evalue=float(e),
                               span=(int(end) - int(begin) + 1) / len(queries[i-1]))
        for i, dna in enumerate(queries, 1):
            hit = best.get(i, dict(evalue=float("nan"), span=0))
            rows.append(dict(label=label, segment=i, length=len(dna), **hit,
                             recovered=(hit["evalue"] <= .001 and hit["span"] >= .5)))
    pd.DataFrame(rows).to_csv(RESULTS / "nucleotide.tsv", sep="\t", index=False, float_format="%.8g")


if __name__ == "__main__":
    if len(sys.argv) > 1:
        extract(sys.argv[1])
    else:
        compare()
