"""RNA-seq support statements of the NCBI RefSeq models of guinea pig Tnfrsf6b and ground squirrel Mchr2, Il26,
S100a12, and Il37 (GenBank records, "Supporting evidence includes ..." note written by the NCBI annotation pipeline).

Writes results/refseq_support.tsv.
"""
import re

import pandas as pd

from common import DATA, REFSEQ, RES

rows = []
for acc, (sp, gene) in REFSEQ.items():
    t = re.sub(r"\s+", " ", open(DATA / "refseq" / f"{acc}.gb").read())
    m = re.search(r"Supporting evidence includes similarity to: (.+?)\"", t)
    if not m:
        raise SystemExit(f"no evidence note in {acc}")
    note = m.group(1)
    cov = re.search(r"(\d+)% coverage of the annotated genomic feature by RNAseq alignments", note)
    smp = re.search(r"including (\d+) samples? with support for all annotated introns", note)
    lr = re.search(r"(\d+) long SRA reads?", note)
    ann = re.search(r"Annotation Name :: (\S+)", t)
    rows.append(dict(accession=acc, species=sp, gene=gene, rnaseq_coverage_pct=int(cov.group(1)) if cov else None,
                     samples_all_introns=int(smp.group(1)) if smp else 0, long_sra_reads=int(lr.group(1)) if lr else 0,
                     annotation=ann.group(1) if ann else "", note=note))
R = pd.DataFrame(rows)
R.to_csv(RES / "refseq_support.tsv", sep="\t", index=False)
print(R.drop(columns="note").to_string())
