"""Build the protein queries and the human reference proteome.

Queries (DATA/work/query.faa): the human MANE Select proteins of the five claim genes, of the controls TNFRSF11B, MCHR1,
and CETP, and of the synteny anchors around each claim gene (common.ANCHORS), as well as the rat GULO protein (UniProt
P10867), since the human GULO gene is a pseudogene without a protein.
Reference (DATA/work/mane.faa): every MANE Select human protein, plus rat GULO, for the reverse search.
Also writes results/input_sha256.tsv with the SHA-256 of every input file except the 115 per-assembly TOGA loss tables.
"""
import gzip
import hashlib

import pandas as pd

from common import ANCHORS, ASSEMBLIES, CONTROLS, DATA, GENES, RES, RNA_RUNS, REFSEQ, WORK

RES.mkdir(exist_ok=True)
WORK.mkdir(parents=True, exist_ok=True)

ms = pd.read_csv(DATA / "ref/MANE.GRCh38.v1.5.summary.txt.gz", sep="\t")
ms = ms[ms.MANE_status == "MANE Select"]
p2s = dict(zip(ms.Ensembl_prot.str.split(".").str[0], ms.symbol))
seqs, cur = {}, None
with gzip.open(DATA / "ref/MANE.GRCh38.v1.5.ensembl_protein.faa.gz", "rt") as fh:
    for line in fh:
        if line.startswith(">"):
            cur = line[1:].split()[0].split(".")[0]
            seqs[cur] = []
        else:
            seqs[cur].append(line.strip())
by_sym = {}
for p, s in sorted(seqs.items()):
    sym = p2s.get(p)
    if sym is not None:
        by_sym[sym] = "".join(s).rstrip("*")
gulo = "".join(l.strip() for l in open(DATA / "ref/rat_GULO_P10867.fasta") if not l.startswith(">"))
by_sym["GULO"] = gulo

want = GENES + CONTROLS + sorted({a for v in ANCHORS.values() for a in v})
missing = [g for g in want if g not in by_sym]
if missing:
    raise SystemExit(f"no MANE Select protein for {missing}")
with open(WORK / "query.faa", "w") as o:
    for g in want:
        o.write(f">{g}\n{by_sym[g]}\n")
with open(WORK / "mane.faa", "w") as o:
    for g in sorted(by_sym):
        o.write(f">{g}\n{by_sym[g]}\n")
pd.DataFrame([(g, len(by_sym[g]), "claim" if g in GENES else "control" if g in CONTROLS else "anchor") for g in want],
             columns=["query", "length", "role"]).to_csv(RES / "queries.tsv", sep="\t", index=False)
print(f"{len(want)} queries; {len(by_sym)} reference proteins")

files = [DATA / "genomes" / f"{a[4]}_genomic.fna.gz" for a in ASSEMBLIES]
files += [DATA / "ref/MANE.GRCh38.v1.5.summary.txt.gz", DATA / "ref/MANE.GRCh38.v1.5.ensembl_protein.faa.gz",
          DATA / "ref/rat_GULO_P10867.fasta", DATA / "toga/overview.table.tsv"]
files += [DATA / "refseq" / f"{a}.gb" for a in REFSEQ]
files += [DATA / "sra" / f"{r}_1.fastq" for r in RNA_RUNS]
rows = []
for f in files:
    h = hashlib.sha256()
    with open(f, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 22), b""):
            h.update(chunk)
    rows.append((str(f.relative_to(DATA)), f.stat().st_size, h.hexdigest()))
pd.DataFrame(rows, columns=["file", "bytes", "sha256"]).to_csv(RES / "input_sha256.tsv", sep="\t", index=False)
