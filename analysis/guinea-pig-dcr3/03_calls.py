"""Call each claim gene and control as intact, disrupted, partial, or absent in each assembly.

A model counts as an ortholog only if its reverse best hit in the human proteome (DIAMOND, MANE Select proteins) is the
query gene itself. The best such model (intact models first, then by miniprot score) gives the call, and the same rule picks the model of each synteny anchor:
  intact     at least 90% of the human protein aligned, no frameshift, no in-frame stop
  disrupted  a frameshift or an in-frame stop
  partial    less than 90% aligned, no frameshift or stop
  absent     no model whose reverse best hit is the gene
Synteny: the number of the gene's human neighbors (common.ANCHORS) whose best model lies on the same sequence within
1 Mb of the gene model. For TNFRSF6B, which lies between RTEL1 and ARFRP1 in humans, the length of the interval
between the RTEL1 and ARFRP1 models is recorded, and in assemblies without a TNFRSF6B model the interval is read to count
assembly-gap bases (N).

Writes results/calls.tsv, results/anchors.tsv, results/tnfrsf6b_interval.tsv, results/rna_regions.tsv.
"""
import gzip
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

from common import ANCHORS, ASM, ASM_INFO, CONTROLS, DATA, GENES, MIN_COV, RES, SYNTENY_WINDOW, WORK

A = pd.read_csv(RES / "alignments.tsv", sep="\t")
H = pd.read_csv(WORK / "models_vs_mane.tsv", sep="\t", header=None,
                names=["model", "hit", "pident", "length", "qlen", "slen", "evalue", "bits"])
H = H.sort_values(["model", "bits", "hit"], ascending=[True, False, True])
top = H.groupby("model").head(1).set_index("model")
# best hit to a different gene (the closest competitor)
H2 = H.merge(top[["hit"]].rename(columns={"hit": "tophit"}), left_on="model", right_index=True)
second = H2[H2.hit != H2.tophit].groupby("model").head(1).set_index("model")
A["rbh_hit"] = A.model.map(top.hit)
A["rbh_bits"] = A.model.map(top.bits)
A["second_hit"] = A.model.map(second.hit)
A["second_bits"] = A.model.map(second.bits)
A["is_rbh"] = A.rbh_hit == A["query"]
A.to_csv(RES / "alignments_rbh.tsv", sep="\t", index=False)


A["clean"] = (A.fs == 0) & (A.st == 0) & (A["cov"] >= MIN_COV)


def best_model(asm, gene):
    """Best reverse-best-hit model: intact models (>= 90% aligned, no frameshift or stop) first, then by score (a
    disrupted retrocopy can outscore the intact parent gene)."""
    d = A[(A.asm == asm) & (A["query"] == gene) & A.is_rbh]
    return None if d.empty else d.sort_values(["clean", "AS", "contig", "start"], ascending=[False, False, True, True]).iloc[0]


def status(r):
    if r is None:
        return "absent"
    if r.fs > 0 or r.st > 0:
        return "disrupted"
    if r["cov"] < MIN_COV:
        return "partial"
    return "intact"


anchors = []
best_anchor = {}
for asm in ASM:
    for g, al in ANCHORS.items():
        for a in al:
            r = best_model(asm, a)
            best_anchor[(asm, a)] = r
            anchors.append(dict(asm=asm, gene=g, anchor=a, contig=None if r is None else r.contig,
                                start=None if r is None else int(r.start), end=None if r is None else int(r.end)))
pd.DataFrame(anchors).to_csv(RES / "anchors.tsv", sep="\t", index=False)

rows = []
for asm in ASM:
    for g in GENES + CONTROLS:
        r = best_model(asm, g)
        rec = dict(asm=asm, species=ASM_INFO[asm]["species"], common=ASM_INFO[asm]["common"],
                   clade=ASM_INFO[asm]["clade"], gene=g, status=status(r))
        if r is not None:
            rec.update(contig=r.contig, start=int(r.start), end=int(r.end), strand=r.strand, cov=round(float(r["cov"]), 4),
                       identity=float(r.identity), fs=int(r.fs), st=int(r.st), n_cds=int(r.n_cds), introns=r.introns,
                       rbh_bits=float(r.rbh_bits), second_hit=r.second_hit, second_bits=r.second_bits)
            if g in ANCHORS:
                n = 0
                for a in ANCHORS[g]:
                    b = best_anchor[(asm, a)]
                    if b is not None and b.contig == r.contig and \
                            min(abs(b.start - r.end), abs(r.start - b.end)) <= SYNTENY_WINDOW:
                        n += 1
                rec["synteny"] = n
                rec["n_anchors"] = len(ANCHORS[g])
        rows.append(rec)
C = pd.DataFrame(rows)
C.to_csv(RES / "calls.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(C.pivot(index="asm", columns="gene", values="status").loc[ASM, GENES + CONTROLS].to_string())


def read_contig(path, name):
    """Return the sequence of one contig from a gzipped FASTA (streamed)."""
    out, on = [], False
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if on:
                    break
                on = line[1:].split()[0] == name
            elif on:
                out.append(line.strip())
    if not out:
        raise SystemExit(f"contig {name} not found in {path}")
    return "".join(out)


iv, jobs = [], {}
for asm in ASM:
    r1, r2 = best_anchor[(asm, "RTEL1")], best_anchor[(asm, "ARFRP1")]
    rec = dict(asm=asm, common=ASM_INFO[asm]["common"], tnfrsf6b=C[(C.asm == asm) & (C.gene == "TNFRSF6B")].status.iloc[0])
    if r1 is None or r2 is None or r1.contig != r2.contig:
        rec["same_contig"] = False
        iv.append(rec)
        continue
    lo, hi = sorted([(r1.start, r1.end), (r2.start, r2.end)])
    s, e = int(lo[1]), int(hi[0])    # 0-based half-open interval between the two models
    rec.update(same_contig=True, contig=r1.contig, start=s, end=e, length=e - s)
    if rec["tnfrsf6b"] == "absent" and e - s < 200_000:
        jobs[asm] = (str(DATA / "genomes" / f"{ASM_INFO[asm]['stem']}_genomic.fna.gz"), r1.contig, s, e)
    iv.append(rec)


def n_count(job):
    path, contig, s, e = job
    return read_contig(path, contig)[s:e].upper().count("N")


with ProcessPoolExecutor(max_workers=min(12, max(1, len(jobs)))) as ex:
    nN = dict(zip(jobs, ex.map(n_count, jobs.values())))
for rec in iv:
    if rec["asm"] in nN:
        rec["n_bases"] = nN[rec["asm"]]
IV = pd.DataFrame(iv)
IV.to_csv(RES / "tnfrsf6b_interval.tsv", sep="\t", index=False)
print(IV.to_string())

# regions on mCavPor4.1 for the RNA-seq counts: the TNFRSF6B model and its neighbors
reg = []
for g in ["TNFRSF6B", "ARFRP1", "RTEL1", "STMN3"]:
    r = best_model("cavpor4", g)
    if r is None:
        raise SystemExit(f"no mCavPor4.1 model for {g}")
    reg.append((g, r.contig, int(r.start), int(r.end), r.strand))
t = reg[0]
reg.append(("window", t[1], t[2] - 3000, t[3] + 3000, t[4]))   # TNFRSF6B with 3 kb on each side, for the coverage plot
pd.DataFrame(reg, columns=["gene", "contig", "start", "end", "strand"]).to_csv(RES / "rna_regions.tsv", sep="\t", index=False)
