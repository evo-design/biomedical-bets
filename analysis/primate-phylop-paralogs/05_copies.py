"""Step 05. Duplication status of each exon from the BLAST hits and its enrichment among regime exons.
  duplicated:  at least one hit outside the exon's own coordinates with >= 90% identity over >= 80% of the exon
  single-copy: no such hit with >= 80% identity over >= 50% of the exon, and no GENCODE pseudogene named after the gene
  intermediate: neither
Writes results/copies_table.tsv, results/copies_tests.tsv and DATA/.../dupflags.tsv."""
import numpy as np, pandas as pd
from scipy.stats import fisher_exact
from common import OWN, RES

sc = pd.read_csv(OWN / "sets.tsv.gz", sep="\t")
qm = pd.read_csv(OWN / "blast" / "qmap.tsv", sep="\t")
cols = "qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen".split()
b = pd.read_csv(OWN / "blast" / "hits.tsv", sep="\t", header=None, names=cols).merge(qm, left_on="qseqid", right_on="qid")
ex = sc.set_index("exon_id")
b["chrom"] = b.exon_id.map(ex.chrom); b["start"] = b.exon_id.map(ex.start); b["end"] = b.exon_id.map(ex.end)
lo = b[["sstart", "send"]].min(axis=1); hi = b[["sstart", "send"]].max(axis=1)
b["self"] = (b.sseqid == b.chrom) & (lo <= b.end) & (hi >= b.start)
b["qcov"] = (b.qend - b.qstart + 1) / b.qlen
ns = b[~b.self]
dup = set(ns[(ns.pident >= 90) & (ns.qcov >= 0.8)].exon_id)
any80 = set(ns[(ns.pident >= 80) & (ns.qcov >= 0.5)].exon_id)
q = sc[sc.exon_id.isin(qm.exon_id)].copy()
selfrate = q.exon_id.isin(set(b[b.self].exon_id)).mean()
print(f"05_copies: queries {len(q)}, share recovering their own locus {selfrate:.4f}")
if selfrate < 0.9:
    raise RuntimeError("BLAST recovered too few exons at their own locus; check the database")
q["dup"] = q.exon_id.isin(dup)
q["single"] = ~q.exon_id.isin(any80) & ~q.named_pseudogene_parent
q["inter"] = ~q.dup & ~q.single
q[["exon_id", "dup", "single", "inter"]].to_csv(OWN / "dupflags.tsv", sep="\t", index=False)


def row(name, m):
    s = q[m]
    return dict(set=name, n=len(s), genes=s.gene_id.nunique(), n_dup=int(s.dup.sum()), dup=s.dup.mean(),
                n_single=int(s.single.sum()), single=s.single.mean(), n_inter=int(s.inter.sum()), inter=s.inter.mean(),
                n_pseudo_parent=int(s.named_pseudogene_parent.sum()), pseudo_parent=s.named_pseudogene_parent.mean())


tab = pd.DataFrame([row("regime", q.regime), row("matched", q.matched), row("fast_controls", q.pc_dd),
                    row("named_controls", q.pc_named)])
tab.to_csv(RES / "copies_table.tsv", sep="\t", index=False, float_format="%.6f")
print(tab.round(4).to_string())
tests = []
for nm, col in [("duplicated", "dup"), ("pseudogene_parent", "named_pseudogene_parent")]:
    x, y = q[q.regime][col], q[q.matched][col]
    t = [[int(x.sum()), int((~x).sum())], [int(y.sum()), int((~y).sum())]]
    o, p = fisher_exact(t)
    tests.append(dict(test=f"{nm}_exon_level", odds_ratio=o, p=p, a=t[0][0], b=t[0][1], c=t[1][0], d=t[1][1]))
g = q[q.regime | q.matched].copy(); g["grp"] = np.where(g.regime, "regime", "matched")
# gene level: one row per gene and set (a gene with exons in both sets counts once in each)
for nm, col in [("duplicated", "dup"), ("pseudogene_parent", "named_pseudogene_parent")]:
    gg = g.groupby(["gene_id", "grp"])[col].max().reset_index()
    x, y = gg[gg.grp == "regime"][col].astype(bool), gg[gg.grp == "matched"][col].astype(bool)
    t = [[int(x.sum()), int((~x).sum())], [int(y.sum()), int((~y).sum())]]
    o, p = fisher_exact(t)
    tests.append(dict(test=f"{nm}_gene_level", odds_ratio=o, p=p, a=t[0][0], b=t[0][1], c=t[1][0], d=t[1][1]))
T = pd.DataFrame(tests)
T.to_csv(RES / "copies_tests.tsv", sep="\t", index=False, float_format="%.6g")
print(T.to_string())
