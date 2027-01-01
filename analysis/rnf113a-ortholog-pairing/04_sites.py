"""Cas9 target sites shared by the coding sequences of mouse Rnf113a1 and Rnf113a2.

Every 20-nt protospacer followed by an NGG PAM on either strand of each CDS is looked up among all 20-mers of the other
CDS (both strands): exact match, one mismatch, or more. A guide whose site is exact in both copies would cut both.

Writes results/shared_sites.tsv.
"""
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "rnf113a-ortholog-pairing"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
COMP = str.maketrans("ACGT", "TGCA")
rc = lambda s: s.translate(COMP)[::-1]


def read_fa(p):
    seq = "".join(l.strip() for l in open(p) if not l.startswith(">")).upper()
    if not seq or set(seq) - set("ACGT"):
        raise RuntimeError(f"unexpected sequence in {p}")
    return seq


def sites(s):
    out = []
    for x in (s, rc(s)):
        for i in range(len(x) - 22):
            if x[i + 21:i + 23] == "GG":
                out.append(x[i:i + 20])
    return out


def kmers(s, k=20):
    return {x[i:i + k] for x in (s, rc(s)) for i in range(len(x) - k + 1)}


def mm(g, K):
    if g in K:
        return 0
    for i in range(20):
        for b in "ACGT":
            if b != g[i] and g[:i] + b + g[i + 1:] in K:
                return 1
    return 2


a1 = read_fa(DL / "seq" / "Rnf113a1_cds.fa")
a2 = read_fa(DL / "seq" / "Rnf113a2_cds.fa")
rows = []
for name, s, other in (("Rnf113a1", a1, a2), ("Rnf113a2", a2, a1)):
    g = sites(s)
    K = kmers(other)
    c = [mm(x, K) for x in g]
    rows.append(dict(gene=name, cds_nt=len(s), ngg_sites=len(g), exact_in_other=c.count(0), one_mismatch=c.count(1),
                     two_or_more=c.count(2)))
T = pd.DataFrame(rows)
T.to_csv(RES / "shared_sites.tsv", sep="\t", index=False)
print(T.to_string(index=False))
