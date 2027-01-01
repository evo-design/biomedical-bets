"""Query proteins for the newer-assembly check (03_newer_assemblies.sbatch).

For each of 11 newer NCBI assemblies (newer_assemblies.tsv), the query set is the human MANE Select protein of every
gene that TOGA calls lost (L) in any older TOGA assembly of the same species, 300 control genes that TOGA calls intact
(I) in all of those older assemblies (drawn with a fixed seed, one generator shared across targets in table order),
and three cetacean loss genes (UCP1, KLK8, MMP12) as positive controls.
Writes $DATA/toga-fragmented-losses/newer/<target>.query.{faa,tsv}.
"""
import gzip

import numpy as np
import pandas as pd

from common import CODE, DL, HERE, load_matrix

OUT = DL / "newer"
OUT.mkdir(parents=True, exist_ok=True)
T = pd.read_csv(HERE / "newer_assemblies.tsv", sep="\t")
m, W = load_matrix()

ms = pd.read_csv(DL / "mane" / "MANE.GRCh38.v1.5.summary.txt.gz", sep="\t")
ms = ms[ms.MANE_status == "MANE Select"].copy()
ms["ensg"] = ms.Ensembl_Gene.str.split(".").str[0]
ms["ensp"] = ms.Ensembl_prot.str.split(".").str[0]
seqs, cur = {}, None
with gzip.open(DL / "mane" / "MANE.GRCh38.v1.5.ensembl_protein.faa.gz", "rt") as fh:
    for line in fh:
        if line.startswith(">"):
            cur = line[1:].split()[0].split(".")[0]
            seqs[cur] = []
        else:
            seqs[cur].append(line.strip())
seqs = {k: "".join(v) for k, v in seqs.items()}
e2p, e2s = dict(zip(ms.ensg, ms.ensp)), dict(zip(ms.ensg, ms.symbol))
ctrl = {"ENSG00000109424": "UCP1", "ENSG00000129455": "KLK8", "ENSG00000262406": "MMP12"}

rng = np.random.default_rng(7)
for t in T.itertuples(index=False):
    olds = t.old_assemblies.split(",")
    sub = W[olds]
    called = (sub >= 0).any(axis=1)
    sub = sub[called]
    Lgenes = sub.index[(sub == CODE["L"]).any(axis=1)].tolist()
    Igenes = sub.index[(sub == CODE["I"]).all(axis=1)].tolist()
    Isel = rng.choice(sorted(Igenes), size=300, replace=False).tolist()
    rows = []
    for g in sorted(set(Lgenes) | set(Isel) | set(ctrl)):
        grp = "L_old" if g in Lgenes else ("I_ctrl" if g in Isel else "pos_ctrl")
        ok = g in e2p and e2p[g] in seqs
        rows.append(dict(gene=g, group=grp, ensp=e2p[g] if ok else None, symbol=e2s.get(g),
                         aa_len=len(seqs[e2p[g]].rstrip("*")) if ok else None))
    Q = pd.DataFrame(rows)
    for o in olds:
        Q[f"cls_{o}"] = Q.gene.map(lambda g: list(CODE)[W.at[g, o]] if W.at[g, o] >= 0 else None)
    Q.to_csv(OUT / f"{t.target}.query.tsv", sep="\t", index=False)
    with open(OUT / f"{t.target}.query.faa", "w") as fo:
        for r in Q.dropna(subset=["ensp"]).itertuples(index=False):
            fo.write(f">{r.gene}\n{seqs[r.ensp].rstrip('*')}\n")
    print(t.target, "old L genes:", len(Lgenes), "query proteins:", int(Q.ensp.notna().sum()), "without MANE:", int(Q.ensp.isna().sum()))
