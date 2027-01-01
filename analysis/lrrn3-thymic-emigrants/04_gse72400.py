"""Sorted CD31+ and CD31- naive CD4 T cells of healthy and thymectomized children (GSE72400, van den Broek et al. 2016).

Light. RPKM per gene is the maximum over its RefSeq isoforms. For each child with both naive fractions, the log2 fold
change is log2(RPKM + 1) of CD31+ minus CD31- naive cells. LRRN3's rank among genes with mean RPKM >= 5 in the
healthy children's naive samples is by the mean paired fold change.

Writes results/gse72400_pairs.tsv and results/gse72400_rank.tsv.
"""
import glob
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "lrrn3-thymic-emigrants" / "dl" / "gse72400"
R = HERE / "results"
R.mkdir(exist_ok=True)
cols = {}
files = sorted(glob.glob(str(DL / "GSM*_dedup.rna.RPKM.txt.gz")))
assert len(files) == 20, len(files)
for f in files:
    s = re.search(r"GSM\d+_(\w+?)_dedup", f).group(1)
    t = pd.read_csv(f, sep="\t")
    cols[s] = t.groupby("#Gene")[t.columns[-1]].max()
Rk = pd.DataFrame(cols)
GENES = ["LRRN3", "PECAM1", "SOX4", "TOX", "CR2", "PTK7", "IKZF2", "CCR7", "SELL", "LEF1", "TCF7", "SATB1"]
L = np.log2(Rk + 1)
rows = []
for grp in ["HC", "Tx"]:
    for i in range(1, 6):
        p, n = f"{grp}{i}Npos", f"{grp}{i}Nneg"
        if p in L.columns and n in L.columns:
            for g in GENES:
                rows.append(dict(group=grp, child=i, gene=g, rpkm_pos=Rk.loc[g, p], rpkm_neg=Rk.loc[g, n],
                                 log2fc=L.loc[g, p] - L.loc[g, n]))
P = pd.DataFrame(rows)
P.to_csv(R / "gse72400_pairs.tsv", sep="\t", index=False, float_format="%.6g")
print(P.groupby(["group", "gene"]).log2fc.agg(["mean", "min", "max", "size"]).round(2).to_string(), flush=True)
nv = [f"HC{i}{x}" for i in range(1, 4) for x in ["Npos", "Nneg"]]
expr = Rk[nv].mean(axis=1) >= 5
fc = pd.concat([L[f"HC{i}Npos"] - L[f"HC{i}Nneg"] for i in range(1, 4)], axis=1)[expr].mean(axis=1)
fc = fc.sort_values(ascending=False)
rank = pd.DataFrame([dict(n_genes=len(fc), rank_lrrn3=int(np.flatnonzero(fc.index == "LRRN3")[0]) + 1,
                          mean_log2fc_lrrn3=float(fc["LRRN3"]))])
rank.to_csv(R / "gse72400_rank.tsv", sep="\t", index=False, float_format="%.6g")
print(rank.to_dict("records"), flush=True)
