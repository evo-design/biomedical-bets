#!/usr/bin/env python3
"""Extract Dlk1 and marker expression across mouse beta/alpha maturation (Qiu et al. 2017, GEO GSE87375).

Writes results/qiu2017_genes.tsv with per-stage detection fraction F (>=1 read) and mean/median CPM.
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

INP = DATA / "dlk1-human-beta" / "qiu2017" / "GSE87375_Single_Cell_RNA-seq_Gene_Read_Count.txt.gz"
RES = HERE / "results"
RES.mkdir(parents=True, exist_ok=True)

df = pd.read_csv(INP, sep="\t")
# Drop ERCC spike-in rows so that CPM is relative to endogenous reads only.
ercc = df["ID"].astype(str).str.startswith("ERCC") | df["Symbol"].astype(str).str.startswith("ERCC")
print(f"dropping {int(ercc.sum())} ERCC spike-in rows")
if int(ercc.sum()) == 0:
    print("WARNING: no ERCC rows found in GSE87375; check the input", file=sys.stderr)
df = df[~ercc].reset_index(drop=True)
sym = df["Symbol"].astype(str).to_numpy()
X = df.drop(columns=["ID", "Symbol", "GeneLength"])
tot = X.sum(axis=0).to_numpy(dtype=np.float64)
cols = list(X.columns)
cell_type = [c[0] for c in cols]
stage = [re.match(r"^[ab]([^_]+)_", c).group(1) if re.match(r"^[ab]([^_]+)_", c) else "NA" for c in cols]

rows = []
for g in ["Dlk1", "Meg3", "Ins1", "Ins2", "Gcg", "Ucn3", "Mafb"]:
    idx = np.where(sym == g)[0]
    if len(idx) == 0:
        raise RuntimeError(f"gene {g} missing from GSE87375")
    x = X.iloc[idx[0]].to_numpy(dtype=np.float64)
    cpm = np.where(tot > 0, x / np.maximum(tot, 1.0) * 1e6, 0.0)
    d = pd.DataFrame({
        "type": cell_type,
        "stage": stage,
        "pos": (x > 0).astype(np.int64),
        "cpm": cpm,
        "tot": tot,
    })
    d = d[d["tot"] > 0]
    a = d.groupby(["type", "stage"], as_index=False).agg(
        n=("pos", "size"),
        n_pos=("pos", "sum"),
        F=("pos", "mean"),
        E_cpm=("cpm", "mean"),
        median_cpm=("cpm", "median"),
    )
    a["gene"] = g
    rows.append(a)

R = pd.concat(rows, ignore_index=True)
R = R[["gene", "type", "stage", "n", "n_pos", "F", "E_cpm", "median_cpm"]]
R.sort_values(["gene", "type", "stage"]).to_csv(RES / "qiu2017_genes.tsv", sep="\t", index=False)
print(R[(R["gene"] == "Dlk1") & (R["type"].isin(["a", "b"]))].to_string(index=False))
