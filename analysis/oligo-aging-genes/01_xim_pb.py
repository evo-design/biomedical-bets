"""Per-animal pseudobulk of the Ximerakis et al. 2019 mouse brain atlas (GEO GSE129788; 8 young and 8 old mice).

GEO provides log-normalized values (log1p of counts per 10,000) per animal; counts are recovered as
expm1(value) x nUMI / column sum, which gives integers to within rounding, and summed per animal and cell type.
Input:  DATA/<slug>/geo/GSE129788_RAW.tar, GSE129788_Supplementary_meta_data_Cell_Types_Etc.txt.gz
Output: DATA/<slug>/xim/pb_counts.parquet (genes x animal|cell type), pb_meta.tsv"""
import gzip
import tarfile

import numpy as np
import pandas as pd

from common import D

G = D / "geo"
OUT = D / "xim"
OUT.mkdir(exist_ok=True)
meta = pd.read_csv(G / "GSE129788_Supplementary_meta_data_Cell_Types_Etc.txt.gz", sep="\t", skiprows=[1])
meta["cell"] = meta.NAME.str.replace("Aging_mouse_brain_portal_data_", "", regex=False)
meta = meta.set_index("cell")
pbs, info = [], []
with tarfile.open(G / "GSE129788_RAW.tar") as t:
    for m in sorted(t.getmembers(), key=lambda x: x.name):
        df = pd.read_csv(gzip.open(t.extractfile(m)), sep="\t", index_col=0)
        df = df.loc[:, df.columns.isin(meta.index)]
        pref = sorted(set(c.split("_")[0] for c in df.columns))
        E = np.expm1(df.values)
        rs = E.sum(0)
        numi = meta.loc[df.columns, "nUMI"].values.astype(float)
        C = np.round(E * (numi / rs)[None, :])
        cts = meta.loc[df.columns, "cluster"].values
        print(m.name, "cells", df.shape[1], "genes", df.shape[0], flush=True)
        for ct in np.unique(cts):
            sel = cts == ct
            pbs.append(pd.Series(C[:, sel].sum(1), index=df.index, name=f"{pref[0]}|{ct}"))
            info.append({"key": f"{pref[0]}|{ct}", "animal": pref[0], "ct": ct, "n_cells": int(sel.sum()),
                         "age": meta.loc[df.columns[sel][0], "animal_type"]})
pb = pd.concat(pbs, axis=1).fillna(0)
pb.to_parquet(OUT / "pb_counts.parquet")
pd.DataFrame(info).to_csv(OUT / "pb_meta.tsv", sep="\t", index=False)
print("pseudobulk", pb.shape)
