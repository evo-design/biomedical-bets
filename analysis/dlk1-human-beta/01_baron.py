#!/usr/bin/env python3
"""Extract DLK1/Dlk1 and islet marker counts from Baron et al. 2016 (GEO GSE84133).

Reads GSE84133_RAW.tar directly without modifying the cache. Writes:
  - results/baron_genes.tsv  (pooled and per-donor detection fraction F, mean CP10K E, and relative share S)
"""
import gzip
import re
import sys
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

TAR = DATA / "dlk1-human-beta" / "baron" / "GSE84133_RAW.tar"
RES = HERE / "results"
RES.mkdir(parents=True, exist_ok=True)

GENES = {
    "human": ["DLK1", "INS", "GCG", "SST", "IAPP", "MAFB", "UCN3"],
    "mouse": ["Dlk1", "Ins1", "Ins2", "Gcg", "Sst", "Iapp", "Mafb", "Ucn3"],
}

rows = []
with tarfile.open(TAR, "r") as tf:
    members = sorted((m for m in tf.getmembers() if m.name.endswith("_umifm_counts.csv.gz")), key=lambda m: m.name)
    for species in ("human", "mouse"):
        dfs = []
        for m in members:
            if species not in m.name:
                continue
            donor = re.search(r"(human\d|mouse\d)", m.name).group(1)
            with gzip.open(tf.extractfile(m), "rt") as fh:
                df = pd.read_csv(fh, index_col=0)
            df["donor"] = donor
            dfs.append(df)
        df = pd.concat(dfs, ignore_index=False)
        meta = df[["donor", "barcode", "assigned_cluster"]]
        X = df.drop(columns=["donor", "barcode", "assigned_cluster"])
        tot = X.sum(axis=1).to_numpy(dtype=np.float64)
        up = {c.upper(): c for c in X.columns}
        for g in GENES[species]:
            if g.upper() not in up:
                raise RuntimeError(f"{species}: gene {g} missing from Baron matrix")
            x = X[up[g.upper()]].to_numpy(dtype=np.float64)
            cp = np.where(tot > 0, x / np.maximum(tot, 1.0) * 1e4, 0.0)
            d = pd.DataFrame({
                "cell_type": meta["assigned_cluster"].astype(str).to_numpy(),
                "donor": meta["donor"].astype(str).to_numpy(),
                "pos": (x > 0).astype(np.int64),
                "cp": cp,
            })
            a = d.groupby("cell_type", as_index=False).agg(
                n=("pos", "size"), n_pos=("pos", "sum"), F=("pos", "mean"), E=("cp", "mean")
            )
            emax = a.loc[a["n"] >= 50, "E"].max()
            a["S"] = a["E"] / emax if emax > 0 else np.nan
            a["species"] = species
            a["gene"] = g
            a["donor"] = "all"
            rows.append(a)

            b = d.groupby(["cell_type", "donor"], as_index=False).agg(
                n=("pos", "size"), n_pos=("pos", "sum"), F=("pos", "mean"), E=("cp", "mean")
            )
            b["S"] = np.nan
            b["species"] = species
            b["gene"] = g
            rows.append(b)

R = pd.concat(rows, ignore_index=True)
R = R[["species", "gene", "donor", "cell_type", "n", "n_pos", "F", "E", "S"]]
R.sort_values(["species", "gene", "donor", "cell_type"]).to_csv(RES / "baron_genes.tsv", sep="\t", index=False)
print(R[(R["donor"] == "all") & (R["cell_type"].isin(["beta", "alpha", "delta", "gamma"])) &
        (R["gene"].isin(["DLK1", "Dlk1"]))].to_string(index=False))
