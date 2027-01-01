#!/usr/bin/env python3
"""Stream the two single-nucleus count matrices once (heavy step, run through SLURM).

1. Loft et al. 2026 (OSF): sum raw counts of every gene per donor, visit and cell group (adipocytes; adipose stem and
   progenitor cells, ASPC, all subtypes; myeloid cells: ATM, early LAM, LAM, mono/mac), and count nuclei.
   Writes $BB_DATA/adipose-klb/work/loft_pseudobulk.npz.
2. Emont et al. 2022 (GSE176171): counts of a few genes in subcutaneous adipose nuclei, adipocytes against all other
   nuclei, pooled and per donor. Writes results/emont_ratios.tsv and results/emont_donors.tsv."""
import gzip
import time

import numpy as np
import pandas as pd

from common import IN, RES, WORK

WORK.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------- Loft pseudobulk
L = IN / "loft"
cells = pd.read_csv(L / "aspc_adi_macro.cells", header=None)[0].tolist()
genes = pd.read_csv(L / "aspc_adi_macro.genes", header=None)[0].tolist()
ann = pd.read_csv(L / "aspc_adi_macro.annotation", header=None, names=["cell", "type"])
vis = pd.read_csv(L / "all_cells.visits", header=None, names=["visit", "cell"])
assert len(ann) == len(cells) and (ann["cell"].values == np.array(cells)).all()
vmap = dict(zip(vis["cell"], vis["visit"]))
assert all(c in vmap for c in cells)


def group3(t):
    if t == "Adipocytes":
        return "Adipocytes"
    if t.startswith("ASPC"):
        return "ASPC"
    if t in ("ATM", "Early LAM", "LAM", "mono/mac"):
        return "Myeloid"
    raise ValueError(t)


donor = [c.split("!!")[0].replace("_poolA", "").replace("_poolB", "") for c in cells]
grp = [group3(t) for t in ann["type"]]
visit = [vmap[c] for c in cells]
keys = sorted(set(zip(donor, visit, grp)))
kidx = {k: i for i, k in enumerate(keys)}
cell_g = np.array([kidx[k] for k in zip(donor, visit, grp)], dtype=np.int64)
nuclei = np.bincount(cell_g, minlength=len(keys))
G = len(genes)
acc = np.zeros(len(keys) * G, dtype=np.float64)
t0 = time.time()
nnz = 0
with open(L / "aspc_adi_macro.mtx") as fh:
    header = fh.readline()
    assert header.startswith("%%MatrixMarket"), header
    dims = fh.readline().split()
assert int(dims[0]) == len(cells) and int(dims[1]) == G, dims
reader = pd.read_csv(L / "aspc_adi_macro.mtx", sep=" ", skiprows=2, header=None, names=["r", "c", "v"],
                     dtype={"r": np.int64, "c": np.int64, "v": np.float64}, chunksize=20_000_000, engine="c")
for ch in reader:
    lin = cell_g[ch["r"].values - 1] * G + (ch["c"].values - 1)
    acc += np.bincount(lin, weights=ch["v"].values, minlength=len(keys) * G)
    nnz += len(ch)
assert nnz == int(dims[2]), (nnz, dims)
print(f"Loft: {len(cells)} nuclei, {G} genes, {nnz} entries, {time.time() - t0:.0f} s", flush=True)
np.savez_compressed(WORK / "loft_pseudobulk.npz", counts=acc.reshape(len(keys), G), nuclei=nuclei,
                    genes=np.array(genes), donor=np.array([k[0] for k in keys]),
                    visit=np.array([k[1] for k in keys]), group=np.array([k[2] for k in keys]))

# ---------------------------------------------------------------- Emont subcutaneous nuclei
E = IN / "emont"
GENES = ["KLB", "FGFR1", "ADIPOQ", "PLIN1", "PLIN4", "LEP"]
feat = pd.read_csv(E / "GSE176171_Hs10X.counts.features.tsv.gz", sep="\t", header=None)
rowid = {}
for i, s in enumerate(feat[1].values, start=1):
    if s in GENES:
        assert s not in rowid, s
        rowid[s] = i
assert set(rowid) == set(GENES), rowid
bc = pd.read_csv(E / "GSE176171_Hs10X.counts.barcodes.tsv.gz", header=None)[0].values
meta = pd.read_csv(E / "GSE176171_cell_metadata.tsv.gz", sep="\t", low_memory=False,
                   usecols=["cell_id", "donor_id", "fat__type", "n_umis", "cell_type__custom"], index_col=0)
meta = meta[meta.index.isin(bc)]
cnt = np.zeros((len(bc), len(GENES)))
inv = {v: j for j, v in enumerate(rowid[g] for g in GENES)}
t0 = time.time()
with gzip.open(E / "GSE176171_Hs10X.counts.mtx.gz", "rt") as fh:
    assert fh.readline().startswith("%%MatrixMarket")
    dims = fh.readline().split()
    assert int(dims[0]) == len(feat) and int(dims[1]) == len(bc), dims
    reader = pd.read_csv(fh, sep=" ", header=None, names=["g", "c", "v"], dtype=np.int64, chunksize=20_000_000,
                         engine="c")
    n = 0
    for ch in reader:
        n += len(ch)
        sel = ch[ch["g"].isin(inv)]
        for g, c, v in sel.itertuples(index=False):
            cnt[c - 1, inv[g]] += v
assert n == int(dims[2]), (n, dims)
print(f"Emont: {len(bc)} nuclei, {n} entries, {time.time() - t0:.0f} s", flush=True)
df = pd.DataFrame(cnt, index=bc, columns=GENES).join(meta, how="inner")
assert len(df) == len(bc), (len(df), len(bc))
sat = df[df["fat__type"].astype(str).str.upper().str.contains("SAT")]
isadi = sat["cell_type__custom"].astype(str).str.lower().str.contains("adipocyte")
rows = []
for g in GENES:
    a = sat.loc[isadi, g].sum() / sat.loc[isadi, "n_umis"].sum() * 1e6
    b = sat.loc[~isadi, g].sum() / sat.loc[~isadi, "n_umis"].sum() * 1e6
    rows.append({"gene": g, "adipocyte_cpm": a, "other_cpm": b, "ratio": a / b})
out = pd.DataFrame(rows)
out["n_sat_nuclei"] = len(sat)
out["n_adipocyte_nuclei"] = int(isadi.sum())
out["n_sat_donors"] = sat["donor_id"].nunique()
out["n_donors_with_adipocytes"] = sat.loc[isadi, "donor_id"].nunique()
out.to_csv(RES / "emont_ratios.tsv", sep="\t", index=False, float_format="%.6g")
dr = []
for dn, t in sat.groupby("donor_id"):
    ia = t["cell_type__custom"].astype(str).str.lower().str.contains("adipocyte")
    if ia.sum() < 50 or (~ia).sum() < 50:
        continue
    r = {"donor": dn, "n_adipocyte": int(ia.sum()), "n_other": int((~ia).sum())}
    for g in ["KLB", "FGFR1", "ADIPOQ"]:
        r[g] = (t.loc[ia, g].sum() / t.loc[ia, "n_umis"].sum()) / (max(t.loc[~ia, g].sum(), 0.5) / t.loc[~ia, "n_umis"].sum())
    dr.append(r)
pd.DataFrame(dr).sort_values("donor").to_csv(RES / "emont_donors.tsv", sep="\t", index=False, float_format="%.6g")
print(out.to_string())
