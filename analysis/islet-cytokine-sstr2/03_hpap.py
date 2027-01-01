"""SSTR2 and GPR119 RNA in alpha, beta, and delta cells of HPAP donors (CZ CELLxGENE file, raw counts).

    python 03_hpap.py

Groups are donor x cell type x disease state (Control, AAB = autoantibody-positive, T1D). For each group the script
sums the raw counts of SSTR2 and GPR119 and of all genes, and counts the cells. Writes results/hpap_groups.tsv.
"""
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
R = A / "results"
R.mkdir(exist_ok=True)
F = DATA / "islet-cytokine-sstr2" / "dl" / "cxg" / "hpap_b984e7ba-cc0f-4fb4-a18d-af7f4aff55a7.h5ad"
GENES = ["SSTR2", "GPR119"]
CT = {"pancreatic A cell": "alpha", "type B pancreatic cell": "beta", "pancreatic D cell": "delta"}


def col(grp, name):
    x = grp[name]
    if isinstance(x, h5py.Group):
        codes = x["codes"][:]
        cats = x["categories"].asstr()[:]
        return np.where(codes < 0, "NA", cats[codes])
    return x.asstr()[:] if x.dtype.kind == "O" else x[:]


f = h5py.File(F, "r")
xg = f["raw/X"]
gn = list(col(f["raw/var"], "feature_name"))
gi = [gn.index(g) for g in GENES]
obs = pd.DataFrame({k: col(f["obs"], k) for k in ["donor_id", "cell_type", "disease_state"]})
obs.columns = ["donor", "cell_type", "status"]
indptr = xg["indptr"][:]
tot = np.zeros(len(obs))
G = np.zeros((len(obs), len(GENES)))
for i in range(0, len(obs), 5000):
    e = min(i + 5000, len(obs))
    a, b = indptr[i], indptr[e]
    data = xg["data"][a:b]
    if not np.all(data == np.round(data)):
        raise SystemExit("HPAP raw/X holds non-integer values")
    m = csr_matrix((data, xg["indices"][a:b], indptr[i:e + 1] - a), shape=(e - i, len(gn)))
    tot[i:e] = np.asarray(m.sum(axis=1)).ravel()
    G[i:e] = m[:, gi].toarray()
obs["umi"] = tot
for k, g in enumerate(GENES):
    obs[g] = G[:, k]
obs["ct"] = obs.cell_type.map(CT)
obs = obs[obs.ct.notna()]
grp = obs.groupby(["donor", "ct", "status"]).agg(cells=("umi", "size"), umi=("umi", "sum"),
                                                 **{g: (g, "sum") for g in GENES}).reset_index()
grp.to_csv(R / "hpap_groups.tsv", sep="\t", index=False)
print(grp.groupby(["status", "ct"])[["cells"]].sum())
print("HPAP done")
