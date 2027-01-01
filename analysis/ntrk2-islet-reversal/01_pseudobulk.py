"""Pseudobulk raw counts of every gene for Baron et al. 2016 (GEO UMI tables) and the HPAP islets (CELLxGENE file).

    python 01_pseudobulk.py

Baron: groups are sample x the authors' cell label (all labels), with the summed UMI of the group's cells.
HPAP: groups are donor x cell type x disease state (Control, AAB, T1D), counts from raw/X.
For every group and gene the raw counts are summed (S) and the cells with at least one count are counted (N).
Writes DATA/ntrk2-islet-reversal/pb/<name>_groups.tsv, <name>_genes.tsv, and <name>_pb.npz for baron_human,
baron_mouse, and hpap.
"""
import glob
import os
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "ntrk2-islet-reversal" / "dl"
OUT = DATA / "ntrk2-islet-reversal" / "pb"
OUT.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------- Baron et al. 2016
for sp in ["human", "mouse"]:
    files = sorted(glob.glob(str(DL / "geo" / "GSE84133" / f"GSM*_{sp}*_umifm_counts.csv.gz")))
    if len(files) != {"human": 4, "mouse": 2}[sp]:
        raise SystemExit(f"Baron {sp}: expected 4 human or 2 mouse files, found {len(files)}")
    rows, S, N, genes = [], [], [], None
    for p in files:
        df = pd.read_csv(p, index_col=0)
        samp = os.path.basename(p).split("_")[1]
        cl = df["assigned_cluster"]
        X = df.drop(columns=["barcode", "assigned_cluster"])
        if genes is None:
            genes = list(X.columns)
        if list(X.columns) != genes:
            raise SystemExit(f"{p}: gene columns differ from the first file")
        tot = X.sum(axis=1)
        for c in sorted(cl.unique()):
            m = (cl == c).values
            S.append(X.values[m].sum(0))
            N.append((X.values[m] > 0).sum(0))
            rows.append(dict(sample=samp, cell_type=c, cells=int(m.sum()), umi=int(tot.values[m].sum())))
        print("Baron", sp, samp, df.shape, flush=True)
    pd.DataFrame(rows).to_csv(OUT / f"baron_{sp}_groups.tsv", sep="\t", index=False)
    pd.Series(genes).to_csv(OUT / f"baron_{sp}_genes.tsv", sep="\t", index=False, header=False)
    np.savez_compressed(OUT / f"baron_{sp}_pb.npz", S=np.array(S), N=np.array(N))


# ---------------------------------------------------------------- HPAP (Fasolino et al. 2022), CELLxGENE raw counts
def col(grp, name):
    x = grp[name]
    if isinstance(x, h5py.Group):
        codes = x["codes"][:]
        cats = x["categories"].asstr()[:]
        return np.where(codes < 0, "NA", cats[codes])
    return x.asstr()[:] if x.dtype.kind == "O" else x[:]


f = h5py.File(DL / "cxg" / "hpap_b984e7ba-cc0f-4fb4-a18d-af7f4aff55a7.h5ad", "r")
xg = f["raw/X"]
gn = col(f["raw/var"], "feature_name")
obs = pd.DataFrame({k: col(f["obs"], k) for k in ["donor_id", "cell_type", "disease_state"]})
obs.columns = ["donor", "cell_type", "status"]
keys = obs.groupby(["donor", "cell_type", "status"]).ngroup().values
grp = obs.groupby(["donor", "cell_type", "status"]).size().reset_index(name="cells")
indptr = xg["indptr"][:]
ng = len(gn)
S = np.zeros((len(grp), ng))
N = np.zeros((len(grp), ng), np.int64)
U = np.zeros(len(grp))
for i in range(0, len(obs), 5000):
    e = min(i + 5000, len(obs))
    a, b = indptr[i], indptr[e]
    data = xg["data"][a:b]
    if not np.all(data == np.round(data)):
        raise SystemExit("HPAP raw/X holds non-integer values")
    m = csr_matrix((data, xg["indices"][a:b], indptr[i:e + 1] - a), shape=(e - i, ng))
    G = csr_matrix((np.ones(e - i), (keys[i:e], np.arange(e - i))), shape=(len(grp), e - i))
    S += (G @ m).toarray()
    N += (G @ (m > 0).astype(np.int64)).toarray().astype(np.int64)
    U += np.asarray(G @ m.sum(1)).ravel()
grp["umi"] = U
grp.to_csv(OUT / "hpap_groups.tsv", sep="\t", index=False)
pd.Series(gn).to_csv(OUT / "hpap_genes.tsv", sep="\t", index=False, header=False)
np.savez_compressed(OUT / "hpap_pb.npz", S=S, N=N)
print("HPAP done", grp.shape, flush=True)
