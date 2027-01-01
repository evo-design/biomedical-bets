"""LRRN3 in naive CD4 T cells of cord blood, young, old, and frail donors (GSE157007, 10x 5', 17 samples).

Runs in compute.sbatch (reads 17 count matrices, about 10 GB of memory). Naive CD4 cells, as deposited: CD4 detected
(or CD3E detected with no CD8A), CCR7 and SELL detected, and no counts of CD8A, GNLY, NKG7, or GZMB. Per sample: mean
over cells of LRRN3 counts per 10,000 counts, and the fraction of cells with LRRN3 detected.

Writes results/gse157007_samples.tsv.
"""
import glob
import gzip
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "lrrn3-thymic-emigrants" / "dl" / "gse157007"
R = HERE / "results"
R.mkdir(exist_ok=True)
# donor groups from the GEO sample characteristics
GRP = {**{s: "Frail" for s in ["F002", "F004", "F006", "F007", "F008"]},
       **{s: "Young" for s in ["F012", "F013", "F014"]},
       **{s: "Cord" for s in ["F016", "F017", "F024"]},
       **{s: "Old" for s in ["F020", "F021", "F023", "OH14", "OH15", "OH17"]}}
rows = []
files = sorted(glob.glob(str(DL / "GSM*_matrix.*.gz")))
assert len(files) == 17, len(files)
for mf in files:
    samp = re.search(r"GSM\d+_([A-Z]+\d+)_matrix", mf).group(1)
    feat = pd.read_csv(mf.split("_matrix")[0] + "_features.tsv.gz", sep="\t", header=None)
    with gzip.open(mf, "rb") as fh:
        M = scipy.io.mmread(fh).tocsc()
    assert M.shape[0] == len(feat), (samp, M.shape, len(feat))
    ge = (feat[2] == "Gene Expression").values
    gs = feat[1].astype(str).values[ge]
    Gm = M[ge].T.tocsr()

    def g(name):
        w = np.flatnonzero(gs == name)
        assert len(w) == 1, (name, len(w))
        return np.asarray(Gm[:, w[0]].todense()).ravel()

    tot = np.asarray(Gm.sum(1)).ravel()
    cd4, cd3e, cd8a = g("CD4"), g("CD3E"), g("CD8A")
    cyto = g("GNLY") + g("NKG7") + g("GZMB")
    naive = ((cd4 > 0) | ((cd3e > 0) & (cd8a == 0))) & (g("CCR7") > 0) & (g("SELL") > 0) & (cyto == 0) & (cd8a == 0)
    lr = g("LRRN3")
    rows.append(dict(sample=samp, group=GRP[samp], n_cells=len(tot), n_naive=int(naive.sum()),
                     per10k=float(np.mean(lr[naive] / tot[naive] * 1e4)), frac_detect=float(np.mean(lr[naive] > 0))))
    print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv(R / "gse157007_samples.tsv", sep="\t", index=False, float_format="%.6g")
print("done", flush=True)
