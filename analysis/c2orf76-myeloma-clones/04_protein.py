"""C2orf76 protein in CD138+ marrow-cell proteomes from MGUS, smouldering and new myeloma (PRIDE PXD078279).

    python 04_protein.py

The deposited DIA-NN protein-group matrix (94 samples) is log2-transformed and median-centred per sample. For C2orf76
and for markers whose share should fall (CD27, CD19) or rise (KIT, CCND1) as the clonal fraction grows with stage, we
report detection by stage and a Spearman correlation with stage (MGUS < smouldering < new myeloma) in which samples
without a value are ranked lowest. Writes results/pxd078279_stage.tsv and results/pxd078279_c2orf76.tsv.
"""
import numpy as np
import pandas as pd
from scipy import stats

from common import DL, RES

RES.mkdir(parents=True, exist_ok=True)
M = pd.read_csv(DL / "pride" / "PXD078279_pg_matrix.tsv", sep="\t")
A = pd.read_csv(DL / "pride" / "PXD078279_annotation.tsv", sep="\t")
scols = [c for c in M.columns if c in set(A["sample"])]
assert len(scols) == len(A), (len(scols), len(A))
L = np.log2(M[scols].astype(float))
L = L - L.median(axis=0)
cond = A.set_index("sample").loc[scols, "condition"].replace({"sMM": "SMM", "MM": "NDMM"})
order = cond.map({"MGUS": 0, "SMM": 1, "NDMM": 2}).astype(float)
assert order.notna().all(), cond.unique()
print("samples by stage:", cond.value_counts().to_dict(), "| protein groups", len(M))
rows = []
for g in ["C2orf76", "CD27", "CD19", "KIT", "CCND1"]:
    hit = M.index[M.Genes.fillna("").astype(str).map(lambda s: g in s.split(";")).to_numpy(bool)]
    if len(hit) == 0:
        print(f"WARNING: {g} not in the protein-group matrix")
        continue
    v = L.loc[hit[0]]
    det = v.notna().groupby(cond).mean()
    rho, p = stats.spearmanr(order, v.fillna(v.min() - 1))
    rows.append([g, int(v.notna().sum()), len(v), det.get("MGUS"), det.get("SMM"), det.get("NDMM"), rho, p])
    if g == "C2orf76":
        pd.DataFrame({"sample": scols, "stage": cond.to_numpy(), "log2_centred": v.to_numpy()}).sort_values("sample").to_csv(
            RES / "pxd078279_c2orf76.tsv", sep="\t", index=False, float_format="%.6g")
R = pd.DataFrame(rows, columns=["gene", "n_detected", "n_samples", "det_MGUS", "det_SMM", "det_NDMM", "censored_spearman_rho", "p2"])
R.to_csv(RES / "pxd078279_stage.tsv", sep="\t", index=False, float_format="%.6g")
print(R.to_string(index=False, float_format=lambda x: f"{x:.3g}"))
