"""Which cortical cells carry PTER and C1QL3 RNA when single-nucleus reads are counted strand-aware?

Input: five SEA-AD dorsolateral prefrontal cortex donor objects (DATA/pter-cortex-antisense/seaad/*.h5ad), raw UMI
layer ("UMIs"; Cell Ranger counts only reads on the gene's own strand, so antisense C1QL3 reads are not counted as PTER).
Outputs: results/seaad_subclass.tsv (per class and subclass: nuclei, PTER and C1QL3 UMIs, per-nucleus and per-10k
rates relative to all nuclei) and results/seaad_class.tsv.
"""
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
D = DATA / "pter-cortex-antisense" / "seaad"
RES = A / "results"
RES.mkdir(exist_ok=True)
files = sorted(D.glob("*_SEAAD_DFC_RNAseq_final-nuclei.2026-06-22.h5ad"))
if len(files) != 5:
    raise SystemExit(f"expected 5 SEA-AD donor objects, found {len(files)}")
parts = []
for fn in files:
    a = ad.read_h5ad(fn)
    if "UMIs" not in a.layers:
        raise SystemExit(f"no UMIs layer in {fn}")
    var = a.var
    sym = np.asarray(var.index if "PTER" in var.index else var.get("gene_symbols", var.index))

    def col(g):
        idx = np.where(sym == g)[0]
        if len(idx) != 1:
            raise SystemExit(f"gene {g} found {len(idx)} times in {fn}")
        return np.asarray(a.layers["UMIs"][:, idx[0]].todense()).ravel()
    pter, c1 = col("PTER"), col("C1QL3")
    tot = np.asarray(a.layers["UMIs"].sum(1)).ravel()
    parts.append(pd.DataFrame({"donor": fn.name.split("_")[0], "Class": a.obs["Class"].astype(str).values,
                               "Subclass": a.obs["Subclass"].astype(str).values, "PTER": pter, "C1QL3": c1,
                               "total": tot}))
    print(fn.name, a.shape, "PTER UMIs", int(pter.sum()), "C1QL3 UMIs", int(c1.sum()), flush=True)
    del a
df = pd.concat(parts, ignore_index=True)
per_nuc = df.PTER.sum() / len(df)
per_10k = 1e4 * df.PTER.sum() / df.total.sum()


def summarise(keys):
    g = df.groupby(keys).agg(nuclei=("PTER", "size"), PTER_umis=("PTER", "sum"), C1QL3_umis=("C1QL3", "sum"),
                             total_umis=("total", "sum")).reset_index()
    g["PTER_per_nucleus"] = g.PTER_umis / g.nuclei
    g["C1QL3_per_nucleus"] = g.C1QL3_umis / g.nuclei
    g["PTER_per_nucleus_vs_all"] = g.PTER_per_nucleus / per_nuc
    g["PTER_per_10k_vs_all"] = (1e4 * g.PTER_umis / g.total_umis) / per_10k
    g["share_PTER"] = g.PTER_umis / df.PTER.sum()
    g["share_C1QL3"] = g.C1QL3_umis / df.C1QL3.sum()
    return g.sort_values(keys)


summarise(["Class", "Subclass"]).to_csv(RES / "seaad_subclass.tsv", sep="\t", index=False, float_format="%.6g")
cl = summarise(["Class"])
tot = pd.DataFrame([dict(Class="All nuclei", nuclei=len(df), PTER_umis=df.PTER.sum(), C1QL3_umis=df.C1QL3.sum(),
                         total_umis=df.total.sum(), PTER_per_nucleus=per_nuc,
                         C1QL3_per_nucleus=df.C1QL3.sum() / len(df), PTER_per_nucleus_vs_all=1.0,
                         PTER_per_10k_vs_all=1.0, share_PTER=1.0, share_C1QL3=1.0)])
pd.concat([cl, tot], ignore_index=True).to_csv(RES / "seaad_class.tsv", sep="\t", index=False, float_format="%.6g")
print(pd.concat([cl, tot]).to_string())
