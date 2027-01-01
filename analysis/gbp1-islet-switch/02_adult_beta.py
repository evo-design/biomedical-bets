"""Step 2. GBP1 in resting adult human beta cells, per donor.

HPAP islets (Fasolino et al. 2022; CELLxGENE; donors without diabetes, with islet autoantibodies, or with type 1
diabetes): cells labelled beta by the authors (beta_major, beta_minor) that also pass our per-cell gate. T2D48 islets
(EMBO J 2026; CELLxGENE beta-cell dataset; donors without diabetes, with prediabetes, or with type 2 diabetes): all cells
are beta-labelled; same gate. Raw counts are read from .raw. Donors need >= 20 gated beta cells.

Outputs: results/adult_beta_by_donor.tsv (key genes per donor), results/adult_beta_gene_summary.tsv (per gene: median
CPM per group, maximum over donors without type 1 diabetes), DATA/adult_beta_pseudobulk.parquet (genes x donors)
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import anndata as ad
import numpy as np
import pandas as pd

from common import DL, KEY, RES, Cells, cpm, log

MIN_CELLS = 20
SETS = [
    ("HPAP", DL / "cxg" / "fasolino2022_islets.h5ad", "cell_label", ["beta_major", "beta_minor"], "disease_state",
     {"Control": "HPAP no diabetes", "AAB": "HPAP autoantibody+", "T1D": "HPAP type 1 diabetes"}),
    ("T2D48", DL / "cxg" / "t2d48_beta_cells.h5ad", None, None, "disease",
     {"normal": "T2D48 no diabetes", "prediabetes syndrome": "T2D48 prediabetes",
      "type 2 diabetes mellitus": "T2D48 type 2 diabetes"}),
]

rows, pbs = [], {}
for name, path, label_col, labels, state_col, state_map in SETS:
    a = ad.read_h5ad(path, backed="r")  # rows are read per donor, so memory stays small
    if a.raw is None:
        raise SystemExit(f"{path}: no raw counts")
    X = a.raw.X
    sample = X[np.arange(2000)].data
    if sample.size == 0 or not np.allclose(sample, np.round(sample)):
        raise SystemExit(f"{path}: .raw.X is not integer counts")
    syms = a.raw.var["feature_name"].astype(str).to_numpy()
    obs = a.obs.reset_index(drop=True)
    keep = np.ones(len(obs), bool) if label_col is None else obs[label_col].isin(labels).to_numpy()
    for donor in sorted(obs.donor_id.astype(str).unique()):
        sel = np.where(keep & (obs.donor_id.astype(str) == donor).to_numpy())[0]
        state = state_map[str(obs.loc[obs.donor_id.astype(str) == donor, state_col].iloc[0])]
        r = dict(dataset=name, donor=donor, group=state, n_labelled_beta=len(sel))
        if len(sel) == 0:
            rows.append(r)
            continue
        c = Cells(X[sel].T, syms)  # sel is sorted
        beta = c.beta()
        r["n_gated_beta"] = int(beta.sum())
        if beta.sum() > 0:
            pb = c.pseudobulk(beta)
            pc = cpm(pb)
            r["umis"] = float(pb.sum())
            r["INS_share"] = float(pb["INS"] / pb.sum())
            r["GBP1_umis"] = int(pb["GBP1"])
            for gname in KEY:
                r[f"{gname}_cpm"] = float(pc[gname])
            if beta.sum() >= MIN_CELLS:
                pbs[f"{name}|{donor}"] = pb
        rows.append(r)
        log(f"{name} {donor} {state}: labelled {len(sel)}, gated {r['n_gated_beta']}, GBP1 {r.get('GBP1_cpm', np.nan):.3f} CPM")
    a.file.close()
    del a, X

D = pd.DataFrame(rows)
D["evaluable"] = D.n_gated_beta.fillna(0) >= MIN_CELLS
D.sort_values(["dataset", "group", "donor"]).to_csv(RES / "adult_beta_by_donor.tsv", sep="\t", index=False,
                                                    float_format="%.6g")
P = pd.DataFrame(pbs).fillna(0)
P = P[sorted(P.columns)]
P.to_parquet(DL / "adult_beta_pseudobulk.parquet")

C = P / P.sum() * 1e6
grp = D.set_index(D.dataset + "|" + D.donor)["group"]
out = pd.DataFrame(index=C.index)
for gname, cols in grp.loc[C.columns].groupby(grp.loc[C.columns]):
    out[f"median_{gname}"] = C[cols.index].median(axis=1)
    out[f"n_{gname}"] = len(cols)
non_t1d = [c for c in C.columns if grp[c] != "HPAP type 1 diabetes"]
out["max_non_t1d"] = C[non_t1d].max(axis=1)
out["median_non_t1d"] = C[non_t1d].median(axis=1)
out["n_non_t1d"] = len(non_t1d)
out.index.name = "gene"
out = out[out.max_non_t1d.notna()]
out.to_csv(RES / "adult_beta_gene_summary.tsv", sep="\t", float_format="%.5g")
log(D[D.evaluable].groupby("group").GBP1_cpm.agg(["count", "median", "max"]).round(3).to_string())
log("DONE")
